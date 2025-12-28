function [M,K,Me,Ke,J] = assemble_matrices(grid)
%%%输入网格数据grid： grid.n_dim , grid.n_elem , grid.xh , grid.yh
%%%输出总质量矩阵M，总刚度矩阵K，单元质量矩阵Me，单元刚度矩阵Ke，雅可比矩阵J

    fprintf('开始组装质量矩阵和刚度矩阵...\n');
    
    n_dim = grid.n_dim;
    M = sparse(n_dim, n_dim);
    K = sparse(n_dim, n_dim);

    % M = zeros(n_dim, n_dim);
    % K = zeros(n_dim, n_dim);
    % 高斯积分参数
    xi = [-1/sqrt(3), 1/sqrt(3)]; 
    eta = [-1/sqrt(3), 1/sqrt(3)]; 
    w_gauss = [1, 1];
    
    % 遍历所有单元
    for e = 1:grid.n_elem
    node_idx = grid.elem(e, :);  % 单元4个节点的全局索引（含I、J）
    x = grid.xh(node_idx); 
    y = grid.yh(node_idx);  % 节点全局坐标
    Me=zeros(8,8);
    Ke=zeros(8,8);
    % 3. 遍历高斯点，计算基函数值与偏导数
    for ig = 1:2
        for jg = 1:2
            xi_g = xi(ig); 
            eta_g = eta(jg); 
            w = w_gauss(ig)*w_gauss(jg);
            % 3.1 计算w_I与w_J在高斯点的取值（Q1基函数公式）
            N = zeros(1, 4);  % N(k)对应单元第k个节点的基函数值（w_I或w_J）
            dN_dxi = zeros(4, 1);
            dN_deta = zeros(4, 1);
            for k = 1:4
                if k == 1; xi_k = -1; eta_k = -1; end
                if k == 2; xi_k = 1; eta_k = -1; end
                if k == 3; xi_k = 1; eta_k = 1; end
                if k == 4; xi_k = -1; eta_k = 1; end
                N(k) = (1 + xi_g*xi_k)*(1 + eta_g*eta_k)/4;  % w_I的取值
                dN_dxi(k) = xi_k * (1 + eta_g*eta_k) /4;  % dNk/dξ
                dN_deta(k) = eta_k * (1 + xi_g*xi_k) /4;  % dNk/dη
            end
            % 3.2 计算Jacobian矩阵与行列式（局部→全局变换）
            J=zeros(2,2);
            % for k=1:4
            %     J(1,1)=J(1,1)+dN_dxi(k)*x(k);
            %     J(1,2)=J(1,2)+dN_deta(k)*x(k);
            %     J(2,1)=J(2,1)+dN_dxi(k)*y(k);
            %     J(2,2)=J(2,2)+dN_deta(k)*y(k);
            % end
            J(1)=(x(2)-x(1))/2;
            J(2)=(y(2)-y(1))/2;
            J(3)=(x(4)-x(1))/2;
            J(4)=(y(4)-y(1))/2;
            detJ = det(J);
            J;
            J_inv = inv(J);  % 逆矩阵（用于局部→全局偏导数转换）
            % 3.4 计算全局坐标下基函数的偏导数（dN/dx, dN/dy）
            dN_dx = J_inv(1,1)*dN_dxi + J_inv(2,1)*dN_deta;  % dN/dx
            dN_dy = J_inv(1,2)*dN_dxi + J_inv(2,2)*dN_deta;  % dN/dy
            % 3.5 计算单元质量矩阵Me（文档式40：L²内积）
            for i = 1:4  % 单元内第i个节点
               for j = 1:4  % 单元内第j个节点
               % x方向自由度：2i-1（行）、2j-1（列）
               Me(2*i-1, 2*j-1) = Me(2*i-1, 2*j-1) + N(i)*N(j)*detJ*w;
               % y方向自由度：2i（行）、2j（列）（与x方向结构相同）
               Me(2*i, 2*j) = Me(2*i, 2*j) + N(i)*N(j)*detJ*w;
               end
            end
            % 3.6 计算单元刚度矩阵Ke（文档式41：curl-curl + div-div）
            % 先计算curl项（Ke_curl）
            
            for i=1:4
                for j=1:4
                    Ke(2*i-1,2*j-1)=Ke(2*i-1,2*j-1)+(dN_dy(i)*dN_dy(j)+dN_dx(i)*dN_dx(j))*detJ*w;
                    Ke(2*i-1,2*j)=Ke(2*i-1,2*j)+(-dN_dy(i)*dN_dx(j)+dN_dx(i)*dN_dy(j))*detJ*w;
                    Ke(2*i,2*j-1)=Ke(2*i,2*j-1)+(-dN_dx(i)*dN_dy(j)+dN_dy(i)*dN_dx(j))*detJ*w;
                    Ke(2*i,2*j)=Ke(2*i,2*j)+(dN_dx(i)*dN_dx(j)+dN_dy(i)*dN_dy(j))*detJ*w;
                end
            end
            
        end
    end
    global_dof = zeros(8,1);  % 8个单元自由度对应的全局自由度编号
    for k = 1:4  % k为单元内节点序号（1-4）
       g = node_idx(k);  % 第k个节点的全局节点编号
       global_dof(2*k-1) = 2*g - 1;  % x方向全局自由度
       global_dof(2*k) = 2*g;        % y方向全局自由度
    end
    % 2. 组装全局质量矩阵M（稀疏矩阵累加）
    for i = 1:8
       for j = 1:8
          M(global_dof(i), global_dof(j)) = M(global_dof(i), global_dof(j)) + Me(i,j);
       end
    end
    % 3. 组装全局刚度矩阵K（稀疏矩阵累加）
    for i = 1:8
       for j = 1:8
          K(global_dof(i), global_dof(j)) = K(global_dof(i), global_dof(j)) + Ke(i,j);
       end
    end  
    end
    fprintf('矩阵组装完成。\n');
    
end