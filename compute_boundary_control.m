function [G_top,G_bottom,G_left,G_right,G_rb,G_entire]=compute_boundary_control(params,grid,U)
%%%用于计算边界控制G=-curl(phi),phi为正向齐次伴随方程的解，按照平均公式进行计算，即在同一节点上不用单元里的结果进行平均处理
%%%输入初始数据params，网格数据grid，正向齐次伴随方程的解U
%%%输出G_top,G_bottom,G_left,G_right,G_rb,G_entire
    
    elem_top=zeros(params.Nx,4);
    for i=1:params.Nx
        elem_top(i,:)=grid.elem(1+(i-1)*params.Nx,:);
    end
    elem_bottom=zeros(params.Nx,4);
    for i=1:params.Nx
        elem_bottom(i,:)=grid.elem(params.Nx+(i-1)*params.Nx,:);
    end
    elem_left=zeros(params.Nx,4);
    for i=1:params.Nx
        elem_left(i,:)=grid.elem(i,:);
    end
    elem_right=zeros(params.Nx,4);
    for i=1:params.Nx
        elem_right(i,:)=grid.elem(params.Nx^2-params.Nx+i,:);
    end


    for n=1:params.Nt+1
    for top=1:size(elem_top,1)        
        xh=grid.xh;
        yh=grid.yh;      
        for i=1:4
            coords_x(i)=xh(elem_top(top,i));
            coords_y(i)=yh(elem_top(top,i));
        end
        coords=[coords_x;coords_y]';
        psi_vals(:,1)=U(1:2:end,n);
        psi_vals(:,2)=U(2:2:end,n);
        curl_val = compute_element_curl_at_node(coords, elem_top(top,:), 4, psi_vals);
        curl_top_lt(top,n)=-curl_val;
        curl_val = compute_element_curl_at_node(coords, elem_top(top,:), 3, psi_vals);
        curl_top_rt(top,n)=-curl_val;
    end    
    G_top(:,n)=[curl_top_lt(1,n);curl_top_lt(2:params.Nx,n)/2+curl_top_rt(1:params.Nx-1,n)/2;curl_top_rt(end,n)];

    for bottom=1:size(elem_bottom,1)        
        xh=grid.xh;
        yh=grid.yh;      
        for i=1:4
            coords_x(i)=xh(elem_bottom(bottom,i));
            coords_y(i)=yh(elem_bottom(bottom,i));
        end
        coords=[coords_x;coords_y]';
        psi_vals(:,1)=U(1:2:end,n);
        psi_vals(:,2)=U(2:2:end,n);
        curl_val = compute_element_curl_at_node(coords, elem_bottom(bottom,:), 1, psi_vals);
        curl_bottom_lb(bottom,n)=-curl_val;
        curl_val = compute_element_curl_at_node(coords, elem_bottom(bottom,:), 2, psi_vals);
        curl_bottom_rb(bottom,n)=-curl_val;
    end    
    G_bottom(:,n)=[curl_bottom_lb(1,n);curl_bottom_lb(2:params.Nx,n)/2+curl_bottom_rb(1:params.Nx-1,n)/2;curl_bottom_rb(end,n)];

    for left=1:size(elem_left,1)        
        xh=grid.xh;
        yh=grid.yh;      
        for i=1:4
            coords_x(i)=xh(elem_left(left,i));
            coords_y(i)=yh(elem_left(left,i));
        end
        coords=[coords_x;coords_y]';
        psi_vals(:,1)=U(1:2:end,n);
        psi_vals(:,2)=U(2:2:end,n);
        curl_val = compute_element_curl_at_node(coords, elem_left(left,:), 4, psi_vals);
        curl_left_lt(left,n)=-curl_val;
        curl_val = compute_element_curl_at_node(coords, elem_left(left,:), 1, psi_vals);
        curl_left_lb(left,n)=-curl_val;
    end    
    G_left(:,n)=[curl_left_lt(1,n);curl_left_lt(2:params.Nx,n)/2+curl_left_lb(1:params.Nx-1,n)/2;curl_left_lb(end,n)];

    for right=1:size(elem_right,1)        
        xh=grid.xh;
        yh=grid.yh;      
        for i=1:4
            coords_x(i)=xh(elem_right(right,i));
            coords_y(i)=yh(elem_right(right,i));
        end
        coords=[coords_x;coords_y]';
        psi_vals(:,1)=U(1:2:end,n);
        psi_vals(:,2)=U(2:2:end,n);
        curl_val = compute_element_curl_at_node(coords, elem_right(right,:), 3, psi_vals);
        curl_right_rt(right,n)=-curl_val;
        curl_val = compute_element_curl_at_node(coords, elem_right(right,:), 2, psi_vals);
        curl_right_rb(right,n)=-curl_val;
    end    
    G_right(:,n)=[curl_right_rt(1,n);curl_right_rt(2:params.Nx,n)/2+curl_right_rb(1:params.Nx-1,n)/2;curl_right_rb(end,n)];
    %G_rb=zeros((params.Nx-1)*2,n);

    for i=1:params.Nx-1
        G_rb(2*i-1,n)=G_top(i+1,n);
        G_rb(2*i,n)=G_bottom(i+1,n);
    end
    end
    G_entire=[G_left;G_rb;G_right];
    figure(3)
    

    N=params.Nt+1;
    subplot(1,2,1)
    plot(1:N,G_entire(1,:))
    title('全边界控制G随时间变化');
    sgtitle('全边界控制G随时间变化')
    subplot(1,2,2)
    
    plot(1:size(G_entire),G_entire(:,1))
    title('全边界控制G在时间t=0时的值');

    fprintf('计算完成！\n');

end
function curl_val = compute_element_curl_at_node(coords, elem_nodes, local_node, psi_vals)
    % 计算指定单元在指定节点处的旋度    
    % 获取单元节点信息    
    elem_psi = psi_vals(elem_nodes, :);    
    % Q1单元的标准参考坐标 [左下, 右下, 右上, 左上]
    
    ref_coords = [-1, -1;   % 节点1
                   1, -1;   % 节点2
                   1,  1;   % 节点3
                  -1,  1];  % 节点4
    
    xi = ref_coords(local_node, 1);
    eta = ref_coords(local_node, 2);    
    % 步骤1: 计算形函数在参考坐标中的导数
    dN_dxi = [-(1-eta),  (1-eta), (1+eta), -(1+eta)] / 4;
    dN_deta = [-(1-xi), -(1+xi),  (1+xi),   (1-xi)] / 4;    
   
    % 步骤2: 计算雅可比矩阵
    dx_dxi = coords(:, 1)' * dN_dxi';
    dx_deta = coords(:, 1)' * dN_deta';
    dy_dxi = coords(:, 2)' * dN_dxi';
    dy_deta = coords(:, 2)' * dN_deta';
    
    J = [dx_dxi, dx_deta;
         dy_dxi, dy_deta];  
    
    
    % 步骤3: 计算形函数对物理坐标的导数
    dN_dref = [dN_dxi; dN_deta];
    dN_dphys = J \ dN_dref;
    dN_dx = dN_dphys(1, :);
    dN_dy = dN_dphys(2, :);
    
    % 步骤4: 计算ψ的梯度
    psi_x = elem_psi(:, 1)';
    psi_y = elem_psi(:, 2)';   

    dpsi_x_dy = dot(psi_x,dN_dy);
    dpsi_y_dx = dot(psi_y,dN_dx);
   
    % 步骤5: 计算旋度
    curl_val = dpsi_y_dx - dpsi_x_dy;   
end