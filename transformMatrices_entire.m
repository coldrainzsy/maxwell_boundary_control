function [M_rot, K_rot, boundary_info,T] = transformMatrices_entire(M, K, grid)
% 将全局矩阵M和K旋转到局部坐标系（法向-切向）
% 输入:
%   M, K - 全局质量矩阵和刚度矩阵
%   grid.xh,grid.yh - 网格尺寸
% 输出:
%   M_rot, K_rot - 旋转后的矩阵
%   boundary_info - 边界信息结构体

    % 节点总数 (每个节点有2个自由度)
    num_nodes = grid.n_nodes;
    
    X=grid.xh;
    Y=grid.yh;
    % 初始化变换矩阵 T (2N x 2N)
    T =sparse(grid.n_dim,grid.n_dim);
    % T=zeros(grid.n_dim,grid.n_dim);
    % 边界节点信息
    boundary_info = struct();
    boundary_info.left_nodes = [];
    boundary_info.right_nodes = [];
    boundary_info.bottom_nodes = [];
    boundary_info.top_nodes = [];
    boundary_info.all_boundary = [];
    
    % 容差
    tol = 1e-10;
    
    % 遍历所有节点，识别边界并构造旋转矩阵
    for i = 1:length(X)
        for j = 1:length(Y)
            node_idx = (i-1)*length(X) + j;
            x = X(j,i);
            y = Y(j,i);
            
            % 全局自由度索引
            dof_x = 2*node_idx - 1;
            dof_y = 2*node_idx;
            
            % 检查边界类型并构造旋转矩阵
            if abs(x + 1) < tol  % 左边界
                R = [-1, 0;  % 法向: (-1,0)
                      0, -1];  % 切向: (0,1)
                boundary_info.left_nodes = [boundary_info.left_nodes; node_idx];
                boundary_info.all_boundary = [boundary_info.all_boundary; node_idx];
                
            elseif abs(x - 1) < tol  % 右边界
                R = [1, 0;   % 法向: (1,0)
                     0, 1];  % 切向: (0,1)
                boundary_info.right_nodes = [boundary_info.right_nodes; node_idx];
                boundary_info.all_boundary = [boundary_info.all_boundary; node_idx];
                
            elseif abs(y + 1) < tol  % 下边界
                R = [0, -1;  % 法向: (0,-1)
                     1, 0];  % 切向: (1,0)
                boundary_info.bottom_nodes = [boundary_info.bottom_nodes; node_idx];
                boundary_info.all_boundary = [boundary_info.all_boundary; node_idx];
                
            elseif abs(y - 1) < tol  % 上边界
                R = [0, 1;   % 法向: (0,1)
                     -1, 0]; % 切向: (-1,0)
                boundary_info.top_nodes = [boundary_info.top_nodes; node_idx];
                boundary_info.all_boundary = [boundary_info.all_boundary; node_idx];
                
            else
                % 内部节点 - 保持单位矩阵
                R = eye(2);
            end
            
            % 将旋转矩阵放入变换矩阵T
            T(dof_x:dof_y, dof_x:dof_y) = R;
        end
    end
    
    % 应用变换: M_rot = T^T * M * T, K_rot = T^T * K * T
   
    M_rot = T' * M * T;
    
    
    K_rot = T' * K * T;
       
end
