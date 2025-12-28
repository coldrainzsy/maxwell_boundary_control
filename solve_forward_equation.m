function U = solve_forward_equation(M, K, grid, params, boundary, initial_data)
%%%此函数用于求解正向齐次伴随方程
%%%输入数据：总质量矩阵M，总刚度矩阵K，网格数据grid，初始参数params，边界节点boundary，初始数据initial_data
%%其中M和K用于构造系数矩阵A_matrix，但需要现处理齐次边界条件
%%网格数据grid和初始数据，用于生成迭代计算中的数据格式
%%初始参数params: params.dt , params.Nt ,用于时间迭代，给出迭代步长和迭代步数
%%%输出数据U，包含每一步迭代中的结果，也就是正向齐次伴随方程的解矩阵
    fprintf('开始求解正向伴随方程...\n');
    
    % 应用边界条件
    [M_forward, K_forward] = apply_boundary_conditions(M, K, boundary);
    %%%输入M，K，boundary,在M和K上进行齐次边界条件处理
    %%%输出M_forward，K_forward，用于求解正向齐次伴随方程

    % Newmark参数
    beta = 1/4;
    gamma = 1/2;
    dt = params.dt;
    Nt = params.Nt;
    
    % 构造系统矩阵
    A_matrix = M_forward + beta * dt^2 * K_forward;
    
    % 初始条件（使用振荡初始数据）
    U0 = initialize_solution(initial_data.oscillating, grid,boundary);
    V0 = initialize_velocity(initial_data.oscillating, grid,boundary);
    %%%输入初始数据和网格参数，将初始数据变为向量的形式
    
    % 时间推进
    U = perform_time_marching(A_matrix, M_forward, K_forward, U0, V0, dt, Nt, beta, gamma,boundary);
    %%%输入系数矩阵A_matrix，齐次边界条件下的总质量矩阵M_forward,总刚度矩阵K_forward，初始数据向量U0,以及关于时间一阶导数的初始数据V0
    %%%输入迭代步长dt，迭代次数Nt，使用Newmark方法的参数beta和gamma

    plot_forward_solution(params,grid,U);
    %%%输入初始参数params，网格参数grid，以及正向齐次伴随方程的解U，绘制解的图像，选取四个不同的时间点，分别绘制x变量和y变量的图像，便于观察结果
    fprintf('正向方程求解完成。\n');
end

function [M_bc, K_bc] = apply_boundary_conditions(M, K, boundary)
    M_bc = M;
    K_bc = K;
    
    for dof = boundary.dof_homo
        M_bc(dof, :) = 0;
        M_bc(:, dof) = 0;
        %M_bc(dof, dof) = 1;
        M_bc(dof, dof) = M(dof,dof);
        
        K_bc(dof, :) = 0;
        K_bc(:, dof) = 0;
        %K_bc(dof, dof) = 1;
        K_bc(dof, dof) = K(dof,dof);
    end
end

function U0 = initialize_solution(initial_data, grid,boundary)
    U0 = zeros(grid.n_dim, 1);
    U0(1:2:end) = initial_data.e0x(:);
    U0(2:2:end) = initial_data.e0y(:);
    U0(boundary.dof_homo)=0;
end

function V0 = initialize_velocity(initial_data, grid,boundary)
    V0 = zeros(grid.n_dim, 1);
    V0(1:2:end) = initial_data.e1x(:);
    V0(2:2:end) = initial_data.e1y(:);
    V0(boundary.dof_homo)=0;
end

function U = perform_time_marching(A_matrix, M, K, U0, V0, dt, Nt, beta, gamma,boundary)
    n_dim = length(U0);
    U = zeros(n_dim, Nt+1);
    U(:, 1) = U0;
    U(:, 2) = U0 + dt * V0;
    U(:,2)=apply_boundary_to_solution(U(:,2),boundary);
    for n = 2:Nt
        Fn = (2*M - (1/2 - 2*beta + gamma)*dt^2*K) * U(:, n) ...
             - (M + (1/2 + beta - gamma)*dt^2*K) * U(:, n-1);
        
        U(:, n+1) = A_matrix \ Fn;
        U(:,n+1)=apply_boundary_to_solution(U(:,n+1),boundary);
        if mod(n, 50) == 0
            fprintf('已完成正向时间步: %d/%d\n', n, Nt+1);
        end
    end
end
function U_bc=apply_boundary_to_solution(U,boundary)
    U_bc=U;
    U_bc(boundary.dof_homo)=0;
end
function plot_forward_solution(params,grid,U)
%% 提取特定时刻的解并可视化
time_indices = [1, round(params.Nt/2), round(7*params.Nt/8), params.Nt+1];
time_labels = {'t = 0', sprintf('t = T/2 = %.2f', params.T/2), ...
               sprintf('t = 7T/8 = %.2f', 7*params.T/8), sprintf('t = T = %.2f', params.T)};

figure(2);
for i = 1:4
    idx = time_indices(i);
    
    % 提取x分量和y分量
    Ux = reshape(U(1:2:end, idx), size(grid.xh));
    Uy = reshape(U(2:2:end, idx), size(grid.xh));
    
    % 绘制x分量
    subplot(4, 2, 2*i-1);
    surf(grid.xh, grid.yh, Ux, 'EdgeColor', 'none');
    title(sprintf('ψ_x at %s', time_labels{i}));
    xlabel('x'); ylabel('y'); zlabel('ψ_x');
    colorbar;
    
    % 绘制y分量
    subplot(4, 2, 2*i);
    surf(grid.xh, grid.yh, Uy, 'EdgeColor', 'none');
    title(sprintf('ψ_y at %s', time_labels{i}));
    xlabel('x'); ylabel('y'); zlabel('ψ_y');
    colorbar;
end

sgtitle('正向伴随方程(30)')

fprintf('计算完成！\n');
end