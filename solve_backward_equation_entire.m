function [E_free,E,E1,E0_]= solve_backward_equation_entire(G_entire, M_uu, K_uu,M_ug,K_ug,free_dofs,constrained_dofs,grid,params,T)
% 求解零初值非齐次反向方程
% 输入:
%   G_entire - 全边界控制G
%   M_uu,K_uu,M_ug,K_ug - 各个子矩阵
%   free_dofs - 自由自由度索引
%   constrained_dofs - 约束自由度索引
%   grid,params - 网格数据和初始参数
%   T - 全局旋转矩阵
% 输出:
%   E_free - 自由自由度对应的电场的解
%   E - 这个零初值非齐次反向方程的解
%   E1，E0_ - 在t=0时刻电场关于时间的一阶导数，以及在t=0时刻电场值的负数，这是HUM算子计算的最终结果，用于共轭梯度法中的计算
% 求解反向非齐次方程
    beta = 1/4;
    gamma = 1/2;
    dt = params.dt;
    Nt = params.Nt;
    
    % 构造系统矩阵
    A_matrix = M_uu + beta * dt^2 * K_uu;
    
    % 初始条件（使用振荡初始数据）
    ET = zeros(length(free_dofs), 1);
    EtT = zeros(length(free_dofs), 1);
    
    % 时间推进
    n_dim = length(ET);
    E_free = zeros(n_dim, Nt+1);

    E_free(:, Nt+1) = ET;
    E_free(:, Nt) = ET + dt * EtT;
    g2_dim=length(constrained_dofs);
    g2=zeros(g2_dim,Nt+1);

    g2(:,Nt-1)=(G_entire(:,Nt-2)-2*G_entire(:,Nt-1)+G_entire(:,Nt))/(dt^2);
    g2(:,Nt)=(G_entire(:,Nt-1)-2*G_entire(:,Nt)+G_entire(:,Nt+1))/(dt^2);
    term1=(2*M_uu - (1/2 - 2*beta + gamma)*dt^2*K_uu) * E_free(:, Nt);
    term2=(M_uu + (1/2 + beta - gamma)*dt^2*K_uu) * E_free(:, Nt+1);
    term3=dt^2*beta*(M_ug*g2(:,Nt-1)+K_ug*G_entire(:,Nt-1));
    term4=dt^2*(1/2-2*beta+gamma)*(M_ug*g2(:,Nt)+K_ug*G_entire(:,Nt));
    term5=dt^2*(1/2+beta-gamma)*(M_ug*g2(:,Nt)+K_ug*G_entire(:,Nt+1));
    F1=term1-term2-term3-term4-term5;
        
    E_free(:,Nt-1)=A_matrix\F1;
    for n = Nt-1:-1:3
        g2(:,n-1)=(G_entire(:,n-2)-2*G_entire(:,n-1)+G_entire(:,n))/(dt^2);
        g2(:,n)=(G_entire(:,n-1)-2*G_entire(:,n)+G_entire(:,n+1))/(dt^2);
        Fn = (2*M_uu - (1/2 - 2*beta + gamma)*dt^2*K_uu) * E_free(:, n) ...
             - (M_uu + (1/2 + beta - gamma)*dt^2*K_uu) * E_free(:, n+1)...
             -dt^2*beta*(M_ug*g2(:,n-1)+K_ug*G_entire(:,n-1))...
             -dt^2*(1/2-2*beta+gamma)*(M_ug*g2(:,n)+K_ug*G_entire(:,n))...
             -dt^2*(1/2+beta-gamma)*(M_ug*g2(:,n)+K_ug*G_entire(:,n+1));
        E_free(:, n-1) = A_matrix \ Fn;
        if mod(n, 50) == 0
            fprintf('已完成反向时间步: %d/%d\n', n, Nt+1);
        end
    end
    g2(:,1)=(G_entire(:,1)-2*G_entire(:,2)+G_entire(:,3))/(dt^2);
    g2(:,3)=(G_entire(:,2)-2*G_entire(:,3)+G_entire(:,4))/(dt^2);
    F2=(2*M_uu - (1/2 - 2*beta + gamma)*dt^2*K_uu) * E_free(:, 2) ...
             - (M_uu + (1/2 + beta - gamma)*dt^2*K_uu) * E_free(:, 3)...
             -dt^2*beta*(M_ug*g2(:,1)+K_ug*G_entire(:,1))...
             -dt^2*(1/2-2*beta+gamma)*(M_ug*g2(:,2)+K_ug*G_entire(:,2))...
             -dt^2*(1/2+beta-gamma)*(M_ug*g2(:,3)+K_ug*G_entire(:,3));
    E_free(:,1)=A_matrix\F2;
    
    E=zeros(length(free_dofs)+length(constrained_dofs),Nt+1);
    E(free_dofs,:)=E_free;
    E(constrained_dofs,1:Nt)=-G_entire(:,1:Nt);%%%%%可能有问题
    
    E=T'*E;

    E0_=-E(:,1);
    E1=(E(:,2)-E(:,1))/dt;
    plot_backward_solution(params,grid,E);
    fprintf('反向方程求解完成。\n');
    
end

function plot_backward_solution(params,grid,E)
%% 提取特定时刻的解并可视化
time_indices = [1, round(params.Nt/2), round(7*params.Nt/8), params.Nt+1];
time_labels = {'t = 0', sprintf('t = T/2 = %.2f', params.T/2), ...
               sprintf('t = 7T/8 = %.2f', 7*params.T/8), sprintf('t = T = %.2f', params.T)};

figure(4);
for i = 1:4
    idx = time_indices(i);
    
    % 提取x分量和y分量
    Ux = reshape(E(1:2:end, idx), size(grid.xh));
    Uy = reshape(E(2:2:end, idx), size(grid.xh));
    
    % 绘制x分量
    subplot(4, 2, 2*i-1);
    surf(grid.xh, grid.yh, Ux, 'EdgeColor', 'none');
    title(sprintf('E_x at %s', time_labels{i}));
    xlabel('x'); ylabel('y'); zlabel('ψ_x');
    colorbar;
    
    % 绘制y分量
    subplot(4, 2, 2*i);
    surf(grid.xh, grid.yh, Uy, 'EdgeColor', 'none');
    title(sprintf('E_y at %s', time_labels{i}));
    xlabel('x'); ylabel('y'); zlabel('ψ_y');
    colorbar;
end

sgtitle('反向方程(31)的解')

fprintf('计算完成！\n');
end