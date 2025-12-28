function [E1,E0_]=HUM(w)
%%%用于共轭梯度法中计算给定初始数据w时，HUM算子的结果
%%输入w,为共轭梯度法中的共轭方向，每一步迭代得到的结果不同，输入的w不同
%%输出E1，E0_,为求解零初值非齐次反向方程在t=0时刻电场关于时间一阶导数的值，以及在t=0时刻电场值的负数，也就是HUM算子的计算结果
%% 参数设置和网格生成
    [params, grid] = initialize_parameters_and_grid();
    
    %% 边界条件设置
    boundary = setup_boundary_conditions(grid);
    
    %% 初始数据
    initial_data=initial_data1(grid,w);
    
    %% 组装质量矩阵和刚度矩阵
    [M, K] = assemble_matrices(grid);
    
    %% 求解正向伴随方程
    U = solve_forward_equation(M, K, grid, params, boundary, initial_data);
    
    %% 计算边界控制
    [G_top,G_bottom,G_left,G_right,G_rb,G_entire]=compute_boundary_control(params,grid,U);
    
    %% 求解反向非齐次方程
    [M_rot, K_rot, boundary_info,T] = transformMatrices_entire(M, K, grid);%坐标系变换
    [free_dofs, constrained_dofs] = getDOFClassification_entire(boundary_info, grid);%提取自由自由度和约束自由度对应的节点
    [M_uu, M_ug, K_uu, K_ug] = extractSubmatrices(M_rot, K_rot, free_dofs, constrained_dofs);
    %得到质量矩阵和刚度矩阵中的自由自由度分块矩阵，以及自由自由度和约束自由度混合的分块矩阵
    [E_free,E,E1,E0_]= solve_backward_equation_entire(G_entire, M_uu, K_uu,M_ug,K_ug,free_dofs,constrained_dofs,grid,params,T);
    
end
function initial_data=initial_data1(grid,w)
    initial_data.oscillating.e0x=w(1:2:grid.n_dim);
    initial_data.oscillating.e0y=w(2:2:grid.n_dim);
    initial_data.oscillating.e1x=w(grid.n_dim+1:2:end);
    initial_data.oscillating.e1y=w(grid.n_dim+2:2:end);
end
