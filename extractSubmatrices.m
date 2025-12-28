function [M_uu, M_ug, K_uu, K_ug] = extractSubmatrices(M_rot, K_rot, free_dofs, constrained_dofs)
% 从旋转后的矩阵中提取子矩阵块
% 输入:
%   M_rot, K_rot - 旋转后的矩阵
%   free_dofs - 自由自由度索引
%   constrained_dofs - 约束自由度索引
% 输出:
%   各子矩阵块

    M_uu = M_rot(free_dofs, free_dofs);
    M_ug = M_rot(free_dofs, constrained_dofs);
    K_uu = K_rot(free_dofs, free_dofs);
    K_ug = K_rot(free_dofs, constrained_dofs);
    
   
end
