function [free_dofs, constrained_dofs] = getDOFClassification_entire(boundary_info, grid)
% 获取自由度和约束自由度的分类
% 输入:
%   boundary_info - 边界信息
%   grid.n_nodes - 节点总数
% 输出:
%   free_dofs - 自由自由度索引 (内部节点 + 边界法向分量)
%   constrained_dofs - 约束自由度索引 (边界切向分量)

    % 所有边界节点的切向自由度都是约束的
    constrained_dofs = [];
    
    for i = 1:length(boundary_info.all_boundary)
        node_idx = boundary_info.all_boundary(i);
        % 切向自由度是第二个分量
        constrained_dof = 2 * node_idx;
        constrained_dofs = [constrained_dofs; constrained_dof];
    end
    
    % 所有自由度
    all_dofs = (1:2*grid.n_nodes)';
    
    % 自由自由度 = 所有自由度 - 约束自由度
    free_dofs = setdiff(all_dofs, constrained_dofs);
    
    
end
