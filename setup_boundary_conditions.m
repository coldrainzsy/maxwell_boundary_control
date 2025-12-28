function boundary = setup_boundary_conditions(grid)
%%%输入网格数据grid: grid.xh , grid.xl , grid.yl
%%%输出数据boundary,     用于存储边界节点的位置
% % boundary.bc_top,    存储上边界节点，即y=1的节点值
% % boundary.bc_bottom, 存储下边界节点，即y=-1的节点值
% % boundary.bc_left,   存储左边界节点，即x=-1的节点值
% % boundary.bc_right,  存储右边界节点，即x=1的节点值

% % boundary.bc_entire, 存储全边界节点，包含上下左右四个边界边上的节点
% % boundary.bc_three,  存储三边界节点，上、左、下三个边界边上的节点
% % boundary.bc_two,    存储两边界节点，上、下两个边界上的节点

% % boundary.dof_homo,  存储全边界齐次边界条件下，对应的自由度，上下边界为x的自由度，左右边界为y的自由度
% % boundary.dof_top,   存储上边界中对应齐次边界条件的自由度，为x的自由度
% % boundary.dof_bottom,存储下边界中对应齐次边界条件的自由度，为x的自由度
% % boundary.dof_left,  存储左边界中对应齐次边界条件的自由度，为y的自由度
% % boundary.dof_right, 存储右边界中对应齐次边界条件的自由度，为y的自由度    
    xh = grid.xh;
    xl = grid.xl;
    yl = grid.yl;
    
    %% 1. 完整边界
    bc_entire = [];
    bc_entire = [bc_entire, sub2ind(size(xh), 1:xl, ones(1, xl))];
    bc_entire = [bc_entire, sub2ind(size(xh), 1:xl, yl*ones(1, xl))];
    bc_entire = [bc_entire, sub2ind(size(xh), ones(1, yl), 1:yl)];
    bc_entire = [bc_entire, sub2ind(size(xh), xl*ones(1, yl), 1:yl)];
    bc_entire = unique(bc_entire);
    
    %% 2. 三边边界
    bc_three = [];
    bc_three = [bc_three, sub2ind(size(xh), 1:xl, ones(1, xl))];
    bc_three = [bc_three, sub2ind(size(xh), ones(1, yl), 1:yl)];
    bc_three = [bc_three, sub2ind(size(xh), xl*ones(1, yl), 1:yl)];
    bc_three = unique(bc_three);
    
    %% 3. 两边边界
    bc_two = [];
    bc_two = [bc_two, sub2ind(size(xh), ones(1, yl), 1:yl)];
    bc_two = [bc_two, sub2ind(size(xh), xl*ones(1, yl), 1:yl)];
    bc_two = unique(bc_two);

    %% 边界自由度
    % 上边界：y=1，切向自由度为x方向
    bc_top = sub2ind(size(xh), ones(1, xl), 1:xl);
    dof_top = 2 * bc_top - 1;
    
    % 下边界：y=-1，切向自由度为x方向
    bc_bottom = sub2ind(size(xh), yl*ones(1, xl), 1:xl);
    dof_bottom = 2 * bc_bottom - 1;
    
    % 左边界：x=-1，切向自由度为y方向
    bc_left = sub2ind(size(xh), 1:yl, ones(1, yl));
    dof_left = 2 * bc_left;
    
    % 右边界：x=1，切向自由度为y方向
    bc_right = sub2ind(size(xh), 1:yl, xl*ones(1, yl));
    dof_right = 2 * bc_right;
    
    % 合并所有齐次边界切向自由度
    dof_homo = unique([dof_top, dof_bottom, dof_left, dof_right]);
    
    %% 存储边界信息
    boundary.bc_top=bc_top;
    boundary.bc_bottom=bc_bottom;
    boundary.bc_left=bc_left;
    boundary.bc_right=bc_right;
    boundary.bc_entire = bc_entire;
    boundary.bc_three = bc_three;
    boundary.bc_two = bc_two;
    boundary.dof_homo = dof_homo;
    boundary.dof_top = dof_top;
    boundary.dof_bottom = dof_bottom;
    boundary.dof_left = dof_left;
    boundary.dof_right = dof_right;
end