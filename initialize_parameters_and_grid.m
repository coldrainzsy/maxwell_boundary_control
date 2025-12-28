function [params, grid] = initialize_parameters_and_grid()
%%%初始化参数和网格数据
%%params存储
%%params.Nx，x方向的网格数，一般选取2的次幂，32、64、128等，网格为矩形网格，因总区域为正方形
%%params.h，为空间步长，对应每个网格的边长
%%params.T，为最终时间
%%params.dt，为时间步长，选取h/sqrt(2)，或者h/4
%%params.Nt，为时间步数
%%params.t，存储时间向量

%%%grid存储
%%grid.xh，为x坐标网格矩阵
%%grid.yh，为y坐标网格矩阵
%%grid.xl，为x方向节点个数
%%grid.yl，为y方向节点个数，这里选取的为正方形区域，所以xl和yl相等
%%grid.D，为总区域，[-1,1,-1,1]
%%grid.elem，为有限元单元节点对应的矩阵，序号顺序为左下，右下，右上，左上，逆时针
%%grid.n_elem，为单元总数，大小为Nx*Nx
%%grid.n_nodes，为节点总数，为(Nx+1)*(Nx+1)
%%grid.n_dim，为总自由度，大小为2*grid.n_nodes，考虑二维区域，一个节点有两个自由度x和y


    %% 空间初始化
    D = [-1, 1, -1, 1];  % 空间定义域 [x_min, x_max, y_min, y_max]
    L = D(2) - D(1);     % 空间长度
    Nx = 32;             % x方向网格数
    h = L / Nx;          % 空间步长
    
    %% 时间初始化
    T = 5;               % 总时间
    dt = h / 4;    % 时间步长（根据CFL条件设置）
    Nt = ceil(T / dt);   % 总时间步数
    
    %% 网格生成
    % 生成二维网格（x从D(1)到D(2)，y从D(4)到D(3)，步长为h）
    [xh, yh] = meshgrid(D(1):h:D(2), D(4):-h:D(3));
    xl = size(xh, 2);    % x方向网格尺寸
    yl = size(xh, 1);    % y方向网格尺寸
    
    %% 存储参数（时间、空间等数值参数）
    params.Nx = Nx;      % x方向网格数
    params.h = h;        % 空间步长
    params.T = T;        % 总时间
    params.dt = dt;      % 时间步长
    params.Nt = Nt;      % 总时间步数
    params.t = [0:dt:dt*(Nt-1), 5];  % 时间向量（确保终点为T=5）
    
    %% 存储网格信息（坐标、单元等结构信息）
    grid.xh = xh;        % x坐标网格矩阵
    grid.yh = yh;        % y坐标网格矩阵
    grid.xl = xl;        % x方向尺寸
    grid.yl = yl;        % y方向尺寸
    grid.D = D;          % 定义域
    
    %% 单元信息（生成网格单元与节点的对应关系）
    elem = zeros(Nx*Nx, 4);  % 每个单元包含4个节点（四边形单元）
    for j = 1:Nx
        for i = 1:Nx
            e = (j-1)*Nx + i;  % 单元编号
            % 单元的4个节点编号（按特定顺序排列）
            elem(e,1) = (j-1)*(Nx+1) + i + 1;
            elem(e,2) = j*(Nx+1) + i + 1;
            elem(e,3) = j*(Nx+1) + i;
            elem(e,4) = (j-1)*(Nx+1) + i;
        end
    end
   
    grid.elem = elem;        % 单元-节点对应矩阵
    grid.n_elem = size(elem, 1);  % 单元总数
    grid.n_nodes = numel(xh);     % 节点总数
    grid.n_dim = 2 * grid.n_nodes;  % 总自由度（2D问题，每个节点2个自由度）
    
end
