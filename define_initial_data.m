function initial_data = define_initial_data(grid)
%%%输入网格数据grid: grid.xh , grid.yh
%%%输出数据initial_data,存储两种初始数据，一种多项式初始数据，一种振荡初始数据
% % initial_data.polynomial.e0x,  存储多项式初始数据中电场中x分量的值
% % initial_data.polynomial.e0y,  存储多项式初始数据中电场中y分量的值
% % initial_data.polynomial.e1x,  存储多项式初始数据中电场关于时间一阶导数中x分量的值
% % initial_data.polynomial.e1y,  存储多项式初始数据中电场关于时间一阶导数中y分量的值
 
% % initial_data.oscillating.e0x, 存储振荡初始数据中电场中x分量的值
% % initial_data.oscillating.e0y, 存储振荡初始数据中电场中y分量的值
% % initial_data.oscillating.e1x, 存储振荡初始数据中电场关于时间一阶导数中x分量的值
% % initial_data.oscillating.e1y, 存储振荡初始数据中电场关于时间一阶导数中y分量的值

% % 最后绘制这两种初始数据中电场的图像，分为x变量和y变量

    xh = grid.xh;
    yh = grid.yh;
    
    %% 1. 多项式初始数据
    e0x_p = yh.^2 - 1;
    e0y_p = xh.^2 - 1;
    e1x_p = zeros(size(xh));
    e1y_p = zeros(size(xh));
    
    %% 2. 振荡初始数据
    e0x_o = cos(pi*xh) .* sin(pi*yh);
    e0y_o = -sin(pi*xh) .* cos(pi*yh);
    e1x_o = pi/2 * e0x_o;
    e1y_o = pi/2 * e0y_o;
    
    
    %% 存储初始数据
    initial_data.polynomial.e0x = e0x_p;
    initial_data.polynomial.e0y = e0y_p;
    initial_data.polynomial.e1x = e1x_p;
    initial_data.polynomial.e1y = e1y_p;
    
    initial_data.oscillating.e0x = e0x_o;
    initial_data.oscillating.e0y = e0y_o;
    initial_data.oscillating.e1x = e1x_o;
    initial_data.oscillating.e1y = e1y_o;
    
    %% 绘制初始数据
    plot_initial_data(grid, initial_data);
end
function plot_initial_data(grid, initial_data)
    xh = grid.xh;
    yh = grid.yh;
    
    figure(1);
    subplot(2,2,1)
    surf(xh, yh, initial_data.polynomial.e0x, 'EdgeColor', [0.3, 0.3, 0.3], 'EdgeAlpha', 0.5);
    title("E0-x of polynomal initial data")
    
    subplot(2,2,2)
    surf(xh, yh, initial_data.polynomial.e0y, 'EdgeColor', [0.3, 0.3, 0.3], 'EdgeAlpha', 0.5);
    title("E0-y of polynomal initial data")
    
    subplot(2,2,3)
    surf(xh, yh, initial_data.oscillating.e0x, 'EdgeColor', [0.3, 0.3, 0.3], 'EdgeAlpha', 0.5);
    title("E0-x of oscillating initial data")
    
    subplot(2,2,4)
    surf(xh, yh, initial_data.oscillating.e0y, 'EdgeColor', [0.3, 0.3, 0.3], 'EdgeAlpha', 0.5);
    title("E0-y of oscillating initial data")
    
    sgtitle('two types of initial data')
end