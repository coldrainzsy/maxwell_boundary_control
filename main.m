function main()
%%%%共轭梯度法更新初始数据e的主程序
%%用到的函数有
%  [params, grid] = initialize_parameters_and_grid();
%  boundary = setup_boundary_conditions(grid);
%  initial_data = define_initial_data(grid);
%  [e1,e0_]=HUM(w0);

[params, grid] = initialize_parameters_and_grid();
boundary = setup_boundary_conditions(grid);
initial_data = define_initial_data(grid);

E0=zeros(grid.n_dim,1);
E1=zeros(grid.n_dim,1);

% E0(1:2:end)=initial_data.oscillating.e0x;
% E0(2:2:end)=initial_data.oscillating.e0y;
% E1(1:2:end)=initial_data.oscillating.e1x;
% E1(2:2:end)=initial_data.oscillating.e1y;

E0(1:2:end)=initial_data.polynomial.e0x;
E0(2:2:end)=initial_data.polynomial.e0y;
E1(1:2:end)=initial_data.polynomial.e1x;
E1(2:2:end)=initial_data.polynomial.e1y;

[M, K,Me,Ke] = assemble_matrices(grid);%K_curl_div用于计算Y空间内积和范数
for dof = boundary.dof_homo
        M(dof, :) = 0;
        M(:, dof) = 0;
        M(dof, dof) = 1;

        K(dof, :) = 0;
        K(:, dof) = 0;
        K(dof, dof) = 1;
end
a=zeros(grid.n_dim,grid.n_dim);
A_Y=[K,a;a,M];%%组装为计算Y空间内积和范数平方的矩阵

[My, Ky,Me,Ke] = assemble_matrices(grid);%K_curl_div用于计算对偶积，对偶范数
for dof = boundary.dof_homo
        My(dof, :) = 0;
        My(:, dof) = 0;
        My(dof, dof) = 1;

        Ky(dof, :) = 0;
        Ky(:, dof) = 0;
        Ky(dof, dof) = 1;
end

b=My*E1;
g00=-(Ky\b);
g01=E0;
g0=[g00;g01];
w0=g0;
e0=zeros(grid.n_dim*2,1);
k=0;
tolerance=1e-3;
norm_g=g0'*A_Y*g0;
max_iter=10;
while k < max_iter
%while (norm_g > tolerance) && (k < max_iter)
    norm_w0=w0'*A_Y*w0;

    %计算HUM算子
    [e1,e0_]=HUM(w0);
    
    norm_e1=e1'*M*e1
    norm_e0=(-e0_)'*K*(-e0_)

    u1=E1-e1;
    W1=Ky\(My*u1);
    error_E1=sqrt(W1'*Ky*W1)/sqrt((Ky\(My*E1))'*Ky*(Ky\(M*E1)));
    u0=E0+e0_;
    error_E0=sqrt(dot(u0,u0))/sqrt(dot(E0,E0));
    %找到g~(k+1)
    b=M*e1;
    g_0=K\b;
    g_1=e0_;    
    %g_=[e1;e0_];
    g_=[g_0;g_1];
    pp=g0'*A_Y*g0;
    ppp=g_'*A_Y*w0;
    %计算共轭梯度步长rho
    
    p=(g0'*A_Y*g0)/(w0'*A_Y*g_);
    %更新初值e(k+1)
    e=e0-p*w0;
    %更新残差提升g(k+1)
    g=g0-p*g_;
    %更新参数gamma
    r1=g'*A_Y*g;
    r2=g0'*A_Y*g0;
    r=(g'*A_Y*g)/(g0'*A_Y*g0);
    %更新共轭方向w(k+1)
    w=g+r*w0;
    %更新迭代次数k
    k=k+1;

    norm_g=g'*A_Y*g
    
    e0=e;
    g0=g;
    w0=w;
end