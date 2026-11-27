function [A_eq,b_eq,A_in,b_in]=matrix_calculation(Ux,path,timestamp)

    %K=curvature
    %Ux=velocity profile
    %s=path length
    load('RacingCar.mat');

    N=length(path.s);
    mf=car.mf;
    mr=car.mr;
    Iz=car.I;
    a=car.a;
    b=car.b;
    g=9.81;
    m=car.m;

    %% Construct tire model table
    dalpha = 0.0001;
    diff_num = @(f,x,dx) (f(x+dx)-f(x-dx))/(2*dx);

    % front tire
    Fzf = mf*g;
    alpha_f_max = 0.2;
    alpha_f=-alpha_f_max:dalpha:alpha_f_max;
            
    

    % rear tire
    Fzr = mr*g;
    alpha_r_max = 0.2;
    alpha_r=-alpha_r_max:dalpha:alpha_r_max;
    

    

    %% calculating the matrices for defining the optimization problem


    A_eq = zeros(5*(N+1), 6*N);
    b_eq = zeros(5*(N+1), 1);

    for c=1:N-1
        %time interval
        Ts=timestamp(c+1)-timestamp(c);

        %calculating lateral forces
        Fyf_dash=mf*Ux(c)*Ux(c)*path.K(c);
        Fyr_dash=mr*Ux(c)*Ux(c)*path.K(c);
        
        
        
%         if Fyf_dash>0
%             alpha_f=-alpha_f_max:dalpha:0;
%             alpha_r=-alpha_r_max:dalpha:0;
%         else
%             alpha_f=0:dalpha:alpha_f_max;
%             alpha_r=0:dalpha:alpha_r_max;
%         end
        
        Fyf = Fy_comb(Fzf,alpha_f,0.15*sign(Ux(c+1)-Ux(c)),0);
        Fyr = Fy_comb(Fzr,alpha_r,0.15*sign(Ux(c+1)-Ux(c)),0);
        
        % alpha_tilda function
        alpha_f_func = @(F_y) interp1(Fyf, alpha_f, F_y);
        alpha_r_func = @(F_y) interp1(Fyr, alpha_r, F_y);

        % C_tilda function
        Fyf_func = @(alpha) interp1(alpha_f, Fyf, alpha, 'pchip', 'extrap');
        Fyr_func = @(alpha) interp1(alpha_r, Fyr, alpha, 'pchip', 'extrap');
        Cf_func = @(alpha) diff_num(Fyf_func, alpha, dalpha);
        Cr_func = @(alpha) diff_num(Fyr_func, alpha, dalpha);
        
        %calculating slip angles
        alpha_f_dash = alpha_f_func(Fyf_dash);
        alpha_r_dash = alpha_r_func(Fyr_dash);
        %calculating slopes
        Cf = -Cf_func(alpha_f_dash);
        Cr = -Cr_func(alpha_r_dash);


        %calculating coefficient matrix
        A=zeros(5,5);
        B=zeros(5,1);
        d=zeros(5,1);
        A(1,2)=Ux(c);
        A(1,4)=Ux(c);
        A(2,3)=1;
        A(5,3)=1;
        A(4,4)=-(Cf+Cr)/(m*Ux(c));
        A(3,3)=-(a*a*Cf+b*b*Cr)/(Ux(c)*Iz);
        A(4,3)=((b*Cr-a*Cf)/(m*Ux(c)*Ux(c)))-1;
        A(3,4)=(b*Cr-a*Cf)/Iz;

        B(3)=a*Cf/Iz;
        B(4)=Cf/(m*Ux(c));

        d(3)=(a*alpha_f_dash*Cf- Cr*b*alpha_r_dash+a*Fyf_dash-b*Fyr_dash)/Iz;
        d(4)=(alpha_f_dash*Cf+alpha_r_dash*Cr+Fyf_dash+Fyr_dash)/(m*Ux(c));
        d(2)=-Ux(c)*path.K(c);

        %discretizing the matrices
        d_k=d*Ts;

        C = [1 0 0 0 0];
        D = 0;
        [A_k, B_k, ~, ~] = c2dm(A, B, C, D, Ts);
        % define current row and column indices
        row_idx = 5*(c-1);
        col_idx = 6*(c-1);

        A_eq(row_idx+1:row_idx+5, col_idx+7:col_idx+12) = [eye(5), zeros(5,1)];     % block (i,i+1)
        A_eq(row_idx+1:row_idx+5, col_idx+1:col_idx+6) = -[A_k, B_k];               % block (i,i)
        b_eq(row_idx+1:row_idx+5, 1) = d_k;                     

    end


    % N-th row: initial condition
    A_eq(5*(N-1)+1:5*(N-1)+5, 1:6) = [eye(5), zeros(5,1)];                          % block (N,1)
    b_eq(5*(N-1)+1:5*(N-1)+5, 1) = [0; 0; 0; 0; path.psi(1)];                       % block (N,1)

    % (N+1)-th row: final condition
    A_eq(5*N+1:5*N+5, 6*(N-1)+1:6*(N-1)+6) = [diag([1 1 1 1 0]), zeros(5,1)];       % block (N+1,N)
    b_eq(5*N+1:5*N+5, 1) = [0; 0; 0; 0; 0];


    %% Construct inequality contraints 15c 
    % initialize A_in and b_in
    A_in = zeros(8*N, 6*N);
    b_in = zeros(8*N, 1);

    for c = 1:N
        G_k = [1, 0, 0, 0, 0, 0; ...
               0, 0, a/Ux(c), 1, 0,-1; ...
               0, 0,-b/Ux(c), 1, 0, 0; ... 
               0, 0, 0, 0, 0, 1];
        b_in_k_max = [path.w_l(c); ...
                      alpha_f_max; ...
                      alpha_r_max; ...
                      car.steer_max];
        b_in_k_min = [ path.w_r(c); ...
                      -alpha_f_max; ...
                      -alpha_r_max; ...
                       car.steer_min];

        row_idx = 8*(c-1);
        col_idx = 6*(c-1);
        A_in(row_idx+1:row_idx+8, col_idx+1:col_idx+6) = [ G_k; ...    % block (i,i)
                                                          -G_k];
        b_in(row_idx+1:row_idx+8, 1) = [ b_in_k_max; ...
                                        -b_in_k_min];                  % block (i,1)
    end
end

