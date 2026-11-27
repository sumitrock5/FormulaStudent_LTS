function [Ux,timestamp]=velocity_profile1(path,car,alpha_f,alpha_r)
    K=path.K;
    s=path.s;

    mu=0.9;
    m=car.m;
    mf=car.mf;
    mr=car.mr;

    g=9.81;
    t=0;

    n=length(K);
    Ux=zeros(1,n);
    Fy=zeros(1,n);
    Fx=zeros(1,n);
    timestamp=zeros(1,n);
    Ux(1)=5;

    for c=2:n

        delta_s=s(c)-s(c-1);
        Fy(c-1)=m*Ux(c-1)*Ux(c-1)*K(c-1);
        Fyf_dash = mf*Ux(c-1)*Ux(c-1)*K(c-1);
        Fyr_dash = mr*Ux(c-1)*Ux(c-1)*K(c-1);

        downforce = 0.5*car.rho*car.ClA*(Ux(c-1).^2);
        % front tire
        Fzf = mf*g+downforce/2;
        sr_f_max = 1;
        sr_f = -sr_f_max:0.0001:sr_f_max;
        Fyf = Fy_comb(Fzf,alpha_f(c-1),sr_f,0);

        % rear tire
        Fzr = mr*g + downforce/2;
        sr_r_max = 1;
        sr_r = -sr_r_max:0.0001:sr_r_max;
        Fyr = Fy_comb(Fzr,alpha_r(c-1),sr_r,0);

        % alpha_tilda function
        sr_f_func = @(F_y) interp1(Fyf, sr_f, F_y);
        sr_r_func = @(F_y) interp1(Fyr, sr_r, F_y);
        
        sr_f_dash = sr_f_func(Fyf_dash);
        sr_r_dash = sr_r_func(Fyr_dash);
        
        if c<3
            Uxprev=0;
        else
            Uxprev=Ux(c-2);
        end
        
        sr_f_dash=abs(sr_f_dash)*sign(Ux(c-1)-Uxprev)
        sr_r_dash=abs(sr_r_dash)*sign(Ux(c-1)-Uxprev)
        
        drag = 0.5*car.rho*car.CdA*(Ux(c-1).^2);
        
        if isnan(sr_f_dash)
            sr_f_dash=0.15*sign(Ux(c)-Ux(c-1));
        end
        if isnan(sr_r_dash)
            sr_r_dash=0.15*sign(Ux(c)-Ux(c-1));
        end
        Fxf=Fx_comb(Fzf,alpha_f(c-1),sr_f_dash,0);
        Fxr=Fx_comb(Fzr,alpha_r(c-1),sr_r_dash,0);

        Fx1=Fxf+Fxr;
        Fz=Fzf+Fzr;

        Ux1=abs(sqrt(Ux(c-1)*Ux(c-1)+(2*(Fx1-drag)*delta_s)/m));
        Ux_max=abs(sqrt(mu*Fz/(m*abs(K(c)))));
        Ux(c)=min([Ux_max Ux1]);
        min([Ux_max Ux1]);
        Fx(c-1)=drag+((Ux(c).^2-Ux(c-1).^2)*0.5/delta_s);
    end
    for c1=1:n-1
        c=n-c1;
        delta_s=s(c+1)-s(c);
        Fy(c)=m*Ux(c)*Ux(c)*K(c);
        Fyf_dash = mf*Ux(c)*Ux(c)*K(c);
        Fyr_dash = mr*Ux(c)*Ux(c)*K(c);

        downforce = 0.5*car.rho*car.ClA*(Ux(c).^2);
        % front tire
        Fzf = mf*g+downforce/2;
        sr_f_max = 1;
        sr_f = -sr_f_max:0.0001:sr_f_max;
        Fyf = Fy_comb(Fzf,alpha_f(c),sr_f,0);

        % rear tire
        Fzr = mr*g + downforce/2;
        sr_r_max = 1;
        sr_r = -sr_r_max:0.0001:sr_r_max;
        Fyr = Fy_comb(Fzr,alpha_r(c),sr_r,0);

        % alpha_tilda function
        sr_f_func = @(F_y) interp1(Fyf, sr_f, F_y);
        sr_r_func = @(F_y) interp1(Fyr, sr_r, F_y);

        sr_f_dash = sr_f_func(Fyf_dash);
        sr_r_dash = sr_r_func(Fyr_dash);
        
        if c<2
            Uxprev=0;
        else
            Uxprev=Ux(c-1);
        end
        
        sr_f_dash=abs(sr_f_dash)*sign(Ux(c)-Uxprev);
        sr_r_dash=abs(sr_r_dash)*sign(Ux(c)-Uxprev);
        
        drag = 0.5*car.rho*car.CdA*(Ux(c).^2);
        
        if isnan(sr_f_dash)
            sr_f_dash=0.15*sign(Ux(c+1)-Ux(c));
        end
        if isnan(sr_r_dash)
            sr_r_dash=0.15*sign(Ux(c+1)-Ux(c));
        end

        Fxf=Fx_comb(Fzf,alpha_f(c),sr_f_dash,0);
        Fxr=Fx_comb(Fzr,alpha_r(c),sr_r_dash,0);
        Fx1=Fxf+Fxr;

        Ux1=abs(sqrt(Ux(c+1)*Ux(c+1)+(2*(Fx1+drag)*delta_s)/m));
        Ux_max=Ux(c);

        Ux(c)=min([Ux_max Ux1]);
        Fx(c)=drag+((Ux(c+1).^2-Ux(c).^2)*0.5/delta_s);

    end
    for c=2:n
        delta_s=s(c)-s(c-1);
        t=t+delta_s/Ux(c-1);
        timestamp(c)=t;
    end
end
