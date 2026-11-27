function [Ux,timestamp]=velocity_profile(path,car)
    K=path.K;
    s=path.s;

    mu=0.3;
    m=car.m;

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

        downforce = 0.5*car.rho*car.ClA*(Ux(c-1).^2);
        Fz = m*g + downforce;
        drag = 0.5*car.rho*car.CdA*(Ux(c-1).^2);

        if mu*mu*Fz*Fz-Fy(c-1)*Fy(c-1)>0
            Fx1=sqrt(mu*mu*Fz*Fz-Fy(c-1)*Fy(c-1));
        else
            Fx1=0;
        end
        Ux1=sqrt(Ux(c-1)*Ux(c-1)+(2*(Fx1-drag)*delta_s)/m);
        Ux_max=sqrt(mu*Fz/(m*abs(K(c))));
        Ux(c)=min([Ux_max Ux1]);
        Fx(c-1)=drag+((Ux(c).^2-Ux(c-1).^2)*0.5/delta_s);
    end
    for c1=1:n-1
        c=n-c1;
        delta_s=s(c+1)-s(c);
        Fy(c)=m*Ux(c)*Ux(c)*K(c);

        downforce = 0.5*car.rho*car.ClA*(Ux(c).^2);
        Fz = m*g + downforce;
        drag = 0.5*car.rho*car.CdA*(Ux(c).^2);

        if mu*mu*Fz*Fz-Fy(c)*Fy(c)>0
            Fx1=sqrt(mu*mu*Fz*Fz-Fy(c)*Fy(c));
        else
            Fx1=0;
        end

        Ux1=sqrt(Ux(c+1)*Ux(c+1)+(2*(Fx1+drag)*delta_s)/m);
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
