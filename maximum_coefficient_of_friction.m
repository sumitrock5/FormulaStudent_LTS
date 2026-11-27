function mu_max=maximum_coefficient_of_friction(max_sa,max_sr,max_Fz,min_Fz)
    %round off the maximum values 
    max_sa=round(max_sa*10000)/10000;
    max_sr=round(max_sr*10000)/10000;
    max_Fz=round(max_Fz);
    min_Fz=round(min_Fz);
    
    Fy=zeros(max_sa*10000,max_sr*10000);
    Fx=zeros(max_sa*10000,max_sr*10000);
    F_max=0;

    sa=0.0001:0.0001:max_sa;
    for Fz=min_Fz:10:max_Fz
        for i=1:max_sr*10000
            sr=0.0001*i;
            Fy(:,i)=Fy_comb(Fz,sa,sr,0);
            Fx(:,i)=Fx_comb(Fz,sa,sr,0);
            [F,c]=max(sqrt(Fx(:,i).*Fx(:,i)+Fy(:,i).*Fy(:,i)));
            if F>F_max
                    F_max=F;
                    sr_max=sr;
                    Fz_max=Fz;
                    sa_max=0.0001*c;
                    Fx_max=Fx(c,i);
                    Fy_max=Fy(c,i);
            end
        end
    end
    mu_max=F_max/Fz;
end   
