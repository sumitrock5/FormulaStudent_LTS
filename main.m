function [y_out,beta,Fx_1,Fy_1,drag,SA1,SA2] = main(throttle,brake,st,v_current,v_ref,timestamp,yv,vy)

Vin = (v_current.^2-vy.^2)^0.5;

n = numel(throttle);


%data
rho = 1.225;
ClA = 3.844;
CdA = 1.602;
m = 315;
h_cg = 0.28;
tf = 46*0.0254;
tr = 45*0.0254;
wheelbase = 1.549;
rwb = 0.52;
a = wheelbase*rwb;
b = wheelbase*(1-rwb);
g = 9.81;
R = 0.22;
TLLTD = 0.48;



%Pre-definitions
y1 = zeros(1,n);
y2 = zeros(1,n);
y3 = zeros(1,n);
y4 = zeros(1,n);
y5 = zeros(1,n);
% y6 = zeros(1,n);
% y7 = zeros(1,n);
Fx = zeros(1,n);
Fy = zeros(1,n);
v = zeros(1,n);
v_int = zeros(1,n);

%Initial Conditions
y1(1) = Vin;
y2(1) = vy;
y3(1) = yv;
y4(1) = (Vin^2+(vy+yv*a)^2)^0.5/0.22;
y5(1) = (Vin^2+(vy-yv*b)^2)^0.5/0.22;
% y6(1) = Vin/0.22;
% y7(1) = Vin/0.22;
v(1) = (y1(1)^2+y2(1)^2)^0.5;

for i = 1:n-1
    
    y_in = [y1(i),y2(i),y3(i),y4(i),y5(i)];
    
    [y_out,Fx(i+1),Fy(i+1)] = fullcar_sa_var_7_del(throttle(i),throttle(i+1),brake(i),brake(i+1),...
        st(i),st(i+1),y_in,Fx(i),Fy(i),timestamp(i));
    
    y1(i+1) = y_out(1);
    y2(i+1) = y_out(2);
    y3(i+1) = y_out(3);
    y4(i+1) = y_out(4);
    y5(i+1) = y_out(5);
%     y6(i+1) = y_out(6);
%     y7(i+1) = y_out(7);
    
    v(i+1) = (y1(i+1)^2+y2(i+1)^2)^0.5;
    
    t = timestamp(i);
    v_int(i+1) = v_int(i) + v(i+1)*t;
    
    if v(i+1) > v_ref
        brake(i+1) = 0.1*(v(i+1) - v_ref);
        if brake(i+1) > 1
            brake(i+1) = 1;
        end
    elseif v(i+1) < v_ref
        throttle(i+1) = 0.8*(v_ref - v(i+1)) + 1*(v_ref*i*t - v_int(i+1));
        if throttle(i+1) > 1
            throttle(i+1) = 1;
        end
        if throttle(i+1) < 0
            throttle(i+1) = 0;
        end
    end
    
    
end




downforce = 0.5*rho*ClA*(y1.^2);

% SA1=atan((y2+a*y3)./(y1-(tf/2)*y3))-st1;
% SA2=atan((y2+a*y3)./(y1+(tf/2)*y3))-st2;
% SA3=atan((y2-b*y3)./(y1+(tr/2)*y3));
% SA4=atan((y2-b*y3)./(y1-(tr/2)*y3));
SA1= atan((y2+a*y3)./y1)-st';
SA2= atan((y2-b*y3)./y1);

% v1=((y2+a*y3).^2+(y1-(tf/2)*y3).^2).^0.5;
% v2=((y2+a*y3).^2+(y1+(tf/2)*y3).^2).^0.5;
% v3=((y2-b*y3).^2+(y1+(tr/2)*y3).^2).^0.5;
% v4=((y2-b*y3).^2+(y1-(tr/2)*y3).^2).^0.5;
v1=((y2+a*y3).^2+(y1).^2).^0.5;
v2=((y2-b*y3).^2+(y1).^2).^0.5;

SR1=(y4*R)./(v1.*cos(SA1))-1;
SR2=(y5*R)./(v2.*cos(SA2))-1;
% SR3=(y6*R)./(v3.*cos(SA3))-1;
% SR4=(y7*R)./(v4.*cos(SA4))-1;

lat_load_tr_mom = Fy*h_cg;
long_load_tr = Fx*h_cg/wheelbase;

% Fz1 = (m*g + downforce)*(1-rwb)/2 - lat_load_tr_mom*TLLTD/tf - long_load_tr/2;
% Fz2 = (m*g + downforce)*(1-rwb)/2 + lat_load_tr_mom*TLLTD/tf - long_load_tr/2;
% Fz3 = (m*g + downforce)*rwb/2 + lat_load_tr_mom*(1-TLLTD)/tr + long_load_tr/2;
% Fz4 = (m*g + downforce)*rwb/2 - lat_load_tr_mom*(1-TLLTD)/tr + long_load_tr/2;
Fz1 = (m*g + downforce)*(1-rwb) - long_load_tr;
Fz2 = (m*g + downforce)*rwb + long_load_tr;

for i = 1:n
    
    if Fz1>0
        fyplane1(i)=2*Fy_comb(Fz1(i)/2,SA1(i),SR1(i),0);
        fxplane1(i)=2*Fx_comb(Fz1(i)/2,SA1(i),SR1(i),0);
    else
        fyplane1(i)=0;
        fxplane1(i)=0;
    end
    
    if Fz2>0
        fyplane2(i)=2*Fy_comb(Fz2(i)/2,SA2(i),SR2(i),0);
        fxplane2(i)=2*Fx_comb(Fz2(i)/2,SA2(i),SR2(i),0);
    else
        fxplane2(i)=0;
        fyplane2(i)=0;
    end
    
%     if Fz3>0
%         fyplane3(i)=tire_E_combi_lat(-Fz3(i),SA3(i),SR3(i));
%         fxplane3(i)=tire_E_combi_longi(-Fz3(i),SA3(i),SR3(i));
%     else
%         fyplane3(i)=0;
%         fxplane3(i)=0;
%     end
    
%     if Fz4>0
%         fyplane4(i)=tire_E_combi_lat(-Fz4(i),SA4(i),SR4(i));
%         fxplane4(i)=tire_E_combi_longi(-Fz4(i),SA4(i),SR4(i));
%     else
%         fxplane4(i)=0;
%         fyplane4(i)=0;
%     end
    
end

fx1=fxplane1.*cos(st)-fyplane1.*sin(st);
% fx2=fxplane2.*cos(st)-fyplane2.*sin(st);
fx2=fxplane2;
% fx4=fxplane4;
fy1=fxplane1.*sin(st)+fyplane1.*cos(st);
% fy2=fxplane2.*sin(st2)+fyplane2.*cos(st2);
% fy3=fyplane3;
fy2=fyplane2;

Fx_1 = fx1 + fx2 ;
Fy_1 = fy1 + fy2 ;

drag = 0.5*rho*CdA*(y1.^2);
beta = atan(y2./y1);

end