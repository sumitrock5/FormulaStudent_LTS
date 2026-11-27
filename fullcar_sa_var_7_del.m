function [y_out,Fx_out,Fy_out] = fullcar_sa_var_7_del(throttle_1,throttle,brake_1,brake,st1_1,st1,y_in,Fx,Fy,del_t)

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
% TLLTD = 0.48;


%Differential equation
M = @(t,y)fvdp(throttle_1,throttle,brake_1,brake,st1_1,st1,t,y,Fx,Fy,del_t);

%Solver Options
options = odeset('RelTol',1e-5,'AbsTol',1e-5,'NonNegative',4:5);

%Delta time interval
t=del_t;

%Solution (ODE45)
sol=ode45(M,[0 t],y_in,options);

p = linspace(0,t,2);

resvx = deval(sol,p,1);
y1 = resvx(2);

resvy = deval(sol,p,2);
y2 = resvy(2);

resyaw = deval(sol,p,3);
y3 = resyaw(2);

resom1 = deval(sol,p,4);
y4 = resom1(2);

resom2 = deval(sol,p,5);
y5 = resom2(2);

% resom3 = deval(sol,p,6);
% y6 = resom3(2);
% 
% resom4 = deval(sol,p,7);
% y7 = resom4(2);


y_out = [y1 y2 y3 y4 y5];

v=sqrt(y1.^2+y2.^2);
downforce = 0.5*rho*ClA*(y1^2);
drag = 0.5*rho*CdA*(y1^2);

% SA1=atan((y2+a*y3)/(y1-(tf/2)*y3))-st1;
% SA2=atan((y2+a*y3)/(y1+(tf/2)*y3))-st2;
% SA3=atan((y2-b*y3)/(y1+(tr/2)*y3));
% SA4=atan((y2-b*y3)/(y1-(tr/2)*y3));

SA1= atan((y2+a*y3)./y1)-st1';
SA2= atan((y2-b*y3)./y1);


% v1=((y2+a*y3)^2+(y1-(tf/2)*y3)^2)^0.5;
% v2=((y2+a*y3)^2+(y1+(tf/2)*y3)^2)^0.5;
% v3=((y2-b*y3)^2+(y1+(tr/2)*y3)^2)^0.5;
% v4=((y2-b*y3)^2+(y1-(tr/2)*y3)^2)^0.5;

v1=((y2+a*y3).^2+(y1).^2).^0.5;
v2=((y2-b*y3).^2+(y1).^2).^0.5;

% SR1=(y4*R)/(v1*cos(SA1))-1;
% SR2=(y5*R)/(v2*cos(SA2))-1;
% SR3=(y6*R)/(v3*cos(SA3))-1;
% SR4=(y7*R)/(v4*cos(SA4))-1;
SR1=(y4*R)./(v1.*cos(SA1))-1;
SR2=(y5*R)./(v2.*cos(SA2))-1;

lat_load_tr_mom = Fy*h_cg;
long_load_tr = Fx*h_cg/wheelbase;

% Fz1 = (m*g + downforce)*(1-rwb)/2 - lat_load_tr_mom*TLLTD/tf - long_load_tr/2;
% Fz2 = (m*g + downforce)*(1-rwb)/2 + lat_load_tr_mom*TLLTD/tf - long_load_tr/2;
% Fz3 = (m*g + downforce)*rwb/2 + lat_load_tr_mom*(1-TLLTD)/tr + long_load_tr/2;
% Fz4 = (m*g + downforce)*rwb/2 - lat_load_tr_mom*(1-TLLTD)/tr + long_load_tr/2;
Fz1 = (m*g + downforce)*(1-rwb) - long_load_tr;
Fz2 = (m*g + downforce)*rwb + long_load_tr;



if Fz1>0
    fyplane1=2*Fy_comb(Fz1/2,SA1,SR1,0);
    fxplane1=2*Fx_comb(Fz1/2,SA1,SR1,0);
else
    fyplane1=0;
    fxplane1=0;
end

if Fz2>0
    fyplane2=2*Fy_comb(Fz2/2,SA2,SR2,0);
    fxplane2=2*Fx_comb(Fz2/2,SA2,SR2,0);
else
    fxplane2=0;
    fyplane2=0;
end

% if Fz3>0
%     fyplane3=tire_E_combi_lat(-Fz3,SA3,SR3);
%     fxplane3=tire_E_combi_longi(-Fz3,SA3,SR3);
% else
%     fyplane3=0;
%     fxplane3=0;
% end
% 
% if Fz4>0
%     fyplane4=tire_E_combi_lat(-Fz4,SA4,SR4);
%     fxplane4=tire_E_combi_longi(-Fz4,SA4,SR4);
% else
%     fxplane4=0;
%     fyplane4=0;
% end

% 
% fx1=fxplane1*cos(st1)-fyplane1*sin(st1);
% fx2=fxplane2*cos(st2)-fyplane2*sin(st2);
% fx3=fxplane3;
% fx4=fxplane4;
% fy1=fxplane1*sin(st1)+fyplane1*cos(st1);
% fy2=fxplane2*sin(st2)+fyplane2*cos(st2);
% fy3=fyplane3;
% fy4=fyplane4;


fx1=fxplane1.*cos(st1)-fyplane1.*sin(st1);
% fx2=fxplane2.*cos(st)-fyplane2.*sin(st);
fx2=fxplane2;
% fx4=fxplane4;
fy1=fxplane1.*sin(st1)+fyplane1.*cos(st1);
% fy2=fxplane2.*sin(st2)+fyplane2.*cos(st2);
% fy3=fyplane3;
fy2=fyplane2;


Fx_out = fx1 + fx2 ;
Fy_out = fy1 + fy2 ;

end
