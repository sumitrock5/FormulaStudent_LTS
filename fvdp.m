function [dydt] = fvdp(throttle_1,throttle,brake_1,brake,st1_1,st1,t,y,Fx,Fy,del_t)

%Delta time interval
t_interval = del_t;

%Inputs made continuous
throttle = throttle_1 + (throttle - throttle_1)*(t/t_interval);
brake = brake_1 + (brake - brake_1)*(t/t_interval);
st1 = st1_1 + (st1 - st1_1)*(t/t_interval);
% st2 = st2_1 + (st2 - st2_1)*(t/t_interval);

if brake>0
    B1=413*brake;
%     B2=413*brake;
%     B3=225*brake;
    B2=225*brake;
else
    B1=0;
%     B2=0;
%     B3=-1;%this is just for sign in case of acceleration
    B2=-1;
end

if y(1)<= 0.05
    B1 = 0;B2=0;
%     B3=0;B4=0;
end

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
Iw = 0.7;
Iz = 86;
R = 0.22;
TLLTD = 0.48;
gear_ratio = 5;

downforce = 0.5*rho*ClA*(y(1)^2);
drag = 0.5*rho*CdA*(y(1)^2);

% SA1=atan((y(2)+a*y(3))/(y(1)-(tf/2)*y(3)))-st1;
% SA2=atan((y(2)+a*y(3))/(y(1)+(tf/2)*y(3)))-st2;
% SA3=atan((y(2)-b*y(3))/(y(1)+(tr/2)*y(3)));
% SA4=atan((y(2)-b*y(3))/(y(1)-(tr/2)*y(3)));
SA1= atan((y(2)+a*y(3))./y(1))-st1;
SA2= atan((y(2)-b*y(3))./y(1));

% v1=((y(2)+a*y(3))^2+(y(1)-(tf/2)*y(3))^2)^0.5;
% v2=((y(2)+a*y(3))^2+(y(1)+(tf/2)*y(3))^2)^0.5;
% v3=((y(2)-b*y(3))^2+(y(1)+(tr/2)*y(3))^2)^0.5;
% v4=((y(2)-b*y(3))^2+(y(1)-(tr/2)*y(3))^2)^0.5;
v1=((y(2)+a*y(3)).^2+(y(1)).^2).^0.5;
v2=((y(2)-b*y(3)).^2+(y(1)).^2).^0.5;

% SR1=(y(4)*R)/(v1*cos(SA1))-1;
% SR2=(y(5)*R)/(v2*cos(SA2))-1;
% SR3=(y(6)*R)/(v3*cos(SA3))-1;
% SR4=(y(7)*R)/(v4*cos(SA4))-1;

SR1=(y(4)*R)./(v1.*cos(SA1))-1;
SR2=(y(5)*R)./(v2.*cos(SA2))-1;

lat_load_tr = Fy*h_cg*2/(tf+tr);
long_load_tr = Fx*h_cg/wheelbase;

% Fz1 = (m*g + downforce)*(1-rwb)/2 - lat_load_tr*TLLTD - long_load_tr/2;
% Fz2 = (m*g + downforce)*(1-rwb)/2 + lat_load_tr*TLLTD - long_load_tr/2;
% Fz3 = (m*g + downforce)*rwb/2 + lat_load_tr*(1-TLLTD) + long_load_tr/2;
% Fz4 = (m*g + downforce)*rwb/2 - lat_load_tr*(1-TLLTD) + long_load_tr/2;
Fz1 = (m*g + downforce)*(1-rwb) - long_load_tr;
Fz2 = (m*g + downforce)*rwb + long_load_tr;

v=sqrt(y(1).^2+y(2).^2);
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

dydt(1)=(1/m)*(fx1+fx2 - drag)+y(3)*y(2);

dydt(2)=(1/m)*(fy1+fy2)-y(3)*y(1);

dydt(3)=(1/Iz)*(fy1*a-fy2*b);

om_max=5000;
if B1>0
    if y(4)>0 && y(4)<2*pi*(om_max/gear_ratio)/60
        dydt(4)=(-2/Iw)*((fxplane1/2)*R+B1);
    else
        dydt(4)=0;
    end
else
    if y(4)>0 && y(4)<2*pi*(om_max/gear_ratio)/60
        B1 = 0;
        dydt(4)=(-2/Iw)*((fxplane1/2)*R+B1);
    else
        dydt(4) = 0;
    end
end
% if B2>0
%     if y(5)>0 && y(5)<2*pi*(om_max/gear_ratio)/60
%         dydt(5)=(-1/Iw)*((fxplane2)*R+B2);
%     else
%         dydt(5)=0;
%     end
% else
%     if y(5)>0 && y(5)<2*pi*(om_max/gear_ratio)/60
%         B2 = 0;
%         dydt(5)=(-1/Iw)*((fxplane2)*R+B2);
%     else
%         dydt(5) = 0;
%     end
% end
if B2>0
    if y(5)>0 && y(5)<2*pi*(om_max/gear_ratio)/60
        dydt(5)=(-2/Iw)*((fxplane2/2)*R+B2);
    else
        dydt(5)=0;
    end
else
    if y(5)>0 && y(5)<2*pi*(om_max/gear_ratio)/60
        B2 = -T_bar_calc(y(5),throttle);
        dydt(5)=(-2/Iw)*((fxplane2/2)*R+B2);
    else
        dydt(5) = 0;
    end
end
% 
% if B4>0
%     if y(7)>0 && y(7)<2*pi*(om_max/gear_ratio)/60
%         dydt(7)=(-1/Iw)*((fxplane4)*R+B4);
%     else
%         dydt(7)=0;
%     end
% else
%     if y(7)>0 && y(7)<2*pi*(om_max/gear_ratio)/60
%         B4 = -T_bar_calc(y(7),throttle);
%         dydt(7)=(-1/Iw)*((fxplane4)*R+B4);
%     else
%         dydt(7) = 0;
%     end
% end

dydt = transpose(dydt);

end