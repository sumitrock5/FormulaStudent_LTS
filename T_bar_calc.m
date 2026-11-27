function [T] = T_bar_calc(omega,throttle)
gear_ratio=5;
T_max = 80;
% global Tbar N
% om_max in rpm
om_max= 5000;
% if fac ~= 1
%     om_max = 400000/T_max;%%% in rpm
% else
%     om_max = 5000;    
% end
%omega in rad/s
omega = omega*60/(2*pi);%converted omega in rpm
if omega*gear_ratio<om_max
    T = T_max;
else
    T = 400000/(omega*gear_ratio);
end
% % if T_in < T
% %     T=T_in;
% % end
T = T*gear_ratio*throttle;

end