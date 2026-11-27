%Ensure all scaling factors are as desired 
%Fz input positive
%Fy is negative for positive sa

function [Fy_pure] = Fy_pure(Fz,sa,ia)

Fz = max(0,Fz);

%Testing to reality conversion factor
factor = 1;

% Coefficients
pcy1 = 1.326814;
pdy1 = 2.864842;
pdy2 = -0.2034588;
pdy3 = 16.34651;
pey1 = 0.3490419;
pey2 = -0.1678653;
pey3 = -0.3269399;
pey4 = 9.915969;
pky1 = -55.83092;
pky2 = 2.324092;
pky3 = 2.312585;

%Uncomment to consider shift
phy1 = -0.002016652;
phy2 = -0.001237494;
phy3 = -0.09332063;
pvy1 = -0.01651136;
pvy2 = -0.01226892;
pvy3 = -0.2697128;
pvy4 = 2.401588;

%Uncomment to not consider shift
% phy1 = 0;
% phy2 = 0;
% phy3 = 0;
% pvy1 = 0;
% pvy2 = 0;
% pvy3 = 0;
% pvy4 = 0;

%Scaling factor
lambda_cy = 1;
lambda_ky = 1;
lambda_muy = 1;
lambda_ey = 1;
lambda_hy = 1;
lambda_vy = 1;
lambda_iay = 1;
lambda_fz0 = 1;

%Reference normal load for non-dimensionalization
Fz0 = 700;

%Scaled inclination angle
iay = ia.*lambda_iay;

%Dimensionless tire load
dfz = (Fz-Fz0)/Fz0;

%Peak factor
muy = (pdy1+pdy2*dfz).*(1-pdy3*iay.*iay).*lambda_muy;
Dy = muy.*Fz;

%Shape factor
Cy = pcy1*lambda_cy;

%Longitudinal slip stiffness 
Ky0 = Fz0*pky1*sin(2*atan(Fz./(pky2*Fz0*lambda_fz0))).*lambda_ky*lambda_fz0;
Ky = Ky0.*(1-pky3*abs(iay));

%Stiffness factor
By = Ky./(Cy.*Dy);

%Horzontal shift
shy = (phy1+phy2*dfz)*lambda_hy+phy3.*iay;
sa_y = sa+shy;

%Vertical shift
svy = Fz.*((pvy1+pvy2*dfz).*lambda_vy+(pvy3+pvy4).*iay).*lambda_muy;

%Curvature factor
Ey = (pey1+pey2*dfz).*(1-(pey3+pey4.*iay)*sign(sa_y)).*lambda_ey;

Fy_pure = factor*(Dy.*sin((Cy.*atan(By.*sa_y - Ey.*(By.*sa_y - atan(By.*sa_y)))))+svy);


end