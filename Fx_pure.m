%Ensure all scaling factors are as desired 
%Fz input positive
%Fx is positive for positive sr

function [Fx_pure] = Fx_pure(Fz,sr,ia)

sign_sr = sign(sr);
sr = sr.*sign_sr;

Fz = max(0,Fz);


% n_fz = numel(Fz);
% 
% for k = 1:n_fz
%    if Fz(k) > 1240
%        Fz(k) = 1240;
%    end
% end

%Testing to reality conversion factor
factor = 1;

%Coefficients - OptimumT - does not match with data!!
% pcx1 = 1.49036;
% pdx1 = -2.738101;
% pdx2 = 0.5430712;
% pdx3 = 24.5598;
% pex1 = 0.893725;
% pex2 = -0.2756435;
% pex3 = -2.464648;
% pex4 = 0.109316;
% pkx1 = 42.59975;
% pkx2 = 0.02883651;
% pkx3 = -0.3009292;
% phx1 = 0.001856512;
% phx2 = -0.002824668;
% pvx1 = -0.07241556;
% pvx2 = 0.1319302;

%Coefficients - Curve-fitting 
pcx1 = 1.2167;
pdx1 = -3.1095*0.9;
pdx2 = 0.99152*0.2;
% pdx1 = -3.1095;
% pdx2 = 0.99152;
pdx3 = 0.0112;
pex1 = 0.1271;
pex2 = 0.1841;
pex3 = -0.5221*0;
% pex3 = -0.5221;
pex4 = 5.9411;
pkx1 = 61.94;
pkx2 = -0.0030;
pkx3 = -0.4372;

%Uncomment to consider shift
% phx1 = 0.001856512;
% phx2 = -0.002824668;
% pvx1 = -0.07241556;
% pvx2 = 0.1319302;

%Uncomment to not consider shift
phx1 = 0;
phx2 = 0;
pvx1 = 0;
pvx2 = 0;


%Scaling factor
lambda_cx = 1.2;
lambda_kx = 1;
lambda_mux = 1;
lambda_ex = 1;
lambda_hx = 1;
lambda_vx = 1;
lambda_iax = 1;

%Reference normal load for non-dimensionalization
% Fz0 = 700;         %For OptimumT
Fz0 = 684;          %For curve-fitting

%Dimensionless tire load
dfz = (Fz-Fz0)/Fz0;

%Scaled inclination angle
iax = ia.*lambda_iax;

%Peak factor
mux = (pdx1+pdx2*dfz).*(1-pdx3*iax.*iax).*lambda_mux;
Dx = mux.*Fz;

%Shape factor
Cx = pcx1*lambda_cx;

%Longitudinal slip stiffness 
Kx = Fz.*(pkx1+pkx2.*dfz).*exp(pkx3.*dfz).*lambda_kx;

%Stiffness factor
Bx = Kx./(Cx.*Dx);

%Horzontal shift
shx = (phx1+phx2*dfz)*lambda_hx;
sr_x = sr+shx;

%Vertical shift
svx = Fz.*(pvx1+pvx2*dfz).*lambda_vx.*lambda_mux;

%Curvature factor
Ex = (pex1+pex2*dfz+pex3*dfz.^2).*(1-pex4*sign(sr_x)).*lambda_ex;


Fx_pure = factor*(Dx.*sin((Cx.*atan(Bx.*sr_x - Ex.*(Bx.*sr_x - atan(Bx.*sr_x)))))+svx);


Fx_pure = Fx_pure.*sign_sr;


end

