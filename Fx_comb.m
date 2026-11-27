function [Fx_comb] = Fx_comb(Fz,sa,sr,ia)

Fz = max(0,Fz);

%Fx pure
Fx0 = Fx_pure(Fz,sr,ia);

%Coefficients - OptimumT - incorrect!!
% rbx1 = -236.1257;
% rbx2 = 1689.388;
% rcx1 = 2.934124;
% rex1 = -1.144371;
% rex2 = -0.2347566;
% rhx1 = 0.002185963;

%Coefficients - Curve-fitting
sa = rad2deg(sa);
rbx1 = 1.9973;
rbx2 = -70.8271;
rcx1 = 0.8290;
rex1 = 0.7593;
rex2 = 0.2777;

%Uncomment to consider shift
rhx1 = 0.002185963;

%Uncomment to not consider shift
% rhx1 = 0;

%Scaling factor
lambda_xsa = 1;

%Reference normal load for non-dimensionalization
% Fz0 = 700;         %For OptimumT
Fz0 = 684;          %For curve-fitting

%Dimensionless tire load
dfz = (Fz-Fz0)/Fz0;

%Shape factor
Cxsa = rcx1;

%Stiffness factor
Bxsa = rbx1*cos(atan(rbx2*sr))*lambda_xsa;

%Curvature factor
Exsa = rex1 + rex2*dfz;

%Horizontal shift
shxsa = rhx1;

%Adjusted slip angle
sa_s = sa+shxsa;

Gxsa = (cos(Cxsa*atan(Bxsa.*sa_s-Exsa.*(Bxsa.*sa_s-atan(Bxsa.*sa_s)))))./...
    (cos(Cxsa*atan(Bxsa.*shxsa-Exsa.*(Bxsa.*shxsa-atan(Bxsa.*shxsa)))));

Fx_comb = Fx0.*Gxsa;




end

