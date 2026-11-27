function [Fy_comb] = Fy_comb(Fz,sa,sr,ia)

Fz = max(0,Fz);

%Fy pure
Fy0 = Fy_pure(Fz,sa,ia);

%Coefficients
rby1 = 17.21854;
rby2 = -11.53856;
rby3 = -0.05075173;
rcy1 = 0.9701186;
rey1 = 0.5277383;
rey2 = -0.145144;
rhy1 = 0.002969604;
rhy2 = 0.009759407;
rvy1 = -8.329442;
rvy2 = 9.145456;
rvy3 = -112.1923;
rvy4 = 1633.711;
rvy5 = -28.71782;
rvy6 = 0.001024415;

pdy1 = 2.864842;
pdy2 = -0.2034588;
pdy3 = 16.34651;


%Scaling factor
lambda_ysr = 1;
lambda_iay = 1;
lambda_muy = 1;
lambda_vysr = 1;

%Reference normal load for non-dimensionalization
Fz0 = 700;

%Dimensionless tire load
dfz = (Fz-Fz0)/Fz0;

%Stiffness factor
Bysr = rby1*cos(atan(rby2*(sa-rby3)))*lambda_ysr;

%Shape factor
Cysr = rcy1;

%Curvature factor
Eysr = rey1+rey2*dfz;

%Horizontal shift
shysr = rhy1+rhy2*dfz;

%Adjusted slip ratio
srs = sr+shysr;

Gysr = (cos(Cysr*atan(Bysr.*srs-Eysr.*(Bysr.*srs-atan(Bysr.*srs)))))./...
    (cos(Cysr*atan(Bysr.*shysr-Eysr.*(Bysr.*shysr-atan(Bysr.*shysr)))));



%Scaled inclination angle
iay = ia.*lambda_iay;

%Peak factor (Fy pure)
muy = (pdy1+pdy2*dfz).*(1-pdy3*iay.*iay).*lambda_muy;

Dvysr = muy.*Fz.*(rvy1+rvy2*dfz+rvy3*ia).*cos(atan(rvy4*sa));
Svysr = Dvysr.*sin(rvy5*atan(rvy6*sr))*lambda_vysr;

Fy_comb = Svysr + Fy0.*Gysr;


end

