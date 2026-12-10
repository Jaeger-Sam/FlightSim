% lat_lon_ellipsoidal_EOMS.fcn compute the time derivative of latitude and
% longitude for a ellipsoidal mean sea level Earth model. See 11.12.20 in
% Phillips, Mechanics of Flight.
%
% INPUTS:
%   PHI_PSI: vector of latitude and longitude in rad
%   x_f_dot: time derative of flat Earth position (ft/s)
%   H: altitude MSL (ft)
%   
% OUTPUTS:
%   PHI_PSI_dot: time derivative of latitude and longitude
%
% Sam Jaeger
% jaege246@umn.edu
% 1/16/2026

function PHI_PSI_dot = lat_lon_ellipsoidal_EOMS(PHI_PSI,x_f_dot,H)
    PHI = PHI_PSI(1);
    
    R_e = 6378.1363*3280.84; % Equitorial radius of earth (km to ft)
    eps2 = 0.006694385; % eccentricity of earth

    R_x = R_e*(1-eps2)./(1 - (eps2*(sin(PHI).^2))).^(3/2);
    R_y = R_e./(1 - (eps2*(sin(PHI).^2))).^(1/2);

    PHI_PSI_dot(1) = x_f_dot(1)./(R_x + H);
    PHI_PSI_dot(2) = x_f_dot(2)./((R_y + H)*cos(PHI));

    PHI_PSI_dot = PHI_PSI_dot'; % Return column vector
end