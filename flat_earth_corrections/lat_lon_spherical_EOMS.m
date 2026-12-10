% lat_lon_spherical_EOMS.fcn compute the time derivative of latitude and
% longitude for a spherical mean sea level Earth model. See 11.12.22 in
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

function PHI_PSI_dot = lat_lon_spherical_EOMS(PHI_PSI,x_f_dot,H)
    PHI = PHI_PSI(1);

    R_e = 6366.707*3280.84; % Equitorial radius of earth (km to ft)

    PHI_PSI_dot(1) = x_f_dot(1)./(R_e + H);
    PHI_PSI_dot(2) = x_f_dot(2)./((R_e + H)*cos(PHI));

    PHI_PSI_dot = PHI_PSI_dot'; % Return column vector
end