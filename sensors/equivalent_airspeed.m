% equivalent_airspeed computes equivalent airspeed in US units
% given a differential and ambient pressure for subsonic conditions. 
% Equivalent airspeed is the airspeed based or differential pressure 
% measurements with respect to density sea level conditions. 
% See Eqn C49 in "Pitot-Statics and the Standard Atmosphere" by Erb.
%
% INPUTS:
%   Dp: Difference between total and ambient pressure in lb/ft^2
%       Dp=(p_T - p_a)
%   p_a: ambient pressure in lb/ft^2
%   lam_Dp: pressure sensor scale factor error
%   b_Dp: pressure sensor bias error
%
% OUTPUTS:
%   V_e: equivalent airspeed in ft/s
%
% Sam Jaeger
% jaege246@umn.edu
% 12/11/2025
%   Revised: 4/8/2026

function V_e = equivalent_airspeed(Dp,p_a,lam_Dp,b_Dp)
    % Table 2.1 in Erb
    rho_SL = 0.00237688; % slugs / ft^3

    Dp_true = (Dp - b_Dp)./(1 + lam_Dp);
    V_e = sqrt((7*p_a./rho_SL).*( ((Dp_true./p_a)+1 ).^(2/7) - 1) );
end