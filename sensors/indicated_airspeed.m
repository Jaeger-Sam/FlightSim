% indicated_airspeed computes indicated airspeed in US units
% given a differential pressure for subsonic conditions. Indicated airspeed
% is the airspeed based or differential pressure measurements that include
% sensor errors with respect to sea level conditions. See Eqn C65 in 
% "Pitot-Statics and the Standard Atmosphere" by Erb.
%
% INPUTS:
%   Dp: Difference between total and ambient pressure in lb/ft^2
%       Dp=(p_T - p_a)
%
% OUTPUTS:
%   V_i: indicated airspeed in ft/s
%
% Sam Jaeger
% jaege246@umn.edu
% 12/11/2025
%   Revised 4/8/2026

function V_i = indicated_airspeed(Dp)
    % Table 2.1 in Erb
    rho_SL = 0.00237688; % slugs / ft^3
    p_SL = 2116.22; % lb/ft^2

    V_i = sqrt((7*p_SL/rho_SL).*( ((Dp/p_SL)+1 ).^(2/7) - 1) );
end