% true_airspeed computes true airspeed in US units
% given a differential ambient pressure and density for subsonic conditions 
% See Eqn C48 in "Pitot-Statics and the Standard Atmosphere" by Erb.
%
% V_T = true_airspeed(Dp,p_a,T_a,lam_Dp,b_Dp)
%
% INPUTS:
%   Dp: Difference between total and ambient pressure in lb/ft^2
%       Dp=(p_T - p_a)
%   p_a: ambient pressure in lb/ft^2
%   T_a: ambient temperature R
%   lam_Dp: pressure sensor scale factor error
%   b_Dp: pressure sensor bias error
%
% OUTPUTS:
%   V_T: true airspeed in ft/s
%
% Sam Jaeger
% jaege246@umn.edu
% 12/11/2025
%   Revised: 4/8/2026

function V_T = true_airspeed(Dp,p_a,T_a,lam_Dp,b_Dp)
    R = 1716.6; 
    rho_a = p_a./(R.*T_a);

    Dp_true = (Dp - b_Dp)./(1 + lam_Dp);
    V_T = sqrt((7*p_a./rho_a).*( ((Dp_true./p_a)+1 ).^(2/7) - 1) );
end