% coef_stab_to_body.fcn converts stability coefficients (C_D,C_Y_W,C_L) to 
% body fixed coefficients (C_X,C_Y, C_Z) using alpha and beta. See 
% Equations 2.3-3a in Stevens and Lewis Flight Simulation and Control.
% Equation 3.35 in Morelli and Klein
%
% C_b = coef_stab_to_body(C_s,alpha,beta)
%
% INPUTS:
%   C_s: vector of stability coefficients [C_D  C_Y_W  C_L]^T
%   alpha: angle of attack (rad)
%   beta: angle of sideslip (rad)
%
% OUTPUTS:
%   C_b: vector of body fixed coefficients [C_X  C_Y  C_Z]^T
%
% Sam Jaeger
% jaege246@umn.edu
% 12/22/2025

function C_b = coef_stab_to_body(C_s,alpha,beta)
    D =size(C_s);
    if D(1)==1
        C_s = C_s';
    end

    C_b = [-cos(alpha).*cos(beta), -cos(alpha).*sin(beta), sin(alpha);
        -sin(beta), cos(beta), 0;
        -sin(alpha).*cos(beta), -sin(alpha).*sin(beta), -cos(alpha)]*C_s;
end