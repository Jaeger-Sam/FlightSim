% coef_body_to_stab.fcn converts stability body fixed coefficients (C_X,C_Y
% ,C_Z) coefficients (C_D,C_Y_W,C_L) to using alpha and beta. See 
% Equations 2.3-3a in Stevens and Lewis Flight Simulation and Control.
% Equation 3.35 in Morelli and Klein.
%
% C_s = coef_body_to_stab(C_b,alpha,beta)
%
% INPUTS:
%   C_b: vector of body fixed coefficients [C_X  C_Y  C_Z]^T
%   alpha: angle of attack (rad)
%   beta: angle of sideslip (rad)
%
% OUTPUTS:
%   C_s: vector of stability coefficients [C_D  C_Y_W  C_L]^T
%
% Sam Jaeger
% jaege246@umn.edu
% 12/22/2025

function C_s = coef_body_to_stab(C_b,alpha,beta)
    D =size(C_b);
    if D(1)==1
        C_b = C_b';
    end

    C_s = [-cos(alpha)*cos(beta), -cos(alpha)*sin(beta), sin(alpha);
        -sin(beta), cos(beta), 0;
        -sin(alpha).*cos(beta), -sin(alpha)*sin(beta), -cos(alpha)]'*C_b;
end