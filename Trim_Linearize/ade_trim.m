% ade_trim computes the required trim angle of attack and elevator deflection
% for a given doynamic pressure, weight.
%
% [alpha_trim,delta_e_trim] = ade_trim(W,qbar,Sw,CL0,Cm0,CLde,CLa,Cmde,Cma)
%
% INPUTS:
%   W: weight (lb)
%   qbar: dynamic pressure (lb/ft^2)
%   Sw: wing area (ft^2)
%   CL0: lift at zero aoa
%   Cm0: pitching moment at zero aoa
%   CLde: derivative of lift coef wrt elevator (1/rad)
%   CLa: derivative of lift coef wrt AoA (1/rad)
%   Cmde: derivative of pitching moment coef wrt elevator (1/rad)
%   Cma: derivative of pitching moment coef wrt AoA (1/rad)
%
% OUTPUTS:
%   alpha_trim: angle of attack at trim (rad)
%   delta_e_trim: elevator deflection at trim (rad)
%
% Sam Jaeger
% 9/22/2025
%   Revised: 11/3/2026

function [alpha_trim,delta_e_trim] = ade_trim(W,qbar,Sw,CL0,Cm0,CLde,CLa,Cmde,Cma)
    A = [CLde,CLa;Cmde,Cma];
    b = [W/qbar/Sw - CL0; -Cm0];
    x = A\b;
    alpha_trim = x(2);
    delta_e_trim = x(1);
end