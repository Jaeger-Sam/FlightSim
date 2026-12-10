% long_dyn_trim.fcn computes Vdot, gammadot, and C_m for longitunal flight
%
% INPUTS:
%   u_t: [alpha; delta_T; delta_e]
%   gamma_t: trim flight path angle
%   V_t: trim velocity
%   rho: trim air density
%   aircraft: data structure of aircraft properties
%   
% OUTPUTS:
%   xdot: [Vdot; gammadot; C_m];
%
% Sam Jaeger
% jaege246@umn.edu
% 12/20/2025

function xdot = long_dyn_trim(u_t,gamma_t,V_t,rho,aircraft)
    alpha = u_t(1);
    delta_T = u_t(2);
    delta_e = u_t(3);
    
    % control limits
    if delta_T >=1
        delta_T = 1;
    elseif delta_T <= 0
        delta_T = 0;
    end

    if delta_e >= aircraft.control.max_deflect(2,1)
        delta_e = aircraft.control.max_deflect(2,1);
    elseif delta_e <= aircraft.control.max_deflect(2,2)
        delta_e = aircraft.control.max_deflect(2,2);
    end
    
    control_vec = [delta_T; delta_e; 0;0;0];

    % Propulsive Forces
    n = aircraft.propulsion.Kmotor*delta_T; % rev/s
    d = aircraft.propulsion.d; % diameter of propeller
    
    % thrust
    J = V_t/n/d;
    if isnan(J)
        J = 0;
    elseif n==0
        J=0;
    end
    CT = polyval(aircraft.propulsion.p_CT,J);
    if isnan(CT)
        CT=0;
    end
    J = V_t/n/aircraft.propulsion.d; 
    
    T = CT*rho*(n^2)*(d^4);
    
    % Aero Coefficients of Vehicle
    [C_L, C_D, ~, ~, C_m, ~]= AeroCoefs(alpha, 0, 0, 0, 0, 0, 0, control_vec, aircraft);
    %Delta_CL = change_lift(alpha,J,C_L,aircraft);
    %C_L = C_L + Delta_CL; % lift addition due propulsion effects
    
    % lift, drag
    qbar = 0.5*rho*V_t^2; % dynamic pressure
    L = C_L*qbar*aircraft.geom.S_w*V_t^2;
    D = C_D*qbar*aircraft.geom.S_w*V_t^2;
    
    % force dynamics
    Vdot = T*cos(alpha) - D - aircraft.mass.W*sin(gamma_t);
    gammadot = T*sin(alpha) + L - aircraft.mass.W*cos(gamma_t);
    
    % vector of dervatives (should be zero)
    xdot = [Vdot; gammadot; C_m];

    xdot = xdot'*diag([2,1,1e6])*xdot;
end