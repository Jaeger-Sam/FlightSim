% prop_eq.fcn computes the equilibrium value of a fixed pitch propeller 
% angular velocity in rev / s.
%
% n = prop_eq(V,rho,delta_T,x,aircraft)
% 
% INPUTS:
%   V: freestream air velocity
%   rho: freesteam air density
%   delta_T: throttle command
%   x: state vector
%   aircraft: data structure with aircraft properties
%
% OUTPUTS:
%   n: propeller angular velocity in rev/s
%
% Sam Jaeger
% jaege246@umn.edu
% 12/31/2025
%   Revised 11/17/2026: added functionality for full rpm control

function n = prop_eq(V,rho,delta_T,x,aircraft)
    if aircraft.propulsion.prop_dynamics == true
        n=x(14);
    elseif aircraft.propulsion.rpm_control == true
        n = delta_T*aircraft.propulsion.max_rps;
    else
        n_roots = roots([aircraft.propulsion.p_CP(3)*(aircraft.propulsion.d^5),...
            aircraft.propulsion.p_CP(2)*(aircraft.propulsion.d^4)*V,...
            (V^2)*(aircraft.propulsion.d^3)*aircraft.propulsion.p_CP(1), ...
            - aircraft.propulsion.P_max/rho*delta_T]);
        i_n = n_roots > 0;
        if sum(i_n) > 1
            warning('multiple prop ang. vel. roots!')
            n = max(n_roots);
        else
            n = n_roots(i_n);
        end
        
    end
    if any([n <= 1, delta_T <= aircraft.propulsion.min_throttle_input]) % rpm limits
        n = 1;
    elseif n >= aircraft.propulsion.max_rps
        n = aircraft.propulsion.max_rps;
        warning('Propeller overspeed!')
    end
end