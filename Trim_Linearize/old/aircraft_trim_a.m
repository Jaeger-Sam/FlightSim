% aircraft_trim_a.fcn computes the analytical trim state of an aircraft object.
%
% INPUTS:
%   trim_opt: data structure trim options
%   aircraft: data structure of aircraft properties
%   sim_options: simulation options data structure
%
% OUTPUTS:
%   x_t: state vector of trim solution
%   u_t: input vector of trim solution
%
% Sam Jaeger
% jaege246@umn.edu
% 12/20/2025

function [x_t,u_t] = aircraft_trim_a(trim_opt,aircraft,sim_options)
    if trim_opt.zero_sideslip == true
        control_vec = [delta_T,;delta_e; delta_a; delta_r; delta_f];
        xaero = [alpha;beta;control_vec(2:end)]; % steady dependence
        C_lin = aero.S*xaero;
    
       
        if aircraft.aero.nonlin == true % nonlinear dependence
            xaeron = [alpha*beta; (alpha^2)*beta]; 
            C_nonlin =  aero.Sn*xaeron;
            C_steady = C_lin + C_nonlin;
        else
            C_steady = C_lin ;
        end
    
        % steady force coefficients
        C_Ls = C_steady(1) + aero.C_L_0;
        %C_Ys = C_steady(2);
        C_D = xaero'*aero.CD_mat*xaero + aero.C_D_0;
    
        % calulate moments at CG
        %C_ls = C_steady(3) + (aircraft.mass.zcg/aircraft.geom.b_w)*C_Ys;
        C_ms = (C_steady(4) + aero.C_m_0) + ...
            (aircraft.mass.xcg/aircraft.geom.c_b_w)*(-C_Ls*cos(alpha) - C_D*sin(alpha)*cos(beta)) ...
            - (aircraft.mass.zcg/aircraft.geom.c_b_w)*(C_Ls*sin(alpha) - C_D*cos(alpha)*cos(beta));
        %C_ns = C_steady(5) - (aircraft.mass.xcg/aircraft.geom.b_w)*C_Ys;



    else
        error('Trim must be one of the following: zero_sideslip, heading, pullup, roll')
    end
end