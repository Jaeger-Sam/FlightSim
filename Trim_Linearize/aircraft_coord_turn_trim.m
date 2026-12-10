% aircraft_coord_turn_trim. fcn computes the coordinated turning trim state
% of an aircraft based on a specified turn rate, velocity, flight path 
% angle, and altitude for the nonlinear dynamics. 
%
% [x_trim, u_trim, x_nonlin_t, x_trim_Euler, varargout] = aircraft_coord_turn_trim(x_guess,V_t,psi_dot_t,gamma_t,alt_t,beta_t,delta_f,aircraft,sim_options,options,disp_trim_sol)
%
% INPUTS:
%   x_guess: 3x1 vector of [alpha_guess; delta_T_guess; delta_e_guess] in
%       rad
%   V_t: desired trim velocity (ft/s)
%   psi_dot_t: trim turn rate (rad/s)
%   gamma_t: desired trim flight path angle (rad)
%   alt_t: trim altitude (ft)
%   delta_f: flap setting (rad)
%   aircraft: data structure with aircraft properties
%   sim_options: data structure with sim properties
%   options: optimset for fminsearch
%
% OPTIONAL INPUTS:
%   disp_trim_sol: true/false to print out trim solution 
%
% OUTPUTS
%   x_trim: 15x1 state vector of aircraft trim state using quaternions
%       x = [u v w p q r xdot ydot zdot e0 ex ey ez PHI PSI]^T
%   u_trim: 5x1 control vector of aircraft trim state
%       u = [delta_T delta_e delta_a delta_r delta_f]^T
%   x_nonlin_t: 3x1 vector of trim solution -> [alpha,delta_T,delta_e]
%   x_trim_Euler: 14x1 state vector of aircraft trim state using Euler ang.
%           heading (psi) will be returned as zero as default
%       x = [u v w p q r xdot ydot zdot phi theta psi PHI PSI]^T
%
% OPTIONAL OUTPUTS:
%   x_t_dot: quaternion state vector derivative associated with trim.
%
% Sam Jaeger
% jaege246@umn.edu
% 11/24/2026

function [x_trim, u_trim, x_nonlin_t, x_trim_Euler, varargout] = aircraft_coord_turn_trim(x_guess,V_t,psi_dot_t,gamma_t,alt_t,delta_f,aircraft,sim_options,options,varargin)
    alpha_t = x_guess(1);
    delta_T_t = x_guess(2);
    delta_e_t = x_guess(3);
    delta_a_t = 0;
    delta_r_t = 0;

    aircraft.control.feedback.int_control = false;
    sim_options.disturb.gusts = false;

    if nargin == 9
        disp_trim_sol = true;
    elseif nargin == 10
        disp_trim_sol = varargin{1};
    end


    phi_t_guess = atan(psi_dot_t*V_t/32.174); % roll angle guess
    beta_t_guess = 0;
    x_guess = [alpha_t; beta_t_guess; delta_T_t; delta_e_t; delta_a_t; delta_r_t; gamma_t+alpha_t; phi_t_guess];
    x_nonlin_t = fminsearch(@(x)EOM_coord_turn_trim_norm(x,V_t,psi_dot_t,gamma_t,alt_t,delta_f,aircraft,sim_options),x_guess,options);
    alpha_t_nonlin = x_nonlin_t(1);
    beta_t_nonlin = x_nonlin_t(2);
    delta_T_t_nonlin = x_nonlin_t(3);
    delta_e_t_nonlin = x_nonlin_t(4);
    delta_a_t_nonlin = x_nonlin_t(5);
    delta_r_t_nonlin = x_nonlin_t(6);
    theta_t = x_nonlin_t(7);
    phi_t = x_nonlin_t(8);
    gam_conv = asin(- sin(beta_t_nonlin)*cos(theta_t)*sin(phi_t) + cos(beta_t_nonlin)*(cos(alpha_t_nonlin)*sin(theta_t) - sin(alpha_t_nonlin)*cos(theta_t)*cos(phi_t)));

    % check full EOMs
    uvw = stab_to_body(alpha_t_nonlin*180/pi,beta_t_nonlin*180/pi,V_t);
    pqr = [-psi_dot_t*sin(theta_t); psi_dot_t*sin(phi_t)*cos(theta_t); psi_dot_t*cos(phi_t)*cos(theta_t)];
    xyz = [0;0;-alt_t];
    es = quats_from_attitude([phi_t,theta_t,0]);
    
    x_trim = [uvw;pqr;xyz;es';0;0];
    x_trim_Euler = [uvw;pqr;xyz;[phi_t;theta_t;0];0;0];
    u_trim = [delta_T_t_nonlin; delta_e_t_nonlin; delta_a_t_nonlin; delta_r_t_nonlin; delta_f];

    x_t_dot_f = FLIGHT_SIM_EOM(0,x_trim,u_trim,[0;0;0;0],[0;0],aircraft,sim_options);

    if disp_trim_sol == true
    g_turn = psi_dot_t*V_t/32.174;
    disp('---------------------------------------------')
    disp(append('Trim at: V = ',num2str(V_t),' ft/s, gamma = ',num2str(gamma_t*180/pi),' (deg) , g_turn = ',num2str(abs(g_turn))))
    disp('Optimized Nonlinear trim solution computed: ')
    disp(append('J_c = ',num2str(norm(x_t_dot_f(1:6))^2 )))
    disp(append('alpha_trim (deg) = ',num2str(alpha_t_nonlin*180/pi)))
    disp(append('beta_trim (deg) = ',num2str(beta_t_nonlin*180/pi)))
    disp(append('delta_T_trim = ',num2str(delta_T_t_nonlin)))
    disp(append('delta_e_trim (deg) = ',num2str(delta_e_t_nonlin*180/pi)))
    disp(append('delta_a_trim (deg) = ',num2str(delta_a_t_nonlin*180/pi)))
    disp(append('delta_r_trim (deg) = ',num2str(delta_r_t_nonlin*180/pi)))
    disp(append('phi_trim (deg) = ',num2str(phi_t*180/pi)))
    disp(append('theta_trim (deg) = ',num2str(theta_t*180/pi)))
    disp(append('gamma_trim (deg) = ',num2str(gam_conv*180/pi)))
    disp('---------------------------------------------')
    end

    varargout{1} = x_t_dot_f;

    % supporting functions.................................................
    function J_c = EOM_coord_turn_trim_norm(x,V,psi_dot,gamma,alt,delta_f,aircraft,sim_options)
        alpha = x(1);
        beta = x(2);

        for jj=3:length(x(3:6)) % max deflection limits
            if x(jj) > aircraft.control.max_deflect(jj-2,1)
                x(jj) = aircraft.control.max_deflect(jj-2,1);
            elseif x(jj) < aircraft.control.max_deflect(jj-2,2)
                x(jj) = aircraft.control.max_deflect(jj-2,2);
            end
        end
        delta_T = x(3);
        delta_e = x(4);
        delta_a = x(5);
        delta_r = x(6);

        theta = x(7);
        phi = x(8);

        % roll, pitch, yaw rates constraints
        p = -psi_dot*sin(theta);
        q = psi_dot*sin(phi)*cos(theta);
        r = psi_dot*cos(phi)*cos(theta);
        
        % flight path angle constraint
        Gam_const = - sin(gamma) - sin(beta)*cos(theta)*sin(phi) + cos(beta)*(cos(alpha)*sin(theta) - sin(alpha)*cos(theta)*cos(phi));
        
        % coordinated turn constraint
        phi_const = -sin(phi) + (psi_dot*V/32.174)*cos(beta)*(tan(theta)*sin(alpha) + cos(phi)*cos(alpha));

        % formulate state vector for equations of motion
        uvw1 = stab_to_body(alpha*180/pi,beta*180/pi,V);
        pqr1 = [p;q;r];
        xyz1 = [0;0;-alt];
        
        % input vector
        u_t = [delta_T; delta_e; delta_a; delta_r; delta_f];
    
        % call equations of motion
        x_t_dot = FLIGHT_SIM_EOM_Euler(0,[uvw1;pqr1;xyz1;phi;theta;0;0;0],u_t,[0;0;0;0],[0;0],aircraft,sim_options);

        J_c = norm(x_t_dot(1:6))^2 + 100*Gam_const^2 + 100*phi_const^2;
    end
end