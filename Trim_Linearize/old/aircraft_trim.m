% aircraft_trim.fcn computes the trim state of an aircraft object.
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

function [x_t,u_t,J_xdot] = aircraft_trim(trim_opt,aircraft,sim_options)
    if trim_opt.zero_sideslip == true
        % specify trim velocity, altitude, and flight path angle (h_dot)
        % lateral states and rotation rates should all be zero. 
        % solve for alpha, delta_T, delta_e by minimizing cost function

        gamma_t = trim_opt.gamma_t; % trim flight path angle
        V_t = trim_opt.V_t; % trim flight velocity
        h_t = trim_opt.h_t; % trim altitude 
        rho = ATMOS_1976(h_t,'US');

        u_trim = [trim_opt.alpha_guess; trim_opt.delta_T_guess; trim_opt.delta_e_guess];
        
        % fmincon
        options = optimset('MaxFunEvals',1e6,'MaxIter',1e5,'TolX',1e-6,'Display','iter');
        u_trim = fmincon(@(u_t)long_dyn_trim(u_t,gamma_t,V_t,rho,aircraft),u_trim,[],[],[],[],[-0*pi/180; 0; -30*pi*180],[10*pi/180;1;30*pi/180],[],options)
        
        %fminsearch
        %options = optimset('MaxFunEvals',1e6,'MaxIter',1e5,'TolX',1e-6,'Display','iter');
        %u_trim = fminsearch(@(u_t)long_dyn_trim(u_t,gamma_t,V_t,rho,aircraft),u_trim,options);

        % Newton-Raphson
         J_xdot = NaN(trim_opt.iter_max,1);
%         for kk=1:trim_opt.iter_max
%             
%             xdot = long_dyn_trim(u_trim,gamma_t,V_t,rho,aircraft);
%             A = linearize_dyn(@(u_t)long_dyn_trim(u_t,gamma_t,V_t,rho,aircraft),u_trim,trim_opt.liearize_tol,[0.001;0.00001;0.001],100);
%             
%             % Newton Raphson
%             Delta_u = A\xdot;
%             u_trim = u_trim - Delta_u
% 
%             % Save J_xdot
%             J_xdot(kk) = norm(xdot);
% 
%             % check if converged
%             if norm(J_xdot(kk)) <= trim_opt.iter_tol
%                 disp(append('Converged'))
%                 break
%             end
%         end
         J_xdot = rmmissing(J_xdot); % remove NaN values


        alpha_t = u_trim(1); % trim AoA
        theta_t = gamma_t + alpha_t; % trim pitch
        es = quats_from_attitude([0,theta_t,0]); % trim quaterion
   
        x_t = [V_t*cos(alpha_t);0;V_t*sin(alpha_t);0;0;0;0;0;-h_t;es']; % trim state vector
        u_t = [u_trim(2); u_trim(3); 0;0;0]; % trim input

        sim_options.disturb.gusts = false;
        alphabeta_dot = [0;0]; % unsteady effects set to zero
        disturb_vec = []; % no disturbance
        t = 0; % fixed time
        x_dot = FLIGHT_SIM_EOM(t, x_t, u_t, disturb_vec, alphabeta_dot, aircraft, sim_options);
        J_trim = norm(x_dot(1:6));
        disp(append('Trim norm of dynamics = ',num2str(J_trim)))

    elseif trim_opt.heading == true
    elseif trim_opt.turn == true
    elseif trim_opt.pullup == true
    elseif trim_opt.roll == true
    else
        error('Trim must be one of the following: zero_sideslip, heading, pullup, roll')
    end
end