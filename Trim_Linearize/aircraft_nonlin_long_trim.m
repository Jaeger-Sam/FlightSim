% aircraft_nonlin_long_trim. fcn computes the longitidnal trim state of an
% aircraft based on a specified velocity, flight path angle, and altitude 
% for the nonlinear dynamics. Has the functionality to either specify a
% specific sideslip or will solve for the trim sideslip angle.
%
% [x_trim, u_trim, x_nonlin_t, x_trim_Euler, x_t_dot] = aircraft_nonlin_long_trim(x_guess,V_t,gamma_t,alt_t,beta_t,delta_f,aircraft,sim_options,options)
%
% INPUTS:
%   x_guess: 3x1 vector of [alpha_guess; delta_T_guess; delta_e_guess] in
%       rad
%   V_t: desired trim velocity (ft/s)
%   gamma_t: desired trim flight path angle (rad)
%   alt_t: trim altitude (ft)
%   beta_t: trim sideslip (rad), 
%       if is empty then beta will be solved for with phi = 0. Else beta
%       will be treated as a constraint along with gamma and phi will be
%       varied.
%   delta_f: flap setting (rad)
%   aircraft: data structure with aircraft properties
%   sim_options: data structure with sim properties
%   options: optimset for fminsearch
%
% OPTIONAL INPUTS:
%   grad_opt_func: true/false to use gradient based optimization rather
%       than fmincon (Nelder-Mead Simplex Method).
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
% 1/1/2026
%   Revised 11/18/2026: Added variable outputs & inputs, solved for beta w/ 
%                       phi=0.

function [x_trim, u_trim, x_nonlin_t, x_trim_Euler, varargout] = aircraft_nonlin_long_trim(x_guess,V_t,gamma_t,alt_t,beta_t,delta_f,aircraft,sim_options,options,varargin)
    alpha_t = x_guess(1);
    delta_T_t = x_guess(2);
    delta_e_t = x_guess(3);
    delta_a_t = 0;
    delta_r_t = 0;

    aircraft.control.feedback.int_control = false;
    sim_options.disturb.gusts = false;

    if nargin == 9
        grad_opt_func = false;
        disp_trim_sol = true;
    elseif nargin == 10
        grad_opt_func = varargin{1};
        disp_trim_sol = true;
    elseif nargin == 11
        grad_opt_func = varargin{1};
        disp_trim_sol = varargin{2};
    end

    if grad_opt_func == true && isempty(beta_t) == true
        max_iter = 5;
        tol = 1e-6;
        x = [alpha_t; 0; delta_T_t; delta_e_t; delta_a_t; delta_r_t];
        dx = 0.001;
        for kk=1:max_iter
            func_han = @(x)EOM_trim_norm(x,V_t,gamma_t,alt_t,delta_f,aircraft,sim_options);
            H = num_hessian(func_han,x,tol); % compute hessian
            %GJc = linearize_cnt_dyn(func_han,x,1,tol);% gradient
            GJc = zeros(length(x),1);
            for ii=1:length(x)
                dx1 = x;
                dx2 = x;
                dx1(ii) = x(ii) + dx;
                dx2(ii) = x(ii) - dx;
                GJc(ii) = (func_han(dx1) - func_han(dx2))./(2*dx);
            end
            x = x - inv(H)*GJc;
            disp(append('Gradient Iter kk = ',num2str(kk),', Jc = ',num2str(func_han(x)),', Grad Jc = ',num2str(norm(GJc))) )    
            if norm(GJc) < tol && func_han(x) < tol
                disp('Tolerance met. Exiting gradient optimization.')
                break
            end
        end
        alpha_t_nonlin = x(1);
        beta_t_nonlin = x(2);
        delta_T_t_nonlin = x(3);
        delta_e_t_nonlin = x(4);
        delta_a_t_nonlin = x(5);
        delta_r_t_nonlin = x(6);
        theta_t = gamma_t + alpha_t_nonlin;
        phi_t = 0;
        gam_conv = gamma_t;
    end

    if isempty(beta_t) && grad_opt_func == false
        beta_t = 0;
        x_nonlin_t = fminsearch(@(x)EOM_trim_norm(x,V_t,gamma_t,alt_t,delta_f,aircraft,sim_options),[alpha_t; beta_t; delta_T_t; delta_e_t; delta_a_t; delta_r_t],options);
        alpha_t_nonlin = x_nonlin_t(1);
        beta_t_nonlin = x_nonlin_t(2);
        delta_T_t_nonlin = x_nonlin_t(3);
        delta_e_t_nonlin = x_nonlin_t(4);
        delta_a_t_nonlin = x_nonlin_t(5);
        delta_r_t_nonlin = x_nonlin_t(6);
        theta_t = gamma_t + alpha_t_nonlin;
        phi_t = 0;
        gam_conv = gamma_t;
    elseif grad_opt_func == false
        x_nonlin_t = fminsearch(@(x)EOM_lat_trim_norm(x,V_t,gamma_t,alt_t,beta_t,delta_f,aircraft,sim_options),[alpha_t; delta_T_t; delta_e_t; delta_a_t; delta_r_t; gamma_t+alpha_t; 0],options);
        alpha_t_nonlin = x_nonlin_t(1);
        beta_t_nonlin = beta_t;
        delta_T_t_nonlin = x_nonlin_t(2);
        delta_e_t_nonlin = x_nonlin_t(3);
        delta_a_t_nonlin = x_nonlin_t(4);
        delta_r_t_nonlin = x_nonlin_t(5);
        theta_t = x_nonlin_t(6);
        phi_t = x_nonlin_t(7);
        gam_conv = asin(- sin(beta_t)*cos(theta_t)*sin(phi_t) + cos(beta_t)*(cos(alpha_t_nonlin)*sin(theta_t) - sin(alpha_t_nonlin)*cos(theta_t)*cos(phi_t)));
    end



    % fminbnb - single variable gradient descent
    %x_guess_bnb = [alpha_t; delta_T_t; delta_e_t; delta_a_t; delta_r_t];
    %x_bnb_bound = [1*pi/180; 0.05; 3*pi/180; 5*pi/180; 10*pi/180];
    %x_guess_bnb_UB= x_guess_bnb + x_bnb_bound;
    %x_guess_bnb_LB= x_guess_bnb - x_bnb_bound;
    %x_nonlin_t = fminbnd(@(x)EOM_trim_norm(x,V_t,gamma_t,alt_t,beta_t,delta_f,aircraft,sim_options),x_guess_bnb_LB,x_guess_bnb_UB,options);

%     alpha_t_nonlin = x_nonlin_t(1);
%     delta_T_t_nonlin = x_nonlin_t(2);
%     delta_e_t_nonlin = x_nonlin_t(3);
%     delta_a_t_nonlin = x_nonlin_t(4);
%     delta_r_t_nonlin = x_nonlin_t(5);
    
    
    % check full EOMs
    %theta_t = gamma_t + alpha_t_nonlin;
    uvw = stab_to_body(alpha_t_nonlin*180/pi,beta_t_nonlin*180/pi,V_t);
    pqr = [0;0;0];
    xyz = [0;0;-alt_t];
    es = quats_from_attitude([phi_t,theta_t,0]);
    
    x_trim = [uvw;pqr;xyz;es';0;0];
    x_trim_Euler = [uvw;pqr;xyz;[phi_t;theta_t;0];0;0];
    u_trim = [delta_T_t_nonlin; delta_e_t_nonlin; delta_a_t_nonlin; delta_r_t_nonlin; delta_f];

    x_t_dot_f = FLIGHT_SIM_EOM(0,x_trim,u_trim,[0;0;0;0],[0;0],aircraft,sim_options);

    if disp_trim_sol == true
    disp('---------------------------------------------')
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
    function J_c = EOM_trim_norm(x,V,gamma,alt,delta_f,aircraft,sim_options)
        alpha = x(1);
        beta = x(2);

        for jj=3:length(x(3:end)) % max limits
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
        
        theta = gamma + alpha;
        uvw1 = stab_to_body(alpha*180/pi,beta*180/pi,V);
        pqr1 = [0;0;0];
        xyz1 = [0;0;-alt];
        
        u_t = [delta_T; delta_e; delta_a; delta_r; delta_f];

        %x_t_dot = FLIGHT_SIM_EOM(0,x_t,u_t,[0;0;0;0],[0;0],aircraft,sim_options);
        %es1 = quats_from_attitude([0,theta,0]);
        %x_t = [uvw1;pqr1;xyz1;es1';0;0];
    
        x_t_dot = FLIGHT_SIM_EOM_Euler(0,[uvw1;pqr1;xyz1;0;theta;0;0;0],u_t,[0;0;0;0],[0;0],aircraft,sim_options);
        if beta == 0
            J_c = norm(x_t_dot(1:6))^2;
        else
            J_c = x_t_dot(1:6)'*diag([1,1,1,1,1,1])*x_t_dot(1:6);
        end
    end

    function J_c = EOM_lat_trim_norm(x,V,gamma,alt,beta,delta_f,aircraft,sim_options)
        alpha = x(1);

        for jj=2:length(x(2:4)) % max deflection limits
            if x(jj) > aircraft.control.max_deflect(jj-1,1)
                x(jj) = aircraft.control.max_deflect(jj-1,1);
            elseif x(jj) < aircraft.control.max_deflect(jj-1,2)
                x(jj) = aircraft.control.max_deflect(jj-1,2);
            end
        end
        delta_T = x(2);
        delta_e = x(3);
        delta_a = x(4);
        delta_r = x(5);

        theta = x(6);
        phi = x(7);
        
        Gam_const = - sin(gamma) - sin(beta)*cos(theta)*sin(phi) + cos(beta)*(cos(alpha)*sin(theta) - sin(alpha)*cos(theta)*cos(phi));
        %theta = gamma + alpha;
        uvw1 = stab_to_body(alpha*180/pi,beta*180/pi,V);
        pqr1 = [0;0;0];
        xyz1 = [0;0;-alt];
        
        u_t = [delta_T; delta_e; delta_a; delta_r; delta_f];

        %x_t_dot = FLIGHT_SIM_EOM(0,x_t,u_t,[0;0;0;0],[0;0],aircraft,sim_options);
        %es1 = quats_from_attitude([0,theta,0]);
        %x_t = [uvw1;pqr1;xyz1;es1';0;0];
    
        x_t_dot = FLIGHT_SIM_EOM_Euler(0,[uvw1;pqr1;xyz1;phi;theta;0;0;0],u_t,[0;0;0;0],[0;0],aircraft,sim_options);

        J_c = norm(x_t_dot(1:6))^2 + 100*Gam_const^2;
    end

end