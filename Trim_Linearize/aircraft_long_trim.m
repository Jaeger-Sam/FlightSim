% aircraft_long_trim. fcn computes the longitudinal trim state of an
% aircraft based on a specified velocity, flight path angle, and altitude.
%
% [alpha_t,delta_T_t,delta_e_t]=aircraft_long_trim(V_t,gamma_t,alt_t,delta_f,p_alpha_de,aircraft,optim_trim,options,disp_trim_sol)
%
% INPUTS:
%   V_t: desired trim velocity
%   gamma_t: desired trim flight path angle
%   alt_t: trim altitude
%   delta_f: flap setting (rad)
%   p_alpha_de: polynomial of alpha-delta_e curve corresponding to Cm = 0
%   aircraft: data structure with aircraft properties
%   optim_trim: true / false to futher optimize trim solution
%   options: optimset for fminsearch
%
% OPTIONAL INPUTS:
%   disp_trim_sol: true/false to print out trim solution
% 
% OUTPUTS
%   alpha_t: trim angle of attack
%   delta_T_t: trim trottle
%   delta_e_t: trim elevator position
%
% Sam Jaeger
% jaege246@umn.edu
% 12/31/2025
%   Revised 11/18/2026: Updated to match new aerodynamic coef matrix def.
%                       Added variable inputs

function [alpha_t,delta_T_t,delta_e_t]=aircraft_long_trim(V_t,gamma_t,alt_t,delta_f,p_alpha_de,aircraft,optim_trim,options,varargin)
    if nargin == 9
        disp_trim_sol = varargin{1};
    else
        disp_trim_sol = true;
    end
    rho_t = ATMOS_1976(alt_t,'US');
    qbar_t = 0.5*rho_t*V_t^2;

    % guess alpha
    %alpha_guess = (aircraft.mass.W*cos(gamma_t)/qbar_t/aircraft.geom.S_w - aircraft.aero.C_L_0 - aircraft.aero.S(1,6)*delta_f)/aircraft.aero.S(1,1);
    alpha_guess = (aircraft.mass.W*cos(gamma_t)/qbar_t/aircraft.geom.S_w - aircraft.aero.C_L_0 - aircraft.aero.S(3,6)*delta_f)/aircraft.aero.S(3,1);

    % solve for alpha
    alpha_t = fzero(@(alpha)CL_trim(alpha,qbar_t,gamma_t,delta_f,p_alpha_de,aircraft),alpha_guess);
    if alpha_t >= aircraft.aero.alpha_stall
        error('Aircraft stalling, cannot trim at this flight condition!')
    end
    delta_e_t = polyval(p_alpha_de,alpha_t);
    if delta_e_t >= aircraft.control.max_deflect(2,1) || delta_e_t <= aircraft.control.max_deflect(2,2)
        error('Elevator out of pitch authority, cannot trim at this flight condition!')
    end

    % guess n
    n_max = prop_eq(V_t,rho_t,1,[],aircraft) ;
    n_guess = n_max*.75;

    % solve for n
    n_t = fzero(@(n)CD_trim(n,alpha_t,gamma_t,delta_e_t,delta_f,V_t,rho_t,aircraft),n_guess);
    if n_t > n_max
        error('Trottle required exceeds 1, cannot trim at this flight condition!')
    end

    % solve for delta_T
    if aircraft.propulsion.rpm_control == true
    delta_T_t = n_t/n_max;
    else
    J_t = V_t/n_t/aircraft.propulsion.d;
    C_P = polyval(aircraft.propulsion.p_CP,J_t);
    delta_T_t = rho_t*(n_t^3)*(aircraft.propulsion.d^5)*C_P/aircraft.propulsion.P_max;
    end

    if disp_trim_sol == true
    disp('---------------------------------------------')
    disp('Inital trim solution computed: ')
    disp(append('alpha_trim (deg) = ',num2str(alpha_t*180/pi),', delta_e_trim (deg) = ',num2str(delta_e_t*180/pi),', delta_T_trim = ',num2str(delta_T_t)))
    end

    if optim_trim == true % now optimize further to get alpha, delta_T
    
    alpha_trim_guess = alpha_t;
    delta_T_trim_guess = delta_T_t;

    x_trim = fminsearch(@(x)trim_obj(x,V_t,gamma_t,rho_t,delta_f,p_alpha_de,aircraft),[alpha_trim_guess; delta_T_trim_guess],options);

    alpha_t = x_trim(1);
    delta_T_t = x_trim(2);
    delta_e_t = polyval(p_alpha_de,alpha_t);
    if disp_trim_sol == true
    disp('Optimized trim solution computed: ')
    disp(append('alpha_trim (deg) = ',num2str(alpha_t*180/pi),', delta_e_trim (deg) = ',num2str(delta_e_t*180/pi),', delta_T_trim = ',num2str(delta_T_t)))
    end

    end
    if disp_trim_sol == true
    disp('---------------------------------------------')
    end

    function f = CL_trim(alpha,qbar,gamma,delta_f,p_alpha_de,aircraft)
        delta_e = polyval(p_alpha_de,alpha);
        C_L = AeroCoefs(alpha,0,0,0,0,0,0,[0;delta_e;0;0;delta_f],aircraft);
    
        f = C_L - aircraft.mass.W*cos(gamma)/qbar/aircraft.geom.S_w;
    end
    
    function f = CD_trim(n,alpha,gamma,delta_e,delta_f,V,rho,aircraft)
        qbar = 0.5*rho*V^2;
        [~, C_D, ~, ~, ~, ~] = AeroCoefs(alpha, 0, 0, 0, 0, 0, 0, [0;delta_e;0;0;delta_f], aircraft);
    
        J = V/n/aircraft.propulsion.d;
        C_T = polyval(aircraft.propulsion.p_CT,J);
        T = rho*(n^2)*(aircraft.propulsion.d^4)*C_T;
    
        f = -T + qbar*aircraft.geom.S_w*C_D + aircraft.mass.W*sin(gamma);
        
    end

    function f = trim_obj(x,V,gamma,rho,delta_f,p_alpha_de,aircraft)
        alpha = x(1);
        delta_T = x(2);
        
        n = prop_eq(V,rho,delta_T,[],aircraft);
        J = V/n/aircraft.propulsion.d;
        C_T = polyval(aircraft.propulsion.p_CT,J);
        %T = C_T*(n^2)*(aircraft.propulsion.d^4);

        delta_e = polyval(p_alpha_de,alpha);

        [C_L, C_D, ~, ~, ~, ~] = AeroCoefs(alpha, 0, 0, 0, 0, 0, 0, [delta_T;delta_e;0;0;delta_f], aircraft);

        % formulation 1
        f = -(n^2)*(aircraft.propulsion.d^4)*C_T + 0.5*(V^2)*aircraft.geom.S_w*(C_D + C_L*tan(gamma))/(cos(alpha) - sin(alpha)*tan(gamma));
        %f = -(n^2)*(aircraft.propulsion.d^4)*C_T + 0.5*(V^2)*aircraft.geom.S_w*(C_D + C_L*tan(gamma));

        %  formulation 2
        % T = C_T*(n^2)*(aircraft.propulsion.d^4);
        % f = C_L/C_D/(aircraft.mass.W*cos(gamma)) - 1/(T - aircraft.mass.W*sin(gamma));

        f = f^2;

        % formulation 3
%          D = (0.5*rho*V^2)*aircraft.geom.S_w*C_D;
%          L = (0.5*rho*V^2)*aircraft.geom.S_w*C_L;
%          Vdot = T*cos(alpha) - D - aircraft.mass.W*sin(gamma);
%          gdot = T*sin(alpha) + L - aircraft.mass.W*cos(gamma);
%  
%          f = Vdot^2 + gdot^2;
    end
end