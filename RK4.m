% RK4 is a self written Runge-Kutta algorithm to integrate the equations of
% motion of FLIGHT_SIM_EOM.fcn. Described in Section 3.6 of Stengel Flight 
% Dynamics. See also Section 3.4 in Stevens and Lewis Flight Simulation and
% Control. 
%
% [sim_data_out] = RK4(aircraft,sim_options)
%
% =========================================================================
% =========================================================================
% INPUTS:
%   aircraft: data sturcture from INITALIZE_SIMULATION
%   sim_options: data structure from INITALIZE_SIMULATION
%
% =========================================================================
% OUTPUTS:
%   sim_data_out: data structure with the included variables
%           altitude: height CG is above ground (ft)
%           control_vec: Matrix of control deflections time history
%           Velocity: true airspeed (ft/s)
%           alpha: angle of attack (deg)
%           beta_f: flank angle (deg)
%           beta: side slip angle (deg)
%           alpha_dot: AoA rate (deg/s)
%           beta_f_dot: flank angle rate (deg/s)
%           beta_dot: AoS rate (deg/s)
%           t_out: vector of time (s)
%           X_out: matrix of integrated state variables
%           {u,v,w}: matrix of integrated air velocities (ft/s)
%           {p,q,r}: matrix of integrated angular velocities (deg/s)
%           {X,Y,Z}: matrix of integrated positions on earth (ft)
%           es_out: {e0,ex,ey,ez} quaternions
%           {phi,theta,psi}, matrix of Euler angles attitude (deg)
%           phi: bank angle (deg)
%           theta: pitch attitude (deg)
%           psi: heading (deg)
%           gamma: flight path angle (deg)
%           bank: bank angle (deg)
%           delta_T: Time history of thrust deflections [0,1]
%           delta_e: Time history of elevator deflections (rad)
%           delta_a: Time history of aileron deflections (rad)
%           delta_r: Time history of rudder deflections (rad)
%           delta_f: Time history of flap deflections (rad)
%           terminate: logical if simulation was ended prematurely
%           n: propeller rev/s
%           J: advance ratio
%           PHI_PSI_H: Latitude, longitude, altitude, for flight path
%               sim_options.earth.ellipsoidal_earth == true OR
%               sim_options.earth.spherical_earth == true OTHERWISE
%               don't calculate 
%       OPTIONAL OUTPUTS:==================================================
%        sim_options.time_integration == true -----------------------------
%           t_compute: computation time (s)
%        sim_options.save.atmos == true -----------------------------------
%           rho: freestream density (slugs/ft^3)
%           T: freestream temperature (f)
%           p: freestream pressure (lb/ft^2)
%           a: freestream speed of sound (ft/s)
%           nu: freestream Kinematic viscosity (ft^2/s)
%           g: gravity (ft/s^2)
%        sim_options.save.Mach == true ------------------------------------
%           Mach: Mach number
%        sim_options.save.Re == true --------------------------------------
%           Reynolds: Reynolds number
%        sim_options.save.xdot == true ------------------------------------
%           x_dot: Matrix of state derivatives
%           ax: x acceleration at CG
%           ay: y acceleration at CG
%           az: z acceleration at CG
%        sim_options.save.sense == true -----------------------------------
%           t_s: sensor timestamp
%           y: matrix of sensed output quantities
%           Dp0: true diffential pressure - in u dir
%           p_T: true total pressure - in u dir
%           V_T: true airspeed (from differntial pressure)
%           V_e: equivalent airspeed
%           V_c: calibrated airspeed
%           V_i: indicated airspeed (calibrated but with sensor errors)
%           H_c: pressure altitude
%           H_ci: Indicated pressure altitude
%           T_i: indicated temperature
%        sim_options.save.forces == true ----------------------------------
%           F_b: Matrix of body fixed forces in x,y,z directions
%           M_b: Matrix of body fixed moments in x,y,z directions
%        sim_options.save.prop_forces == true------------------------------
%           F_p: Matrix of body fixed propulsion forces in x,y,z
%           M_p: Matrix of body fixed propulsion moments in x,y,z
%        sim_options.save.coefs == true -----------------------------------
%           CL: lift coefficient (time history
%           CD: drag coefficient (time history)
%           CY: side force coefficient (time history)
%           Cl: rolling moment coefficient (time history)
%           Cm: pitching moment coefficient (time history)
%           Cn: yawing moment coefficient (time history)
%           p_b: non-dim roll rate time hisotry
%           q_b: non-dim pitch rate time history
%           r_b: non-dim yaw rate time history
%           CT: thtrust coefficient
%           DCL: change in lift coefficient due to propeller
%        sim_options.save.load == true ------------------------------------
%           nx_g: g load in body fixed x direction
%           ny_g: g load in body fixed y direction
%           nz_g: g load in body fixed z direction
%
% Sam Jaeger
% jaege246@umn.edu
% 2/18/2024
%   Revised: 3/4/2024
%   Revised: 3/6/2024
%   Revised: 9/21/2025
%   Revised: 10/5/2025: added Dryden turb. & documentation
%   Revised: 12/11/2025: added sensor models
%   Revised: 12/31/2025: adaptive time stepping, integral control states, 
%       prop dynamics, integral wind up protection, controller bandwidth
%   Revised: 4/8/2026

function [sim_data_out] = RK4(aircraft,sim_options)
    ICS = sim_options.ICS;
    t = sim_options.t;
    if size(ICS,1) ~= 16 && sim_options.disturb.gusts == false && aircraft.control.feedback.int_control == false && aircraft.propulsion.prop_dynamics == true
        error('ICS vector must be 16 x 1!')
    elseif size(ICS,1) ~= 15 && sim_options.disturb.gusts == false && aircraft.control.feedback.int_control == false && aircraft.propulsion.prop_dynamics == false
        error('ICS vector must be 15 x 1!')
    elseif size(ICS,1) ~= 26 && sim_options.disturb.gusts == true && aircraft.control.feedback.int_control == true && aircraft.propulsion.prop_dynamics == true
        error('ICS vector must be 26 x 1!')
    elseif size(ICS,1) ~= 18 && sim_options.disturb.gusts == false && aircraft.control.feedback.int_control == true && aircraft.propulsion.prop_dynamics == true
        error('ICS vector must be 18 x 1!')
    elseif size(ICS,1) ~= 24 && sim_options.disturb.gusts == true && aircraft.control.feedback.int_control == false && aircraft.propulsion.prop_dynamics == true
        error('ICS vector must be 24 x 1!')
    elseif size(ICS,1) ~= 25 && sim_options.disturb.gusts == true && aircraft.control.feedback.int_control == true && aircraft.propulsion.prop_dynamics == false
        error('ICS vector must be 25 x 1!')
    elseif size(ICS,1) ~= 17 && sim_options.disturb.gusts == false && aircraft.control.feedback.int_control == true && aircraft.propulsion.prop_dynamics == false
        error('ICS vector must be 17 x 1!')
    elseif size(ICS,1) ~= 23 && sim_options.disturb.gusts == true && aircraft.control.feedback.int_control == false && aircraft.propulsion.prop_dynamics == false
        error('ICS vector must be 23 x 1!')
    elseif size(t,1) > 1
        error('t must be a vector!')
    end
   
    if sim_options.variable_dt == true
        n_step = 10*length(t);
    else
        n_step = length(t);
    end
    %%%%%%%%%%%%%%%%%% INITALIZE %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    if sim_options.disturb.gusts == true && aircraft.control.feedback.int_control == true && aircraft.propulsion.prop_dynamics == true
        x = NaN(26,n_step);
    elseif sim_options.disturb.gusts == false && aircraft.control.feedback.int_control == true && aircraft.propulsion.prop_dynamics == true
        x = NaN(18,n_step);
    elseif sim_options.disturb.gusts == true && aircraft.propulsion.prop_dynamics == true
        x = NaN(24,n_step);
    elseif sim_options.disturb.gusts == true && aircraft.control.feedback.int_control == true && aircraft.propulsion.prop_dynamics == false
        x = NaN(25,n_step);
    elseif sim_options.disturb.gusts == false && aircraft.control.feedback.int_control == true && aircraft.propulsion.prop_dynamics == false
        x = NaN(17,n_step);
    elseif sim_options.disturb.gusts == true && aircraft.propulsion.prop_dynamics == false
        x = NaN(23,n_step);
    else
        x = NaN(15,n_step);
    end
    x(:,1) = ICS;

    altitude = NaN(n_step,1); altitude(1) = - ICS(9);

    phi_theta_psi = NaN(n_step,3); % attitude
    phi_theta_psi(1,:) = attitude_from_quats(ICS(10:13)')';
    
    PHI_PSI_H = NaN(3,n_step); % lat-long altitude
    PHI_PSI_H(:,1) = sim_options.earth.PHI_PSI_H_0';
    
    Velocity = NaN(n_step,1); 
    alpha  = NaN(n_step,1);
    beta_f = NaN(n_step,1);
    beta = NaN(n_step,1);
    alpha_dot = NaN(n_step,1);  alpha_dot(1) = 0;
    beta_f_dot = NaN(n_step,1); beta_f_dot(1) = 0;
    beta_dot = NaN(n_step,1); beta_dot(1) = 0;

    [alpha(1),beta(1),Velocity(1),beta_f(1)] = body_to_stab(x(:,1));

    if sim_options.save.atmos == true
        rho = NaN(n_step,1); 
        T = NaN(n_step,1); 
        p = NaN(n_step,1); 
        a = NaN(n_step,1);
        nu = NaN(n_step,1); 
        g = NaN(n_step,1);
        gb = NaN(3,n_step);
        if altitude(1) <= sim_options.const_dens_alt % fix atmospheric variables below desired alt
            [rho(1), T(1), p(1), a(1), nu(1), ~, ~] = ATMOS_1976(0,'US',sim_options.disp_alt_warn);
            g(1) = 32.17404855643;
        else
            [rho(1), T(1), p(1), a(1), nu(1), g(1), ~] = ATMOS_1976(altitude(1),'US',sim_options.disp_alt_warn);
        end
    end
    if sim_options.save.grav == true && sim_options.WGS84_gravity == false
        gb(:,1) = earth_to_body(x(10:13,1)',[0;0;g(1)]');
    elseif sim_options.save.grav == true && sim_options.WGS84_gravity == true
        gb(:,1) = grav_WGS84(altitude(1), sim_options.earth.PHI_PSI_H_0(1)*180/pi,'US'); 
    end

    control_vec = NaN(5,n_step);
    control_vec(:,1) = control_input(t(1),x(:,1),[sim_options.delta_T_ICS; 0;0;0;0],0.01,aircraft);

    n = NaN(n_step,1);
    n(1) = prop_eq(Velocity(1),rho(1),control_vec(1,1),x(:,1),aircraft);
    J = NaN(n_step,1);J(1)=ICS(1)/n(1)/aircraft.propulsion.d;

    if sim_options.save.xdot == true
        x_dot = NaN(size(x));
        x_gust = NaN(6,n_step);
        [x_dot(:,1), x_gust(:,1)] =  FLIGHT_SIM_EOM(t(1), x(:,1), control_vec(:,1), zeros(1,4), [0,0], aircraft, sim_options);
        ax = NaN(1,n_step); 
        ay = NaN(1,n_step); 
        az = NaN(1,n_step); 
        ax(1) = x_dot(1,1) - x(6,1)*x(2,1) + x(5,1)*x(3,1) + g(1)*sin(phi_theta_psi(1,2));
        ay(1) = x_dot(2,1) - x(4,1)*x(3,1) + x(6,1)*x(1,1) - g(1)*cos(phi_theta_psi(1,2))*sin(phi_theta_psi(1,1));
        az(1) = x_dot(3,1) - x(5,1)*x(1,1) + x(4,1)*x(2,1) - g(1)*cos(phi_theta_psi(1,2))*cos(phi_theta_psi(1,1));
    end

    
    % initalize sensors
    if sim_options.save.sense == true && sim_options.save.xdot == true && sim_options.save.atmos == true
        t_s = NaN(n_step,1); % sensor timestamp
        y = NaN(25,n_step);
        Dp0 = NaN(n_step,1); % true differential pressure
        p_T = NaN(n_step,1); % true total pressure
        V_T = NaN(n_step,1);% true sensed airspeed
        V_e = NaN(n_step,1); % equivalent airspeed
        V_c = NaN(n_step,1); % calibrated airspeed
        V_i = NaN(n_step,1); % indicated airspeed
        H_c = NaN(n_step,1); % pressure altitude
        H_ci = NaN(n_step,1); % indicated pressure altitude
        T_i = NaN(n_step,1); % indicated pressure
        [y(:,1), Dp0(1), p_T(1), T_i(1)] = aircraft_sense(x(:,1),control_vec(:,1),x_dot(:,1),phi_theta_psi(1,:)',[ax(1),ay(1),az(1)],p(1),T(1),a(1),n(1),aircraft.sense);
        t_s(1) = 0;
        V_T(1) = true_airspeed(y(11,1),p(1),T_i(1),aircraft.sense.lam_Dp,aircraft.sense.b_Dp);
        V_e(1) = equivalent_airspeed(y(11,1),p(1),aircraft.sense.lam_Dp,aircraft.sense.b_Dp);
        V_c(1) = calibrated_airspeed(y(11,1),aircraft.sense.lam_Dp,aircraft.sense.b_Dp);
        V_i(1) = indicated_airspeed(y(11,1));
        H_c(1) = press_alt(p(1),0,0);
        H_ci(1) = press_alt(y(10,1),aircraft.sense.lam_Ps, aircraft.sense.b_Ps);
    end

    if sim_options.save.forces == true
        F_b = NaN(3,n_step); 
        M_b  = NaN(3,n_step);
        [F_b(:,1), M_b(:,1)] = AeroForces(x(:,1), rho(1), [0,0], control_vec(:,1), aircraft);
    end
    
    if sim_options.save.coefs == true
        CL = NaN(n_step,1);CL(1)=0;
        CD = NaN(n_step,1);CD(1)=0;
        CY = NaN(n_step,1);CY(1)=0;
        Cl = NaN(n_step,1);Cl(1)=0;
        Cm = NaN(n_step,1);Cm(1)=0;
        Cn = NaN(n_step,1);Cn(1)=0;
        p_b = NaN(n_step,1);p_b(1)=0;
        q_b = NaN(n_step,1);q_b(1)=0;
        r_b = NaN(n_step,1);r_b(1)=0;       
        CT = NaN(n_step,1);CT(1)=0;
        DCL = NaN(n_step,1);DCL(1)=0;   
    end
   
    if sim_options.save.prop_forces == true
        F_p = NaN(3,n_step); 
        M_p  = NaN(3,n_step);
        [F_p(:,1), M_p(:,1)] = PropForces(x(:,1), rho(1), control_vec(1,1), aircraft.propulsion);
    end
    if sim_options.save.Mach == true
        Mach = NaN(n_step,1); Mach(1) = Velocity(1)/a(1);
    end
    if sim_options.save.Re == true
        Reynolds = NaN(n_step,1); Reynolds(1) = aircraft.geom.c_b_w*Velocity(1)/nu(1);
    end
    
    %%%%%%%%%%%%%%%%%% TIME MARCH %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    if sim_options.time_integration == true
        tic
    end
    u = control_input(t(:,1),x(:,1),control_vec(:,1),0.01,aircraft); % inital timestep
    if sim_options.variable_dt == true
        Dx = ones(length(x(:,1)),1); % inialize
        dt = t(2) - t(1);
    end
    for kk=2:n_step 
        %%%%%%%%%%%%%%%%%%%%%%%% RK4 %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
        if sim_options.variable_dt == true % adaptive timestepping
            Xc = norm(Dx,1); % Stengel 3.18

            % timestep change
            if Xc > sim_options.Xc_max % half timestep
                dt = dt/2;
            elseif Xc < sim_options.Xc_min % double timestep
                dt = 2*dt;
            end

            % timestep limits
            if dt> sim_options.dt_max
                dt = sim_options.dt_max;
            elseif dt < sim_options.dt_min
                dt = sim_options.dt_min;
            end

            t(kk) = t(kk-1) + dt;
        else % constant timestepping
            dt = t(kk) - t(kk-1);
        end
        
        alphabeta_dot = [alpha_dot(kk-1);beta_dot(kk-1)]*pi/180; % use previous time derivative (rad/s)
        if sim_options.disturb.gusts == true
            if sim_options.disturb.band_limited == true
                w = sim_options.disturb.dist_vec(kk-1,:);
            else
                w = randn(4,1)*sqrt(pi/dt); % use band limited noise
            end
        else
            w = [0;0;0;0];
        end

        if sim_options.ABM == true && kk >=4 && sim_options.save_xdot == true
            % Adams-Bashforth-Molton  

            % update control input
            if aircraft.control.feedback.t_c_band <= dt
                u = control_input(t(:,kk-1),x(:,kk-1),control_vec(:,kk-1),dt,aircraft);
            else
                if rem(t(:,kk-1),aircraft.control.feedback.t_c_band) <= aircraft.control.feedback.t_c_band*0.01
                    if aircraft.control.feedback.noisy_measurements == false
                        u = control_input(t(:,kk-1),x(:,kk-1),control_vec(:,kk-1),dt,aircraft);
                    else
                        u = control_input_noisy(t(:,kk-1),x(:,kk-1),y(:,kk-1),control_vec(:,kk-1),dt,aircraft);
                    end
                end
            end

            % 3.4-15 in Stevens-Lewis
            Dx = (dt/12)*(23*x_dot(:,kk-1) - 16*x_dot(:,kk-2) + 5*x_dot(:,kk-3));
            %Dx = (dt/2)*(3*x_dot(:,kk-1) - x_dot(:,kk-2));

            x(:,kk) = x(:,kk-1) + Dx;
        else
        t_12 = t(kk-1) + dt/2; % midpoint of the time interval

        if  aircraft.control.feedback.t_c_band <= dt

            % dx1
            u = control_input(t(:,kk-1),x(:,kk-1),control_vec(:,kk-1),dt,aircraft);
            dx1 = FLIGHT_SIM_EOM(t(:,kk-1), x(:,kk-1), u, w, alphabeta_dot, aircraft, sim_options)*dt;
    
            % dx2
            u = control_input(t_12,x(:,kk-1) + dx1/2,control_vec(:,kk-1),dt,aircraft);
            dx2 = FLIGHT_SIM_EOM(t_12, x(:,kk-1) + dx1/2, u, w, alphabeta_dot, aircraft, sim_options)*dt;
            
            % dx3
            u = control_input(t_12,x(:,kk-1) + dx2/2,control_vec(:,kk-1),dt,aircraft);
            dx3 = FLIGHT_SIM_EOM(t_12, x(:,kk-1) + dx2/2, u, w, alphabeta_dot, aircraft, sim_options)*dt;
            
            % dx4
            u = control_input(t(kk),x(:,kk-1) + dx3,control_vec(:,kk-1),dt,aircraft);
            dx4 = FLIGHT_SIM_EOM(t(kk), x(:,kk-1) + dx3, u, w, alphabeta_dot, aircraft, sim_options)*dt;
            
        else
            % update control input
            if rem(t(:,kk-1),aircraft.control.feedback.t_c_band) <= aircraft.control.feedback.t_c_band*0.01
                if aircraft.control.feedback.noisy_measurements == false
                    u = control_input(t(:,kk-1),x(:,kk-1),control_vec(:,kk-1),dt,aircraft);
                else
                    u = control_input_noisy(t(:,kk-1),x(:,kk-1),y(:,kk-1),control_vec(:,kk-1),dt,aircraft);
                end
            end

            % dx1
            dx1 = FLIGHT_SIM_EOM(t(:,kk-1), x(:,kk-1), u, w, alphabeta_dot, aircraft, sim_options)*dt;
    
            % dx2
            dx2 = FLIGHT_SIM_EOM(t_12, x(:,kk-1) + dx1/2, u, w, alphabeta_dot, aircraft, sim_options)*dt;
            
            % dx3
            dx3 = FLIGHT_SIM_EOM(t_12, x(:,kk-1) + dx2/2, u, w, alphabeta_dot, aircraft, sim_options)*dt;
            
            % dx4
            dx4 = FLIGHT_SIM_EOM(t(kk), x(:,kk-1) + dx3, u, w, alphabeta_dot, aircraft, sim_options)*dt;

        end
        
            Dx = (dx1 + 2*dx2 + 2*dx3 + dx4)/6;
    
            % Integrate -> Eq 3.6-16 Stengel
            x(:,kk) = x(:,kk-1) + Dx;
        end

        % integrator wind up protection
        if aircraft.control.feedback.int_control == true
            for mm =1:length(aircraft.control.feedback.yref(1,:))
                if t >= aircraft.control.feedback.t_switch(mm) 
                        err_h = (-x(9,kk)) - aircraft.control.feedback.yref(1,mm); %  error between altitude and reference altitude
                end
            end 
            if aircraft.propulsion.prop_dynamics == true
                i_h_error = 17;
                i_V_error = 18;
            else
                i_h_error = 16;
                i_V_error = 17;
            end
            if err_h >=  aircraft.control.feedback.e_h_max
                x(i_h_error,kk) = 0;
            elseif abs(x(i_h_error,kk)) >= aircraft.control.feedback.int_h_max  % altitude error integrator stop
                x(i_h_error,kk) = sign(x(i_h_error,kk))*aircraft.control.feedback.int_h_max;
            end
            if err_h >= aircraft.control.feedback.e_h_max
                x(i_V_error,kk) = 0;
            elseif abs(x(i_V_error,kk)) >= aircraft.control.feedback.int_V_max % velocity error integrator stop
                x(i_V_error,kk) = sign(x(i_V_error,kk))*aircraft.control.feedback.int_V_max;
            end
        end

        %%%%%%%%%%%%%%%%%%%% STORAGE %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
        % compute quantities for storage
        altitude(kk) = -x(9,kk);
        if aircraft.control.feedback.t_c_band <= dt
            control_vec(:,kk) = control_input(t(kk),x(:,kk),control_vec(:,kk-1),dt,aircraft);
        else
            control_vec(:,kk) = u;
        end

        % attitude
        phi_theta_psi(kk,:) = attitude_from_quats(x(10:13,kk)')';

        % atmospheric properties
        if sim_options.save.atmos == true %  atmospheric properties
            if altitude(kk) <= sim_options.const_dens_alt
                rho(kk) = rho(1);
                T(kk) = T(1);
                p(kk) = p(1);
                a(kk) = a(1);
                nu(kk) = nu(1);
                g(kk) = g(1);
            elseif altitude(kk) <= 60000 % use McCormick below 60k'
                g(kk) = g(1); % make gravity constant
                [rho(kk), T(kk), p(kk), a(kk), nu(kk)] = ATMOS(altitude(kk),'US');
            else
                [rho(kk), T(kk), p(kk), a(kk), nu(kk), g(kk), ~] = ATMOS_1976(altitude(kk),'US',sim_options.disp_alt_warn);
            end
        end

        if sim_options.save.xdot == true
            [x_dot(:,kk), x_gust(:,kk)] = FLIGHT_SIM_EOM(t(kk), x(:,kk), control_vec(:,kk), w, alphabeta_dot, aircraft, sim_options);
            
            % aerodynamic angles (deg)
            [alpha(kk),beta(kk),Velocity(kk),beta_f(kk)] = body_to_stab(x(1:3,kk) + x_gust(1:3,kk));

            % accelerations -> morelli 3.52
            %   add in gust accelerations
            if sim_options.disturb.gusts == true
            ax(kk) = x_dot(1,kk) + x_dot(end-7,kk) - x(6,kk)*x(2,kk) + x(5,kk)*x(3,kk) + g(kk)*sin(phi_theta_psi(kk,2));
            ay(kk) = x_dot(2,kk) + x_dot(end-6,kk) - x(4,kk)*x(3,kk) + x(6,kk)*x(1,kk) - g(kk)*cos(phi_theta_psi(kk,2))*sin(phi_theta_psi(kk,1));
            az(kk) = x_dot(3,kk) + x_dot(end-4,kk) - x(5,kk)*x(1,kk) + x(4,kk)*x(2,kk) - g(kk)*cos(phi_theta_psi(kk,2))*cos(phi_theta_psi(kk,1));
            else
            ax(kk) = x_dot(1,kk) - x(6,kk)*x(2,kk) + x(5,kk)*x(3,kk) + g(kk)*sin(phi_theta_psi(kk,2));
            ay(kk) = x_dot(2,kk) - x(4,kk)*x(3,kk) + x(6,kk)*x(1,kk) - g(kk)*cos(phi_theta_psi(kk,2))*sin(phi_theta_psi(kk,1));
            az(kk) = x_dot(3,kk) - x(5,kk)*x(1,kk) + x(4,kk)*x(2,kk) - g(kk)*cos(phi_theta_psi(kk,2))*cos(phi_theta_psi(kk,1));
            end

            % aero angle derivatives (in deg)
            %   exact expressions
            Vdot = (x(1,kk)*x_dot(1,kk) + x(2,kk)*x_dot(2,kk) + x(3,kk)*x_dot(3,kk))/Velocity(kk);
            uv2 = x(1,kk)^2 + x(3,kk)^2;
            alpha_dot(kk) = (x(1,kk)*x_dot(3,kk) - x(3,kk)*x_dot(1,kk))/(uv2)*180/pi; 
            beta_dot(kk) = (Velocity(kk)*x_dot(2,kk) - x(2,kk)*Vdot)/Velocity(kk)/sqrt(uv2)*180/pi;
            beta_f_dot(kk) = (beta_dot(kk)*(secd(beta(kk))^2)*secd(alpha(kk)) + alpha_dot(kk)*tand(beta(kk)).*secd(alpha(kk))*tand(alpha(kk)))/(secd(beta_f(kk))^2);
        else
            % aerodynamic angles (deg)
            [alpha(kk),beta(kk),Velocity(kk),beta_f(kk)] = body_to_stab(x(1:3,kk) + x_gust(1:3,kk));

            % aero angle derivatives (in deg)
            %   backward differencing (approximate expressions)
             alpha_dot(kk) = (alpha(kk) - alpha(kk-1))/dt;
             beta_f_dot(kk) = (beta_f(kk) - beta_f(kk-1))/dt;
             beta_dot(kk) = (beta(kk) - beta(kk-1))/dt;
        end

        % lat-long
        PHI_PSI_H(:,kk) = [x(14:15,kk); altitude(kk)];

        % propeller rev /s
        if aircraft.propulsion.prop_dynamics == true
            n(kk) = x(16,kk);
        else
            n(kk) = prop_eq(Velocity(kk),rho(kk),control_vec(1,kk),x(:,kk),aircraft);
        end
        J(kk) = Velocity(kk)/n(kk)/aircraft.propulsion.d; % advance ratio

        % sensors
        if sim_options.save.sense == true && sim_options.save.xdot == true && sim_options.save.atmos == true
            if rem(t(:,kk-1),aircraft.sense.t_sense_bw) <= aircraft.sense.t_sense_bw*0.01
                t_s(kk) = t(kk);
                [y(:,kk), Dp0(kk), p_T(kk), T_i(kk)] = aircraft_sense(x(:,kk),control_vec(:,kk),x_dot(:,kk),phi_theta_psi(kk,:)',[ax(kk);ay(kk);az(kk)],p(kk),T(kk),a(kk),n(kk),aircraft.sense);
                V_T(kk) = true_airspeed(y(11,kk),y(10,kk),T_i(kk),aircraft.sense.lam_Dp,aircraft.sense.b_Dp);
                V_e(kk) = equivalent_airspeed(y(11,kk),y(10,kk),aircraft.sense.lam_Dp,aircraft.sense.b_Dp);
                V_c(kk) = calibrated_airspeed(y(11,kk),aircraft.sense.lam_Dp,aircraft.sense.b_Dp); % calibrated airspeed
                V_i(kk) = indicated_airspeed(y(11,kk)); % indicated airspeed
                H_c(kk) = press_alt(p(kk),0,0); % true pressure altitude
                H_ci(kk) = press_alt(y(10,kk),aircraft.sense.lam_Ps, aircraft.sense.b_Ps); % indicated pressure altitude
            else
                t_s(kk) = t_s(kk-1);
                y(:,kk) = y(:,kk-1);
                Dp0(kk) = Dp0(kk-1);
                p_T(kk) = p_T(kk-1);
                V_T(kk) = V_T(kk-1);
                V_e(kk) = V_e(kk-1);
                V_c(kk) = V_c(kk-1); 
                V_i(kk) = V_i(kk-1);
                T_i(kk) = T_i(kk-1);
                H_c(kk) =  H_c(kk-1);
                H_ci(kk) = H_ci(kk-1);
            end
        end

        if sim_options.save.forces == true && sim_options.save.prop_forces == true
            [F_b(:,kk), M_b(:,kk), F_p(:,kk),M_p(:,kk)] = AeroForces(x(:,kk), rho(kk), alphabeta_dot, control_vec(:,kk), aircraft, false, x_gust(:,kk));
        elseif sim_options.save.forces == true && sim_options.save.prop_forces == false
            [F_b(:,kk), M_b(:,kk), ~,~] = AeroForces(x(:,kk), rho(kk), alphabeta_dot, control_vec(:,kk), aircraft, false, x_gust(:,kk));
        end

        if sim_options.save.coefs == true
            % non dim rates
            p_b(kk) = x(4,kk)*aircraft.geom.b_w/2/Velocity(kk); % roll
            q_b(kk) = x(5,kk)*aircraft.geom.c_b_w/2/Velocity(kk); % pitch
            r_b(kk) = x(6,kk)*aircraft.geom.b_w/2/Velocity(kk); % yaw
            [CL(kk), CD(kk), CY(kk), Cl(kk), Cm(kk), Cn(kk)] = AeroCoefs(alpha(kk)*pi/180, beta(kk)*pi/180, alpha_dot(kk)*pi/180, beta_dot(kk)*pi/180, p_b(kk), q_b(kk), r_b(kk), control_vec(:,kk), aircraft);
            CT(kk) = polyval(aircraft.propulsion.p_CT,J(kk));
            if aircraft.propulsion.enhanse_lift == true
                DCL(kk) = change_lift(alpha(kk)*pi/180,J(kk), CL(kk),aircraft);
            else
                DCL(kk) = 0;
            end
            CL(kk) = CL(kk) + DCL(kk);
        end

        % non dim numbers
        if sim_options.save.Mach == true
            Mach(kk) = Velocity(kk)/a(kk);
        end
        if sim_options.save.Re == true
            Reynolds(kk) = aircraft.geom.c_b_w*Velocity(kk)/nu(kk);
        end
        if sim_options.save.grav == true && sim_options.WGS84_gravity == false
            % body fixed accel due to gravity
            gb(:,kk) = earth_to_body(x(10:13,kk)',[0;0;g(kk)]');
        elseif sim_options.save.grav == true && sim_options.WGS84_gravity == true
            gb(:,kk) = grav_WGS84(altitude(kk), sim_options.earth.PHI_PSI_H_0(1)*180/pi,'US'); 
        end


        %%%%%%%%%%%%%%%%%%%% TERMINATE FLIGHT %%%%%%%%%%%%%%%%%%%%%%%%%%%%%
        % Check state to terminate integration
        terminate = terminate_flight(t(kk),altitude(kk),alpha(kk),beta(kk),phi_theta_psi(kk,:),sim_options);
        if terminate == true
            break
        end
        if t(kk) > sim_options.t_end
            break
        end

        %%%%%%%%%%%%%%%%%%%% PLOT INTEGRATED QUANTITIES %%%%%%%%%%%%%%%%%%%
        if floor(kk/sim_options.n_tstep_disp) == kk/sim_options.n_tstep_disp && sim_options.display_integration_time == true
            disp(append('time = ',num2str(t(kk))))
            % plot relevant quantities realtime
            if sim_options.plot_real_time == true
                figure(6969); plot3(x(7,kk),x(8,kk),-x(9,kk),'.b'); grid on; xlabel('$x_f$ (ft)','Interpreter','latex','FontSize',20); ylabel('$y_f$ (ft)','Interpreter','latex','FontSize',20); zlabel('$-z_f$ (ft)','Interpreter','latex','FontSize',20); title('Integrated Positon Realtime','FontSize',20); axis equal; hold on; drawnow
            end
        end
    end
    if t(kk) < sim_options.t_end
        disp('Did not reach final integration time')
    end
    if sim_options.plot_real_time == true
        hold off
    end
    if sim_options.time_integration == true
        %toc
        t_compute = toc;
        disp(append('Compute time (s): ',num2str(t_compute)))
        sim_data_out.t_compute= t_compute;
    end
    %%%%%%%%%%%%%%% ASSEMBLE RESULTS INTO DATA STRUCTURE %%%%%%%%%%%%%%%%%%
    % REMOVE NaN VALUES 
    sim_data_out.altitude = rmmissing(altitude)';
    sim_data_out.control_vec = control_vec(:,1:kk)';
    sim_data_out.Velocity = rmmissing(Velocity)';
    sim_data_out.alpha  = rmmissing(alpha)';
    sim_data_out.beta_f = rmmissing(beta_f)';
    sim_data_out.beta = rmmissing(beta)';
    sim_data_out.alpha_dot = rmmissing(alpha_dot)';
    sim_data_out.beta_f_dot = rmmissing(beta_f_dot)';
    sim_data_out.beta_dot = rmmissing(beta_dot)';

    % state vector
    sim_data_out.t_out = t(1:kk);
    sim_data_out.X_out = x(:,1:kk);

    sim_data_out.uvw = [x(1,1:kk); x(2,1:kk); x(3,1:kk)]'; %ft/s (kts 1.688)
    sim_data_out.pqr = [x(4,1:kk); x(5,1:kk); x(6,1:kk)]'*180/pi; % deg/s
    sim_data_out.XYZ = [x(7,1:kk); -x(8,1:kk); x(9,1:kk)]';
    sim_data_out.es_out = [x(10,1:kk); x(11,1:kk); x(12,1:kk); x(13,1:kk)]';

    % compute attitude
    sim_data_out.phi_theta_psi = (phi_theta_psi(1:kk,:))*180/pi;  % convert to deg
    sim_data_out.phi = sim_data_out.phi_theta_psi(1:end,1)';
    sim_data_out.theta = sim_data_out.phi_theta_psi(1:end,2)';
    sim_data_out.psi = sim_data_out.phi_theta_psi(1:end,3)';

    % flight path angle
    sim_data_out.gamma = asind(-sind(sim_data_out.beta).*cosd(sim_data_out.theta).*sind(sim_data_out.phi) ...
        + cosd(sim_data_out.beta).*(cosd(sim_data_out.alpha).*sind(sim_data_out.theta) ...
        - sind(sim_data_out.alpha).*cosd(sim_data_out.theta).*cosd(sim_data_out.phi)));
    
    % bank angle
    sim_data_out.bank = acosd((cosd(sim_data_out.alpha).*cosd(sim_data_out.theta).*cosd(sim_data_out.phi) ...
        + sind(sim_data_out.alpha).*sind(sim_data_out.theta))./cosd(sim_data_out.gamma));

    % control vector
    sim_data_out.delta_T = sim_data_out.control_vec(:,1); 
    sim_data_out.delta_e = sim_data_out.control_vec(:,2)*180/pi;
    sim_data_out.delta_a = sim_data_out.control_vec(:,3)*180/pi;
    sim_data_out.delta_r = sim_data_out.control_vec(:,4)*180/pi;
    sim_data_out.delta_f = sim_data_out.control_vec(:,5)*180/pi;

    % termination 
    sim_data_out.terminate = terminate;

    % propeller properties
    sim_data_out.n = rmmissing(n);
    sim_data_out.J = rmmissing(J);

    % optional outputs
    if sim_options.save.atmos == true
        sim_data_out.rho = rmmissing(rho)';
        sim_data_out.T = rmmissing(T)';
        sim_data_out.p = rmmissing(p)';
        sim_data_out.a = rmmissing(a)';
        sim_data_out.nu = rmmissing(nu)';
        sim_data_out.g = rmmissing(g)';
    end
    if sim_options.save.grav == true
        sim_data_out.gb = gb(:,1:kk);
    end
    if sim_options.save.xdot == true
        sim_data_out.x_dot = x_dot(:,1:kk)';
        sim_data_out.x_gust = x_gust(:,1:kk)';
        sim_data_out.ax = ax(1:kk)';
        sim_data_out.ay = ay(1:kk)';
        sim_data_out.az = az(1:kk)';
    end
    if sim_options.save.sense == true && sim_options.save.xdot == true && sim_options.save.atmos == true
        sim_data_out.t_s = rmmissing(t_s(1:kk));
        sim_data_out.y = (y(:,1:kk)); 
        sim_data_out.Dp0 = rmmissing(Dp0);
        sim_data_out.p_T = rmmissing(p_T);
        sim_data_out.V_T = rmmissing(V_T); % true airspeed
        sim_data_out.V_e = rmmissing(V_e); % equivalent
        sim_data_out.V_c = rmmissing(V_c); % calibrated
        sim_data_out.V_i = rmmissing(V_i); % indicated
        sim_data_out.H_c = rmmissing(H_c); % pressure altitude
        sim_data_out.H_ci = rmmissing(H_ci); % indicated pressure altitude
        sim_data_out.T_i = rmmissing(T_i); % indicated temperature
    end
    
    if sim_options.save.forces == true
        sim_data_out.F_b = rmmissing(F_b,2)';
        sim_data_out.M_b  = rmmissing(M_b,2)';
    end
    if sim_options.save.prop_forces == true
        sim_data_out.F_p = rmmissing(F_p(:,1:kk)');
        sim_data_out.M_p = rmmissing(M_p(:,1:kk)');
    end
    
    if sim_options.save.Mach == true
        sim_data_out.mach = rmmissing(Mach)';
    else
        sim_data_out.mach = zeros(length(t),1);
    end
    if sim_options.save.Re == true
        sim_data_out.Reynolds = rmmissing(Reynolds)';
    end
    if sim_options.save.coefs == true
        sim_data_out.CL = rmmissing(CL);
        sim_data_out.CY = rmmissing(CY);
        sim_data_out.CD = rmmissing(CD);
        sim_data_out.Cl = rmmissing(Cl);
        sim_data_out.Cm = rmmissing(Cm);
        sim_data_out.Cn = rmmissing(Cn);
        sim_data_out.p_b = rmmissing(p_b);
        sim_data_out.q_b = rmmissing(q_b);
        sim_data_out.r_b = rmmissing(r_b);
        sim_data_out.CT = rmmissing(CT);
        sim_data_out.DCL = rmmissing(DCL);
    end

    % load factors
    if sim_options.save.load == true && sim_options.save.xdot
        sim_data_out.nx_g = ( ax(1:kk))./g(1:kk)';%aircraft.mass.W;
        sim_data_out.ny_g = ( ay(1:kk))./g(1:kk)';%aircraft.mass.W;
        sim_data_out.nz_g = ( -az(1:kk))./g(1:kk)';%/aircraft.mass.W;
    end

    % earth information
    sim_data_out.PHI_PSI_H =rmmissing( PHI_PSI_H');
end