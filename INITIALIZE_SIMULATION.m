% INITALIZE_SIMULATION.fcn returns aircraft properties data structure and
% simulation options data structure for flight simulation given the
% aircraft properties file and simuation input file.
%
% [aircraft,sim_options] = INITIALIZE_SIMULATION(Aircraft_Input_Filename, Simulation_Input_Filename)
%
% INPUTS:
%   Aircraft_Input_Filename: string variable of file location defining the
%       aircraft being simulated.
%   Simulation_Input_Filname: string variable of file location defining the
%       simuation options.
%
% OUTPUTS:
%   aircraft: data structure containing information about the aircraft
%   sim_options: data structure containing information for the simulation
%
% Sam Jaeger
% jaege246@umn.edu
% 1/5/2024
%   Revised 1/9/2024: Added capability for non flat earth.
%   Revised 1/30/2024: Added Maziar's stl file reading capability
%   Revised 2/23/2024: Fixed stl file reading
%   Revised 9/21/2025: Changed formatting
%   Revised 12/31/2025: Added functionality
%   Revised 4/8/2026
%   Revised 11/17/2026: Added attitude time history plot, propulsion
%       properties

function [aircraft,sim_options] = INITIALIZE_SIMULATION(Aircraft_Input_Filename, Simulation_Input_Filename)

    run(Aircraft_Input_Filename) % Get Aircraft Properties
    %%%%%%%% MASS PROPERTIES %%%%%%%%%
    mass.W = W;
    mass.Inertia = [I_xx, -I_xy, -I_xz; -I_xy, I_yy, -I_yz; -I_xz,-I_yz, I_zz];
    mass.inv_Inertia = inv(mass.Inertia); % Invert Inertia Matrix
    mass.gyro = [0, -h_z, h_y; h_z, 0, -h_x; -h_y, h_x, 0];
    mass.xcg = xcg; % center of mass (ft) - in flight dynamic frame
    mass.ycg = ycg; % center of mass (ft)
    mass.zcg = zcg; % center of mass (ft)

    aircraft.mass = mass;
    %%%%%% GEOMETRY PROPERTIES %%%%%%
    geom.S_w = S_w; % ft^2 % main wing area
    geom.b_w = b_w; % ft % wing span
    geom.c_b_w = c_b_w; % ft % mean aero chord
    geom.xnp = xnp; % neutral point (ft) unused?
    geom.geom_rot_mat = geom_rot_mat; 

    %m2ft = 3.28084;% convert meters to ft
    if geom_from_stl_file == true
        % STL GEOMETRY PROPERTIES %
        % this is from Hemati's NAflightsim code get_geom.fcn
        % Read geometry data from file, then populate vehicle.geom accordingly
        %   .mat file must be in units of feet
        if exist([stlfile '.mat']) == 2
            N=load([stlfile '.mat'],'N');
            n=load([stlfile '.mat'],'n');
            v=load([stlfile '.mat'],'v');
            N=N.N;
            n=n.n;
            v=v.v;
        elseif exist(stlfile) == 2
            [N,v,n] = get_stl_data(stlfile,'US'); % will convert to ft
        else
            error('Geometry/STL data file does not exist as specified.')
        end
        
        % Fix coordinate System
        aircraft.geom.geom_rot_mat = geom_rot_mat;
        
        % Given vertices v = [v1(1:3) v2(1:3) v3(1:3)]
        % determine element areas S and centroids vc
        vc = (v(:,1:3) + v(:,4:6) + v(:,7:9))./3;
        
        N=length(vc);
        S = NaN(N,1);
        for ii = 1:N
            r1 = v(ii,1:3) - v(ii,7:9);
            r2 = v(ii,1:3) - v(ii,4:6);

            % check if normals are pointing outward...
            r = vc(ii,:) - [xcg;0;0]';
            dot_prod = dot(r,n(ii,:));

            if dot_prod<0
                geom.n(ii,:) = -n(ii,:);
            end

            S(ii) = 0.5*norm(cross(r1,r2)); % panel area
        end
        geom.N = N;
        geom.n = n;
        geom.v = v;
        geom.xc = vc; % control points
        geom.S = S;
        geom.Swet = sum(S); % wetted area
        croot = max(v(:,1))-min(v(:,1));
        b = max(v(:,3))-min(v(:,3));
        
        %vehicle.geom.Sref = 0.5*b*croot; % reference area = projected area
        geom.S_w = 0.5*b*croot; % reference area = wetted area
        geom.cref = croot; % distance from nose to tail [ft]
        geom.b_w = b; % span (tip to tip) [ft]
        geom.c_b_w = 2*croot^2/3/b; % reference chord (mean areadynamic chord for delta wing, zero taper ratio)
        geom.c_r = croot;
    end

    aircraft.geom = geom;

    %%%%%%% AERODYNAMIC COEFFICIENTS %%%%%
    aircraft.aero.aero_data_mat = aero_data_mat;
    
    if aero_data_mat == true
        aircraft.aero.aero_data_matfile = aero_data_matfile;
        load(aero_data_matfile,'CL','CD','CM','alpha','delta')

        aircraft.aero.method = method;

        % currenly only implemented for longitudinal quantities
        aircraft.aero.CL = CL(:,:);
        aircraft.aero.CD = CD(:,:);
        aircraft.aero.Cm = CM(:,:);

        aircraft.aero.alpha_table = alpha*pi/180; % be careful about rad/deg
        aircraft.aero.delta_table = delta*pi/180; 
    end

    % Specifiy aerodynamic model
    aircraft.aero.Newtonian_Aerodynamics = Newtonian_Aerodynamics;
    if Newtonian_Aerodynamics == true
        aircraft.aero.plot_cp = plot_cp;
        aircraft.aero.modNA = modNA;
    end

    aircraft.aero.unsteady = unsteady;
    aircraft.aero.nonlin = nonlin;

    aircraft.aero.S = S; % linear terms matrix
    aircraft.aero.Sn = Sn; % nonlinear terms matrix
    aircraft.aero.Su = Su; % unsteady terms matrix
    aircraft.aero.CD_mat = CD_mat; % diagonal of quadratic drag terms

    aircraft.aero.C_D_0 = C_D_0; % drag @ zero alpha
    aircraft.aero.C_m_0 = C_m_0; % pitching moment @ zero alpha
    aircraft.aero.C_L_0 = C_L_0;% lift @ zero alpha
    aircraft.aero.Cl_0 = Cl_0; % roll moment @ zero alpha
    aircraft.aero.C_Yw_0 = C_Yw_0; % sideforce @ zero alpha
    aircraft.aero.C_n_0 = C_n_0; % Yawing moment @ zero alpha

    aircraft.aero.stall_blend = stall_blend;
    aircraft.aero.alpha_stall = alpha_stall; % AoA at stall
    aircraft.aero.alpha_b = alpha_b; % blending angle of attack
    aircraft.aero.M = M; % blending function for stall model

    
    %%%%%%%  PROPULSION PROPERTIES %%%%%%%
    %propulsion.max_thrust = max_thrust;
    propulsion.glider_prop_jet = glider_prop_jet; 
    propulsion.Kmotor = Kmotor;
    propulsion.rpm_control = rpm_control;
    propulsion.prop_dynamics = prop_dynamics;
    propulsion.P_max = P_max;
    propulsion.prop_Ixx = prop_Ixx;
    propulsion.min_throttle_input = min_throttle_input; 
    propulsion.max_rps = max_rps;
    propulsion.d = d;
    propulsion.p_CT = p_CT;
    propulsion.p_CP = p_CP;
    propulsion.p_f = p_f;
    propulsion.enhanse_lift = enhanse_lift;
    propulsion.z_prop = z_prop;
    propulsion.x_prop = x_prop;
    propulsion.x_wing_CP = x_wing_CP;
    propulsion.prop_moments = prop_moments;

    aircraft.propulsion = propulsion;

    %%%%%%% CONTROL PROPERTIES %%%%%%%%%%%
    control.max_deflect = max_deflect*pi/180; % convert to rad
    control.max_deflect_rate = max_deflect_rate;
    control.max_deflect(1,1) = 1;
    control.input_type = input_type;
    control.step.tstep = tstep;
    control.step.amp0 = amp0;
    control.step.amp = amp;
    control.thist.thist = thist;
    control.thist.uhist = uhist;
    control.thist.ttol = ttol;
    control.feedback.noisy_measurements = noisy_measurements;
    control.feedback.full_state_info = full_state_info;
    if full_state_info == true
        control.feedback.C = eye(13,13);
    else
        control.feedback.C = C;
    end
    control.feedback.t_c_band = t_c_band;
    control.feedback.int_h_max = int_h_max;
    control.feedback.int_V_max = int_V_max;
    control.feedback.K = K;
    control.feedback.yref = yref;
    control.feedback.ustat = ustat;
    control.feedback.e_h_max = e_h_max;
    control.feedback.hdot_ref = hdot_ref;
    control.feedback.int_control = int_control;
    control.feedback.t_switch = t_switch;
    
    % lqr parameters
    lqr.ustat = u_trim;
    lqr.xref = x_trim;
    lqr.K = Klqr;
    control.lqr = lqr;

    control.elevator = elevator;
    control.aileron = aileron;
    control.rudder = rudder;
    

    if geom_from_stl_file == true && (elevator == true || aileron == true || rudder == true)
        control.xcontrol = xcontrol;
        control.ycontrol = ycontrol;
        xc = geom.xc;
        % % carve out a control surface in steps
        xc_control = xc;
        n_control = n;
        S_control = S;
        % carve chordwise
        idx = xc_control(:,1)>=max(xc_control(:,1))-xcontrol;
        xc_control = xc_control(idx,:);
        n_control = n_control(idx,:);
        S_control = S_control(idx);
        % carve spanwise (specified via vertical threshold in vehicle)
        idx = abs(xc_control(:,2))<=ycontrol; %0.5*zcontrol;
        xc_control = xc_control(idx,:);
        n_control = n_control(idx,:);
        S_control = S_control(idx);
        
        control.xc = xc_control;
        control.n = n_control;
        control.S = S_control;
        
        % update vehicle geom accordingly (to remove redundancies with control surface elements)
        idx=find(~ismember(xc,xc_control,'rows'));
        xc = xc(idx,:);
        n = n(idx,:);
        S = S(idx,:);
        aircraft.geom.xc = xc;
        aircraft.geom.n = n;
        aircraft.geom.S = S;
        
        aircraft.geom.N = size(xc,1);
        control.N = size(xc_control,1);
        
        %plot3(xc_control(:,1),xc_control(:,2),xc_control(:,3),'b.'); hold on;
        %axis equal
        
        xhinge = xc_control(xc_control(:,1)==min(xc_control(:,1)),:);
        xhinge = xhinge(xhinge(:,2)==min(xhinge(:,2)),:);
        rhinge = xhinge(1,:)-xhinge(2,:);
        xhinge = mean(xhinge,1);
        %plot3(xhinge(:,1),xhinge(:,2),xhinge(:,3),'go')
        %plot3([xhinge(:,1) xhinge(:,1)+rhinge(:,1)],[xhinge(:,2) xhinge(:,2)+rhinge(:,2)],[xhinge(:,3) xhinge(:,3)+rhinge(:,3)],'r-o')
        
        control.xhinge = xhinge;
        control.rhinge = rhinge;
    end

    aircraft.control = control;

    %%%%%%%%%%%% SENSOR MODELS %%%%%%%%%%%%%%%%%%%%
    
    if sense_model == true
        sense.t_sense_bw = t_sense_bw; % sensor bandwidth

        sense.xyz_IMU = xyz_IMU; % IMU location wrt the cg
        sense.ab_XYZ = ab_XYZ; % alpha-beta sensor location wrt the cg

        % accelerometer model (xyz)
        sense.b_accel = b_accel; % vector of accel bias
        sense.lam_accel = lam_accel; % scale factor
        sense.sig_accel = sig_accel; % vector of standard deviations for accel noise
        sense.MR_accel = MR_accel; % vector of measurement range accel
        sense.R_accel = R_accel; % vector of measurement resolution accel

        % gyro model (xyz)
        sense.b_gyro = b_gyro; % vector of gyro bias
        sense.lam_gyro = lam_gyro; % scale factor
        sense.sig_gyro = sig_gyro; % vector of gyro std
        sense.MR_gyro = MR_gyro; % vector of gyro measurment range
        sense.R_gyro = R_gyro; % vector of gyro resolution
        
        % attitude sensor model
        sense.b_phi_theta_psi = b_phi_theta_psi; % vector of attitude bias
        sense.lam_phi_theta_psi= lam_phi_theta_psi; % scale factor
        sense.sig_phi_theta_psi = sig_phi_theta_psi; % vector of attitude std
        sense.MR_phi_theta_psi = MR_phi_theta_psi; % vector of attitude measurment range
        sense.R_phi_theta_psi = R_phi_theta_psi; % vector of attitude resolution

        % static sensor model 
        sense.b_Ps = b_Ps; % static pressure sensor bias
        sense.lam_Ps = lam_Ps; % scale factor
        sense.sig_Ps = sig_Ps; % std of static pressure sensor
        sense.MR_Ps = MR_Ps; % measurement range of static pressure sensor
        sense.R_Ps = R_Ps; % measurment resolution of static pressure sensor

        % differential pressure sensor model 
        sense.b_Dp = b_Dp; % total pressure sensor bias
        sense.lam_Dp = lam_Dp; % scale factor
        sense.sig_Dp = sig_Dp; % std of total pressure sensor
        sense.MR_Dp = MR_Dp; % measurement range of total pressure sensor
        sense.R_Dp = R_Dp; % measurment resolution of total pressure sensor

        % alpha sensor model
        sense.b_alpha = b_alpha; % alpha sensor bias
        sense.lam_alpha = lam_alpha;
        sense.sig_alpha = sig_alpha; % std of alpha sensor
        sense.MR_alpha = MR_alpha; % measurement range of alpha sensor
        sense.R_alpha = R_alpha; % measurment resolution of alpha sensor

        % beta_f sensor model
        sense.b_beta = b_beta; % beta sensor bias
        sense.lam_beta = lam_beta; % scale factor
        sense.sig_beta = sig_beta; % std of beta sensor
        sense.MR_beta = MR_beta; % measurement range of beta sensor
        sense.R_beta = R_beta; % measurment resolution of beta sensor

        % rpm model
        sense.b_rpm = b_rpm; % rpm sensor bias
        sense.lam_rpm = lam_rpm; % scale factor
        sense.sig_rpm = sig_rpm; % std of rpm sensor
        sense.MR_rpm = MR_rpm; % measurement range of rpm sensor
        sense.R_rpm = R_rpm; % measurment resolution of rpm sensor

        % control surface deflections
        sense.b_delta = b_delta; % vector bias of control surfaces deflections
        sense.lam_delta = lam_delta; % vector of scale factor for control surfaces deflections
        sense.sig_delta = sig_delta; % vector std of delta sensor
        sense.MR_delta = MR_delta; % measurement range of delta sensor
        sense.R_delta = R_delta; % measurment resolution of delta sensor

        % temperature sensor
        sense.Kt = Kt; % temperature recovery factor
        sense.b_T = b_T; % temperature sensor bias
        sense.lam_T = lam_T; % temperature sensor scale factor
        sense.sig_T = sig_T; % std of temperature sensor
        sense.MR_T = MR_T; % measurement range of temperature sensor
        sense.R_T = R_T; % measurment resolution of temperature sensor

        % lat-long-altitude solution
        sense.b_PHI_PSI_H = b_PHI_PSI_H; % vector of bias
        sense.lam_PHI_PSI_H = lam_PHI_PSI_H; % scale factor
        sense.sig_PHI_PSI_H = sig_PHI_PSI_H; % standard deviation of random error in position solution
        sense.MR_PHI_PSI_H = MR_PHI_PSI_H; % vector of measurment range
        sense.R_PHI_PSI_H = R_PHI_PSI_H; % vector of resolution

        % NED velocity solution
        sense.b_NED_vel = b_NED_vel; % vector of bias
        sense.lam_NED_vel = lam_NED_vel; % scale factor
        sense.sig_NED_vel = sig_NED_vel; % ft/s, standard deviation for NED velocity
        sense.MR_NED_vel = MR_NED_vel; % vector of measurment range
        sense.R_NED_vel = R_NED_vel; % vector of resolution

        aircraft.sense = sense;
    else
        aircraft.sense = [];
    end
    
    
    %%%%%%%%%%%% SIMULATION INPUTS %%%%%%%%%%%%%%%%
    run(Simulation_Input_Filename)
    %%%%%%%%%%%%%%% TIME %%%%%%%%%%%%%%%%%%%%%%%%%%
    sim_options.t_start = t_start; % s
    sim_options.t_end = t_end; % s
    sim_options.variable_dt = variable_dt;
    sim_options.dt = dt; 
    if variable_dt == true
        sim_options.n_steps = n_step_max;
        sim_options.Xc_min = Xc_min;
        sim_options.Xc_max = Xc_max;
        sim_options.dt_min = dt_min;
        sim_options.dt_max = dt_max;
    else
        sim_options.n_steps = round((t_end - t_start)/dt);
    end
    sim_options.t = t_start:dt:t_end;
    sim_options.n_tstep_disp = n_tstep_disp;
    sim_options.ABM = ABM; % Adams-Bashforth-Molton Integration scheme

    %%%%%%%%%%%% INITAL CONDITONS %%%%%%%%%%%%%%%%%
    xyz_dot_start = [u0;v0;w0]; % ft/s
    xyz_start = [x0;y0;z0]; % ft
    rotation_start = [p0;q0;r0]*pi/180; % deg/s to rad/s 
    es0 = quats_from_attitude([phi0*pi/180, theta0*pi/180, psi0*pi/180]); % convert attitude to quaterions

    if aircraft.propulsion.prop_dynamics == true
        rho0 = ATMOS(-z0,'US');
        %n0_roots = roots([p_CP(3)*(d^5), p_CP(2)*(d^4)*V0, (V0^2)*(d^3)*p_CP(1), - P_max/rho0*ustat(1)]);
        n0_roots = roots([p_CP(3)*(d^5), p_CP(2)*(d^4)*V0, (V0^2)*(d^3)*p_CP(1), - P_max/rho0*delta_T_ICS]);
        i_n0 = n0_roots > 0;
        n0 = n0_roots(i_n0);
    end

    sim_options.delta_T_ICS = delta_T_ICS;
    if gusts == true && aircraft.control.feedback.int_control == true && aircraft.propulsion.prop_dynamics == true
        sim_options.ICS = [xyz_dot_start; rotation_start; xyz_start; es0'; Lat_0*pi/180; Long_0*pi/180; n0;zeros(10,1)];
    
    elseif gusts == true && aircraft.control.feedback.int_control == true && aircraft.propulsion.prop_dynamics == false
        sim_options.ICS = [xyz_dot_start; rotation_start; xyz_start; es0'; Lat_0*pi/180; Long_0*pi/180; zeros(10,1)];

    elseif gusts == false && aircraft.control.feedback.int_control == true && aircraft.propulsion.prop_dynamics == true
        sim_options.ICS = [xyz_dot_start; rotation_start; xyz_start; es0'; Lat_0*pi/180; Long_0*pi/180; n0;zeros(2,1)];

    elseif gusts == true && aircraft.propulsion.prop_dynamics == true
        sim_options.ICS = [xyz_dot_start; rotation_start; xyz_start; es0'; Lat_0*pi/180; Long_0*pi/180; n0;zeros(8,1)];

    elseif gusts == true && aircraft.propulsion.prop_dynamics == false
        sim_options.ICS = [xyz_dot_start; rotation_start; xyz_start; es0'; Lat_0*pi/180; Long_0*pi/180; zeros(8,1)];

    elseif gusts == false && aircraft.control.feedback.int_control == true && aircraft.propulsion.prop_dynamics == false
        sim_options.ICS = [xyz_dot_start; rotation_start; xyz_start; es0'; Lat_0*pi/180; Long_0*pi/180; zeros(2,1)];
        
    else
        sim_options.ICS = [xyz_dot_start; rotation_start; xyz_start; es0'; Lat_0*pi/180; Long_0*pi/180;];
    end

    %%%%%%%%%%%%%%% GRAVITY/ATMOSPHERE MODEL %%%%%%
    sim_options.WGS84_gravity= WGS84_gravity;
    sim_options.const_grav_alt = const_grav_alt;
    sim_options.const_dens_alt = const_dens_alt;
    
    %%%%%%%%%%%%%%% DISTURBANCES %%%%%%%%%%%%%%%%%%
    %sim_options.disturb.wind_mag = wind_mag_fts;
    %sim_options.disturb.wind_heading_deg = wind_heading_deg;
    %sim_options.disturb.thermal_speed = thermal_speed_fts;
    
    sim_options.disturb.gusts = gusts;
    if gusts == true
        sim_options.disturb.sig_turb = sigma_turb;
        % sim_options.disturb.sig_u = sigma_u;
        % sim_options.disturb.sig_v = sigma_v;
        % sim_options.disturb.sig_w = sigma_w;
        if w_b_filt<1 && w_b_filt>0 % filter input
            sim_options.disturb.band_limited = true;
            B = fir1(n_b_filt,w_b_filt); % filter coefficients
            sim_options.disturb.dist_vec = filter(B,1,randn(length(sim_options.t),4))*sqrt(pi/dt);
        else
            sim_options.disturb.band_limited = false;
            %sim_options.disturb.dist_vec = randn(length(sim_options.t),4)*sqrt(pi/dt);
        end
    else
        sim_options.disturb.dist_vec = zeros(length(sim_options.t),4);
    end

    sim_options.disturb.wind_heading_deg = wind_heading_deg;
    sim_options.disturb.wind_mag_fts = wind_mag_fts;
    sim_options.disturb.thermal_speed_fts = thermal_speed_fts;
    
    sim_options.disturb.Atmos_BL = Atmos_BL;
    sim_options.disturb.Atmos_BL_pwr = Atmos_BL_pwr;
    sim_options.disturb.wind_alt_ref = wind_alt_ref;
    sim_options.disturb.MIL_1797_Length_Scale = MIL_1797_Length_Scale;

    %kt_to_fts = 1.688; 
    if wind_heading_deg <= 180 && wind_heading_deg >= 0
        if Atmos_BL == false
            V_w = [-cos((wind_heading_deg*pi/180))*wind_mag_fts;
                   -sin((wind_heading_deg*pi/180))*wind_mag_fts;
                   -thermal_speed_fts];
        else
            V_w = [];
        end
    elseif wind_heading_deg > 180 && wind_heading_deg <= 360
        if Atmos_BL == false
            V_w = [-cos(wind_heading_deg*pi/180)*wind_mag_fts;
                    -sin(pi - wind_heading_deg*pi/180)*wind_mag_fts
                    -thermal_speed_fts];
        else
            V_w = [];
        end
    else
        error('Wind heading needs to be between 0 and 360 deg!')
    end
    sim_options.disturb.V_w = V_w;


    %%%%%%%%%%%% GUIDANCE TRAJECTORY %%%%%%%%%%%%%%
    %sim_options.guidance_mat_file = guidance_mat_file; % .mat file with variable yb
    %sim_options.yb = open(guidance_mat_file);

    %%%%%%%%%%%%%%%%% CONSTRAINTS %%%%%%%%%%%%%%%%%
    sim_options.constrain_roll = constrain_roll;
    sim_options.constrain_pitch = constrain_pitch;
    sim_options.constrain_yaw = constrain_yaw;
    
    sim_options.pure_rolling = pure_rolling;
    sim_options.pure_pitching = pure_pitching;
    sim_options.pure_yawing = pure_yawing;

    %%%%%%%%%%%%% EARTH OPTIONS %%%%%%%%%%%%%%%%%%%%%
    sim_options.earth.ellipsoidal_earth = ellipsoidal_earth;
    sim_options.earth.spherical_earth = spherical_earth;
    sim_options.earth.PHI_PSI_H_0 = [Lat_0*pi/180, Long_0*pi/180, -z0];

    %%%%%%%%%%%%% DEPARTURE %%%%%%%%%%%%%%%%%%%%%%%%
    departure_deg.alpha_depart_deg = alpha_depart_deg; % angle of attack
    departure_deg.beta_depart_deg = beta_depart_deg; % true sideslip
    departure_deg.theta_depart_deg = theta_depart_deg; % pitch attitude
    departure_deg.phi_depart_deg = phi_depart_deg; % bank angle

    sim_options.departure_deg = departure_deg;

    %%%%%%%%%%%%% INTEGRATION OPTIONS %%%%%%%%%%%%%%%
    sim_options.time_integration = time_integration;
    %sim_options.int_options = int_options; % only for ode45
    sim_options.plot_real_time = plot_real_time;
    sim_options.display_integration_time = display_integration_time;
    sim_options.disp_alt_warn = disp_alt_warn;
    
    %%%%%%%%%%%%% POST PROCESSING %%%%%%%%%%%%%%%%%%%
    % save data
    %   default: t,x,control_vec,alpha,beta,alpha_dot,beta_dot,phi_theta_psi
    sim_options.save.atmos = save_atmos;
    sim_options.save.xdot = save_xdot;
    sim_options.save.sense = sense_model;
    sim_options.save.forces = save_forces;
    sim_options.save.Mach = save_Mach;
    sim_options.save.Re = save_Re;
    sim_options.save.grav = save_grav;
    sim_options.save.load = save_load;
    sim_options.save.coefs = save_coefs;
    sim_options.save.prop_forces = save_prop_forces;

    % Plots
    sim_options.plot.trajectory_3d = trajectory_3d_plot;
    sim_options.plot.lat_long = lat_long_plot;
    sim_options.plot.state_vec = state_vec_plot;
    sim_options.plot.mach_time = mach_time_plot;
    sim_options.plot.Reynolds_time = Reynolds_time_plot;
    sim_options.plot.flight_path_angle = flight_path_angle_plot;
    sim_options.plot.aero_angle = aero_angle_plot;
    sim_options.plot.attitude = attitude_plot;
    sim_options.plot.load_factor = load_factor_plot;
    sim_options.plot.controls_input = controls_input_plot;
    sim_options.plot.accel = accel_plot;
    sim_options.plot.pressure = pressure_plot;
    sim_options.plot.temperature = temperature_plot;
    sim_options.plot.rpm = rpm_plot;
    sim_options.plot.airspeed = airspeed_plot;
    sim_options.plot.altitude = altitude_plot;

    sim_options.plot.attitude_movie = attitude_movie_plot;
    
    % Attitude Movie Options
    sim_options.plot.model_info_file = model_info_file;
    sim_options.plot.frame_sample_time = frame_sample_time;
    sim_options.plot.speedx = speedx; 
    sim_options.plot.isave_movie = isave_movie;
    sim_options.plot.movie_file_name = movie_file_name;
end