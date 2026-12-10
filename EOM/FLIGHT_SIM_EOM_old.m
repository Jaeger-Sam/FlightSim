% Gives derivative of state given the current state x, control vector u and 
% disturbance vector w. Formulation has alpha_dot, beta_dot as an input.
% Also needs data structure of aircraft, sim_options
%
% x_dot = FLIGHT_SIM_EOM(t, x, control_vec, distrub_vec, alphabeta_dot, aircraft, sim_options)
%
% Flat Earth quaternion state space EOM. See Phillips Mechanics of Flight
% Sections 11.11, 11.8.  There are different constraint EOMs. Additionally,
% see Chapters 1 & 2 in Stevens & Lewis Flight Control and Simulation.
% 
% Everything must be in US units (ft-lb-s).
%
% INPUTS:
%   t: time
%   x: state vector
%       x(1) = u
%       x(2) = v
%       x(3) = w
%       x(4) = p
%       x(5) = q
%       x(6) = r
%       x(7) = x_f (north)
%       x(8) = y_f (east)
%       x(9) = z_f (down)
%       x(10) = e_0
%       x(11) = e_x
%       x(12) = e_y
%       x(13) = e_z
%       x(14) = PHI (latitude)
%       x(15) = PSI (longitude)
%       x(16) = n (rev/s) (ONLY FOR PROP DYNAMICS)
%       x(17) = int(h-h_ref) (ONLY FOR INTEGRAL ALTITUDE CONTROL)
%       x(18) = int(V-V_ref) (ONLY FOR INTEGRAL VELOCITY CONTROL)
%       x(19) = du1 (ONLY FOR GUSTS)
%       x(20) = dv1 (ONLY FOR GUSTS)
%       x(21) = dv2 (ONLY FOR GUSTS)
%       x(22) = dw1 (ONLY FOR GUSTS)
%       x(23) = dw2 (ONLY FOR GUSTS)
%       x(24) = dp1 (ONLY FOR GUSTS)
%       x(25) = dq1 (ONLY FOR GUSTS)
%       x(26) = dr1 (ONLY FOR GUSTS)
%   u: control_vec
%       u(1): delta_T
%       u(2): delta_e
%       u(3): delta_a
%       u(4): delta_r
%       u(5): delta_f
%   disturb_vec:
%       disturb_vec(1): delta_u noise in x
%       disturb_vec(2): delta_v noise in y
%       disturb_vec(3): delta_w noise in z
%       disturb_vec(4): delta_p noise in roll
%   alphabeta_dot: vector of alpha_dot and beta_dot
%   aircraft: data structure of aircraft
%   sim_options: data structure of simulation options
%
% OUTPUTS:
%   x_dot: vector of derivative of state space
%       
% Sam Jaeger
% jaege246@umn.edu
% 2/18/2024
%   Revised: 3/6/2024
%   Revised: 11/3/2024
%       Added WGS84 gravity model, Coriolis accel
%   Revised: 9/21/2025
%       Added disturbances, alpha_dot/beta_dot as inputs
%   Revised: 10/5/2025
%       Added Dryden turbulence model
%   Revised: 12/31/2025
%       Added propeller dynamics, integral altitude and velocity controller
%       states
%   Revised: 1/16/2026
%       Added lat-long dynamics

function [x_dot, x_gust] = FLIGHT_SIM_EOM(t, x, control_vec, disturb_vec, alphabeta_dot, aircraft, sim_options)

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% define variables for ease of use
    
    if sim_options.disturb.gusts == true
        [gust_dot, x_gust] = Dryden_Turb(x,disturb_vec,aircraft,sim_options);

        % V = norm(x(1:3)); % total velocity
        % % disturbances -> Dryden Turbulence Model
        % Wu = disturb_vec(1);
        % Wv = disturb_vec(2);
        % Ww = disturb_vec(3);
        % Wp = disturb_vec(4);
        % 
        % 
        % Lfa = 1750; % length scale of atmosphere (ft)
        % if -x(9) < 1000 %-x(9) < Lfa % within the planetary boundary layer
        %     % Lu = (Lfa^(2/3))*((-x(9))^(1/3));
        %     % Lv = Lu;
        %     % Lw = -x(9);
        % 
        %     Lu = (-x(9))/(0.177 + 0.000823*(-x(9)))^(1.2);
        %     Lv = Lu/2;
        %     Lw = (-x(9))/2;
        % 
        %     sig_u = sim_options.disturb.sig_turb/(0.177 + 0.000823*(-x(9)))^(0.4);
        %     sig_v = sig_u;
        %     sig_w = sim_options.disturb.sig_turb;
        % else
        %     Lu = Lfa;
        %     Lv = Lfa;
        %     Lw = Lfa;
        % 
        %     sig_u = sim_options.disturb.sig_turb;
        %     sig_v = sim_options.disturb.sig_turb;
        %     sig_w = sim_options.disturb.sig_turb;
        % end
        % 
        % u1 = x(end-7);
        % v1 = x(end-6);
        % v2 = x(end-5);
        % w1 = x(end-4);
        % w2 = x(end-3);
        % p1 = x(end-2);
        % q1 = x(end-1);
        % r1 = x(end);
        % 
        % % u1dot
        % gust_dot(1) = (-V/Lu)*u1 + Wu;
        % 
        % % v1,v2 dot
        % gust_dot(2) = v2;
        % gust_dot(3) = (-(V/Lv)^2)*v1 + (-2*V/Lv)*v2 + Wv;
        % 
        % % w1,w2 dot
        % gust_dot(4) = w2;
        % gust_dot(5) = (-(V/Lw)^2)*w1 + (-2*V/Lw)*w2 + Ww;
        % 
        % % p1 dot
        % gust_dot(6) = -pi*V/4/aircraft.geom.b_w*p1 + Wp;
        % 
        % du = sqrt(2*V/pi/Lu)*sig_u*u1;
        % dv = sqrt(3*V/pi/Lv)*sig_v*[V/sqrt(3)/Lv, 1]*[v1; v2];
        % dw = sqrt(4*V/pi/Lw)*sig_w*[V/sqrt(3)/Lw, 1]*[w1; w2];
        % dp = ((pi/4/aircraft.geom.b_w)^(7/6))*sqrt(4*V/5)/(Lw^(1/3))*sig_w*p1;
        % dq = q1;
        % dr = r1;
        % 
        % % qdot,rdot
        % gust_dot(7) = -pi*V/4/aircraft.geom.b_w*q1 + pi/4/aircraft.geom.b_w*dw;
        % gust_dot(8) = -pi*V/3/aircraft.geom.b_w*r1 + pi/3/aircraft.geom.b_w*dv;

    else
        % du = 0;
        % dv = 0;
        % dw = 0;
        % dp = 0;
        % dq = 0;
        % dr = 0;
        x_gust = zeros(6,1);
    end

    u = x(1);% + x_gust(1);
    v = x(2);% + x_gust(2);
    w = x(3);% ;+ x_gust(3);
    
    p = x(4);% + x_gust(4);
    q = x(5);% + x_gust(5);
    r = x(6);% + x_gust(6);
    
    z_f = x(9);
    if -z_f <= 0 % altitude logic
        warning('Below ground!')
        z_f = 0;
    elseif -z_f >= 3.28084e6
        warning('Out of atmosphere!')
        z_f = 3.2808e6;
    end
    
    E = [x(10);x(11);x(12);x(13)]; % vector of quaterions
    E = E/(norm(E)); % renomalize for drift error, should have length 1.
    e_0 = E(1);
    e_x = E(2);
    e_y = E(3);
    e_z = E(4);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%% Aircraft & Enviroment Properties %%%%
    mass = aircraft.mass; % Aircraft Mass
    g0 = 32.17404855643; % at sea level ft/s^2
    if sim_options.disturb.Atmos_BL == true
        U_wind = sim_options.disturb.wind_mag_fts*(-z_f/sim_options.disturb.wind_alt_ref)^sim_options.disturb.Atmos_BL_pwr;
        if sim_options.disturb.wind_heading_deg <= 180 && sim_options.disturb.wind_heading_deg >= 0
            V_w = [-cos((sim_options.disturb.wind_heading_deg*pi/180))*U_wind;
                   -sin((sim_options.disturb.wind_heading_deg*pi/180))*U_wind;
                   -sim_options.disturb.thermal_speed_fts];
        else
            V_w = [-cos(sim_options.disturb.wind_heading_deg*pi/180)*U_wind;
                   -sin(pi - sim_options.disturb.wind_heading_deg*pi/180)*U_wind
                   -sim_options.disturb.thermal_speed_fts];
        end
    else
        V_w = sim_options.disturb.V_w; % Wind in earth fixed coords
    end

    if sim_options.WGS84_gravity == true
        % Acceleration due to gravity (and centripedal accel)
        g = grav_WGS84(-z_f, sim_options.earth.PHI_PSI_H_0(1)*180/pi,'US'); 
        omega_E = 7.2921150e-5; %rad/s sidereal rate of rotation of Earth
        % rotation of Earth in North-East-Down Earth CS
        omega_E = [cos(sim_options.earth.PHI_PSI_H_0(1)); 0; -sin(sim_options.earth.PHI_PSI_H_0(1))]*omega_E;
    else
        if -z_f <= sim_options.const_grav_alt % don't use variable gravity below threshold
            g = g0;
        else
            g = grav(-z_f);
        end
    end

    % Atmospheric density
    if -z_f <= sim_options.const_dens_alt
        rho = 0.0023770; % in slugs/ft^3
    elseif -z_f <= 60000 % use McCormick function below 60,000'
        rho = ATMOS(-z_f,'US');
    else
        rho = ATMOS_1976(-z_f,'US',0);
    end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%% Forces from Aerodynamics & Propulsion %%%%%
    [F_b, M_b] = AeroForces(x, rho, alphabeta_dot, control_vec, aircraft);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%% !Derivatives! %%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    if sim_options.constrain_roll == true
        p=0;
        omega = [p; q; r]; % rotation rate

        % In inertial (flat earth fixed) reference frame!
        DCM_uvw = [ (e_x^2 + e_0^2 - e_y^2 - e_z^2), 2*(e_x*e_y - e_z*e_0),           2*(e_x*e_z + e_y*e_0);
                    2*(e_x*e_y + e_z*e_0),           (e_y^2 + e_0^2 - e_x^2 - e_z^2), 2*(e_y*e_z - e_x*e_0);
                    2*(e_x*e_z - e_y*e_0),            2*(e_y*e_z + e_x*e_0),        (e_z^2 + e_0^2 - e_x^2 - e_y^2)];
        
        % ground track velocity
        xyz_dot = DCM_uvw*[u;v;w] + V_w; % 11.11.3
        if sim_options.WGS84_gravity == true
            cor_accel = - 2*cross(omega_E,xyz_dot);
            uvw_dot = g0/mass.W*F_b + DCM_uvw*g + [((r*v)-(q*w)); (-(r*u)); ((q*u))] + cor_accel;
        else
        % Eq 11.11.1
            uvw_dot = g0/mass.W*F_b + g*[2*((e_x*e_z) - (e_y*e_0)); 2*((e_y*e_z) + (e_x*e_0)); (e_z^2 + e_0^2 - e_x^2 - e_y^2)] + [((r*v)-(q*w)); (-(r*u)); ((q*u))];
        end
        
        % Euler's full equations {omega} x [I]*{omega}
        euler_terms(1) = 0;
        euler_terms(2) = (mass.Inertia(3,3) - mass.Inertia(1,1))*p*r + mass.Inertia(1,3)*(r^2 - p^2) + mass.Inertia(1,2)*q*r - mass.Inertia(2,3)*p*q;
        euler_terms(3) = (mass.Inertia(1,1) - mass.Inertia(2,2))*p*q + mass.Inertia(1,2)*(p^2 - q^2) + mass.Inertia(2,3)*p*r - mass.Inertia(1,3)*q*r;
        
        omega_dot = mass.inv_Inertia*(mass.gyro*omega + euler_terms' + M_b); % Eq 11.11.2
        omega_dot(1) = 0;

        % DCM formulation seems to be slightly faster. Too many function calls?
        % xyz_dot = body_to_earth(E,[u,v,w])' + V_w; % Try Eq 11.6.8 for computational speed

        % Eq. 11.11.4
        E_dot = 0.5*[-e_x, -e_y, -e_z; e_0, -e_z, e_y; e_z, e_0, -e_x; -e_y, e_x, e_0]*omega;

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    elseif sim_options.constrain_pitch == true
        q=0;
        omega = [p; q; r]; % rotation rate
    
        % Flat Earth to body
        %   In inertial (flat earth fixed) reference frame!
        DCM_uvw = [ (e_x^2 + e_0^2 - e_y^2 - e_z^2), 2*(e_x*e_y - e_z*e_0),           2*(e_x*e_z + e_y*e_0);
                    2*(e_x*e_y + e_z*e_0),           (e_y^2 + e_0^2 - e_x^2 - e_z^2), 2*(e_y*e_z - e_x*e_0);
                    2*(e_x*e_z - e_y*e_0),            2*(e_y*e_z + e_x*e_0),        (e_z^2 + e_0^2 - e_x^2 - e_y^2)];
    
        % ground track velocity
        xyz_dot = DCM_uvw*[u;v;w] + V_w; % 11.11.3

        if sim_options.WGS84_gravity == true
            cor_accel = - 2*cross(omega_E,xyz_dot);
            uvw_dot = g0/mass.W*F_b + DCM_uvw*g + [((r*v)); ((p*w)-(r*u)); (-(p*v))] + cor_accel;
        else
        % Eq 11.11.1
            uvw_dot = g0/mass.W*F_b + g*[2*((e_x*e_z) - (e_y*e_0)); 2*((e_y*e_z) + (e_x*e_0)); (e_z^2 + e_0^2 - e_x^2 - e_y^2)] + [((r*v)); ((p*w)-(r*u)); (-(p*v))];
        end

        % Euler's full equations {omega} x [I]*{omega}
        euler_terms(1) = mass.Inertia(2,3)*( - r^2) - mass.Inertia(1,2)*p*r;
        euler_terms(2) = 0;
        euler_terms(3) = mass.Inertia(1,2)*(p^2) + mass.Inertia(2,3)*p*r;
        
        omega_dot = mass.inv_Inertia*(mass.gyro*omega + euler_terms' + M_b); % Eq 11.11.2
        omega_dot(2) = 0;
        
        % DCM formulation seems to be slightly faster. Too many function calls?
        % xyz_dot = body_to_earth(E,[u,v,w])' + V_w; % Try Eq 11.6.8 for computational speed

        % Eq. 11.11.4
        E_dot = 0.5*[-e_x, -e_y, -e_z; e_0, -e_z, e_y; e_z, e_0, -e_x; -e_y, e_x, e_0]*omega;

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    elseif sim_options.constrain_yaw == true
        r=0;
        omega = [p; q; r]; % rotation rate

        % Flat Earth to body
        %   In inertial (flat earth fixed) reference frame!
        DCM_uvw = [ (e_x^2 + e_0^2 - e_y^2 - e_z^2), 2*(e_x*e_y - e_z*e_0),           2*(e_x*e_z + e_y*e_0);
                    2*(e_x*e_y + e_z*e_0),           (e_y^2 + e_0^2 - e_x^2 - e_z^2), 2*(e_y*e_z - e_x*e_0);
                    2*(e_x*e_z - e_y*e_0),            2*(e_y*e_z + e_x*e_0),        (e_z^2 + e_0^2 - e_x^2 - e_y^2)];

        % ground track velocity
        xyz_dot = DCM_uvw*[u;v;w] + V_w; % 11.11.3
        
        if sim_options.WGS84_gravity == true
            cor_accel = - 2*cross(omega_E,xyz_dot);
            uvw_dot = g0/mass.W*F_b + DCM_uvw*g + [(-(q*w)); ((p*w)); ((q*u)-(p*v))] + cor_accel;
        else
        % Eq 11.11.1
            uvw_dot = g0/mass.W*F_b + g*[2*((e_x*e_z) - (e_y*e_0)); 2*((e_y*e_z) + (e_x*e_0)); (e_z^2 + e_0^2 - e_x^2 - e_y^2)] + [(-(q*w)); ((p*w)); ((q*u)-(p*v))];
        end

        % Euler's full equations {omega} x [I]*{omega}
        euler_terms(1) = mass.Inertia(2,3)*(q^2) + mass.Inertia(1,3)*p*q;
        euler_terms(2) = mass.Inertia(1,3)*(-p^2) - mass.Inertia(2,3)*p*q;
        euler_terms(3) = 0;
        
        omega_dot = mass.inv_Inertia*(mass.gyro*omega + euler_terms' + M_b); % Eq 11.11.2
        omega_dot(3) = 0;

        % DCM formulation seems to be slightly faster. Too many function calls?
        % xyz_dot = body_to_earth(E,[u,v,w])' + V_w; % Try Eq 11.6.8 for computational speed

        % Eq. 11.11.4
        E_dot = 0.5*[-e_x, -e_y, -e_z; e_0, -e_z, e_y; e_z, e_0, -e_x; -e_y, e_x, e_0]*omega;

        
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    elseif sim_options.pure_rolling == true
        q=0;
        r=0;
        omega = [p; q; r]; % rotation rate
        %e_y=0; e_z=0; E = [e_0;e_x;e_y;e_z];

        % flat Earth to body
        % In inertial (flat earth fixed) reference frame!
        DCM_uvw = [ (e_x^2 + e_0^2),              0,                0;
                    0,              (e_0^2 - e_x^2),     2*(-e_x*e_0);
                    0,                 2*( e_x*e_0), (e_0^2 - e_x^2)];

        % ground track velocity
        xyz_dot = DCM_uvw*[u;v;w] + V_w; % 11.11.3
        if sim_options.WGS84_gravity == true
            cor_accel = - 2*cross(omega_E,xyz_dot);
            uvw_dot = g0/mass.W*F_b + DCM_uvw*g + [0; ((p*w)); (-(p*v))] + [0; cor_accel(2); cor_accel(3)];
        else
        % Eq 11.11.1
            uvw_dot = g0/mass.W*F_b + g*[0; 2*( (e_x*e_0)); ( e_0^2 - e_x^2 )] + [0; ((p*w)); (-(p*v))];
        end
        
        % Euler's equations - constraints for 2 rotations makes everything zero
        euler_terms = [0,0,0];
        omega_dot = mass.inv_Inertia*(mass.gyro*omega + euler_terms' + M_b); % Eq 11.11.2
        omega_dot(2)=0;
        omega_dot(3)=0;

        % DCM formulation seems to be slightly faster. Too many function calls?
        % xyz_dot = body_to_earth(E,[u,v,w])' + V_w; % Try Eq 11.6.8 for computational speed
        
        % Eq. 11.11.4
        E_dot = 0.5*[-e_x, 0, 0; e_0, 0, 0; 0, e_0, -e_x; 0, e_x, e_0]*omega;
    
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    elseif sim_options.pure_pitching == true
        p=0;
        r=0;
        omega = [p; q; r]; % rotation rate
        %e_x=0; e_z=0; E = [e_0;e_x;e_y;e_z];

        % flat Earth to body
        %   In inertial (flat earth fixed) reference frame!
        DCM_uvw = [ (e_0^2 - e_y^2), 0,           2*( e_y*e_0);
                    0,           (e_y^2 + e_0^2), 0;
                    2*( - e_y*e_0),            0,        ( e_0^2 - e_y^2)];

        % ground velocity
        xyz_dot = DCM_uvw*[u;v;w] + V_w; % 11.11.3

        if sim_options.WGS84_gravity == true
            cor_accel = - 2*cross(omega_E,xyz_dot);
            uvw_dot = g0/mass.W*F_b + DCM_uvw*g + [(-(q*w)); 0; ((q*u))] + [cor_accel(1); 0; cor_accel(3)];
        else
        % Eq 11.11.1
            uvw_dot = g0/mass.W*F_b + g*[2*(- (e_y*e_0)); 0; ( e_0^2 - e_y^2)] + [(-(q*w)); 0; ((q*u))];
        end
        
        % Euler's equations - constraints for 2 rotations makes everything zero
        euler_terms = [0,0,0];
        omega_dot = mass.inv_Inertia*(mass.gyro*omega + euler_terms' + M_b); % Eq 11.11.2
        omega_dot(1)=0;
        omega_dot(3)=0;

        % DCM formulation seems to be slightly faster. Too many function calls?
        % xyz_dot = body_to_earth(E,[u,v,w])' + V_w; % Try Eq 11.6.8 for computational speed
        
        % Eq. 11.11.4
        E_dot = 0.5*[0, -e_y, 0; e_0, 0, e_y; 0, e_0, 0; -e_y, 0, e_0]*omega;
    
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    elseif sim_options.pure_yawing == true
        p=0;
        q=0;
        omega = [p; q; r]; % rotation rate
        %e_x=0; e_y=0; E = [e_0;e_x;e_y;e_z];

        % flat Earth to body
        %   In inertial (flat earth fixed) reference frame!
        DCM_uvw = [ (e_0^2 - e_z^2), 2*( - e_z*e_0),           0;
                    2*( e_z*e_0),           ( e_0^2 - e_z^2),  0;
                    0,            0,        (e_z^2 + e_0^2)];
    
        % ground track velocity 
        xyz_dot = DCM_uvw*[u;v;w] + V_w; % 11.11.3

        if sim_options.WGS84_gravity == true
            cor_accel = - 2*cross(omega_E,xyz_dot);
            uvw_dot = g0/mass.W*F_b + DCM_uvw*g + [((r*v)); (-(r*u)); 0] + [cor_accel(1); cor_accel(2); 0];
        else
        % Eq 11.11.1
            uvw_dot = g0/mass.W*F_b + g*[0; 0; (e_z^2 + e_0^2)] + [((r*v)); (-(r*u)); 0];
        end
        
        % Euler's equations - constraints for 2 rotations makes everything zero
        euler_terms = [0,0,0];
        omega_dot = mass.inv_Inertia*(mass.gyro*omega + euler_terms' + M_b); % Eq 11.11.2
        omega_dot(1)=0;
        omega_dot(2)=0;

        % DCM formulation seems to be slightly faster. Too many function calls?
        % xyz_dot = body_to_earth(E,[u,v,w])' + V_w; % Try Eq 11.6.8 for computational speed
        
        % Eq. 11.11.4
        E_dot = 0.5*[0, 0, -e_z; e_0, -e_z, 0; e_z, e_0, 0; 0, 0, e_0]*omega;
%%%%%%%%%%%%%%%%%%%%%%%%%
    else % unconstrained
        omega = [p; q; r]; % rotation rate

        % flat Earth to body fixed, (11.5.8) (11.7.1)
        %   In inertial (flat earth fixed) reference frame!
        DCM_uvw = [ (e_x^2 + e_0^2 - e_y^2 - e_z^2), 2*(e_x*e_y - e_z*e_0),           2*(e_x*e_z + e_y*e_0);
                    2*(e_x*e_y + e_z*e_0),           (e_y^2 + e_0^2 - e_x^2 - e_z^2), 2*(e_y*e_z - e_x*e_0);
                    2*(e_x*e_z - e_y*e_0),            2*(e_y*e_z + e_x*e_0),        (e_z^2 + e_0^2 - e_x^2 - e_y^2)];

        % ground track velocity 
        xyz_dot = DCM_uvw*[u;v;w] + V_w; % 11.11.3

        % DCM formulation seems to be slightly faster. Too many function calls?
        % xyz_dot = body_to_earth(E,[u,v,w])' + V_w; % Try Eq 11.6.8 for computational speed

        if sim_options.WGS84_gravity == true
            uvw_dot = g0/mass.W*F_b + DCM_uvw'*g + [((r*v)-(q*w)); ((p*w)-(r*u)); ((q*u)-(p*v))] - 2*cross(omega_E,xyz_dot);
        else
        % Eq 11.11.1
            %uvw_dot = g0/mass.W*F_b + g*[2*((e_x*e_z) - (e_y*e_0)); 2*((e_y*e_z) + (e_x*e_0)); (e_z^2 + e_0^2 - e_x^2 - e_y^2)] + [((r*v)-(q*w)); ((p*w)-(r*u)); ((q*u)-(p*v))];
            uvw_dot = g0/mass.W*F_b + DCM_uvw'*[0;0;g] + [((r*v)-(q*w)); ((p*w)-(r*u)); ((q*u)-(p*v))];
        end
        
        % Euler's full equations {omega} x [I]*{omega}
        euler_terms(1) = (mass.Inertia(2,2) - mass.Inertia(3,3))*q*r + mass.Inertia(2,3)*(q^2 - r^2) + mass.Inertia(1,3)*p*q - mass.Inertia(1,2)*p*r;
        euler_terms(2) = (mass.Inertia(3,3) - mass.Inertia(1,1))*p*r + mass.Inertia(1,3)*(r^2 - p^2) + mass.Inertia(1,2)*q*r - mass.Inertia(2,3)*p*q;
        euler_terms(3) = (mass.Inertia(1,1) - mass.Inertia(2,2))*p*q + mass.Inertia(1,2)*(p^2 - q^2) + mass.Inertia(2,3)*p*r - mass.Inertia(1,3)*q*r;
        
        omega_dot = mass.inv_Inertia*(mass.gyro*omega + euler_terms' + M_b); % Eq 11.11.2
        
        % Eq. 11.11.4
        E_dot = 0.5*[-e_x, -e_y, -e_z; e_0, -e_z, e_y; e_z, e_0, -e_x; -e_y, e_x, e_0]*omega;
    end
    
    % propeller dynamics
    if aircraft.propulsion.prop_dynamics == true
        n = x(16);
        if n<=1 % no negative or zero rpm
            n=1;
        end  
        CP = polyval(aircraft.propulsion.p_CP,norm(x(1:3))/n/aircraft.propulsion.d );
        n_dot = (aircraft.propulsion.P_max*control_vec(1)/n  - CP*rho*(n^2)*(aircraft.propulsion.d^5))*(4*pi^2)/aircraft.propulsion.prop_Ixx;
    end

    % controller dynamics
    if aircraft.control.feedback.int_control == true
        for mm =1:length(aircraft.control.feedback.yref(1,:))
            if t >= aircraft.control.feedback.t_switch(mm) 
                    err_h = (-x(9)) - aircraft.control.feedback.yref(1,mm); %  error between altitude and reference altitude
                    err_V = norm(x(1:3)) - aircraft.control.feedback.yref(4,mm); % error between velocity and reference velocity
            end
        end
        x_dot_control = [err_h; err_V];
    end

    % lat long dynamics
    if sim_options.earth.spherical_earth == true
        PHI_PSI_dot = lat_lon_spherical_EOMS(x(14:15),xyz_dot,-z_f);
    else
        PHI_PSI_dot = lat_lon_ellipsoidal_EOMS(x(14:15),xyz_dot,-z_f);
    end

    % State vector
    if sim_options.disturb.gusts == true && aircraft.control.feedback.int_control == true && aircraft.propulsion.prop_dynamics == true     
        x_dot = [uvw_dot; omega_dot; xyz_dot; E_dot; PHI_PSI_dot; n_dot; x_dot_control; gust_dot;];
    elseif sim_options.disturb.gusts == false && aircraft.control.feedback.int_control == true  && aircraft.propulsion.prop_dynamics == true
        x_dot = [uvw_dot; omega_dot; xyz_dot; E_dot; PHI_PSI_dot; n_dot; x_dot_control];
    elseif sim_options.disturb.gusts == true && aircraft.propulsion.prop_dynamics == true
        x_dot = [uvw_dot; omega_dot; xyz_dot; E_dot; PHI_PSI_dot; n_dot; gust_dot];
    elseif sim_options.disturb.gusts == true && aircraft.control.feedback.int_control == true && aircraft.propulsion.prop_dynamics == false     
        x_dot = [uvw_dot; omega_dot; xyz_dot; E_dot; PHI_PSI_dot; x_dot_control; gust_dot;];
    elseif sim_options.disturb.gusts == false && aircraft.control.feedback.int_control == true  && aircraft.propulsion.prop_dynamics == false
        x_dot = [uvw_dot; omega_dot; xyz_dot; E_dot; PHI_PSI_dot; x_dot_control];
    elseif sim_options.disturb.gusts == true && aircraft.propulsion.prop_dynamics == false
        x_dot = [uvw_dot; omega_dot; xyz_dot; E_dot; PHI_PSI_dot; gust_dot];
    else
        x_dot = [uvw_dot; omega_dot; xyz_dot; E_dot; PHI_PSI_dot];
    end
end