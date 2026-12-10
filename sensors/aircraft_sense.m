% aircraft_sense.fcn computes sensor outputs from a given state and control
% input vectors. This includes an IMU sensor model (accelerometer and
% gyro), attitude, static pressure, differential pressure, alpha-beta, rpm,
% control surface deflections, temperature, latitude, longitude, geometric 
% altitude, and north east down velocities. Error modeling includes adding 
% scale factor, bias, injection of gaussian noise, sensor measurement 
% limits, and sensor resolution errors. Additionally, the accelometer, 
% pitot, alpha, and beta_f readings include rotational effects due to 
% sensor placement on the vehicle.
%
%[y,Dp0,p_T,T_i]= aircraft_sense(x,u,x_dot,phi_theta_psi,axyz,p,T_a,a,sense)
%
% INPUTS:
%   x: state vector
%   u: control input vector
%   x_dot: state vector derivatives
%   phi_theta_psi: vector of Euler angles in rad
%   axyz: vector of acceleration of the cg in ft/s^2
%   p: ambient pressure in lb/ft^2
%   T_a: ambient temperature in R
%   a: ambient speed of sound in ft/s
%   n: propeller rev / s
%   sense: data structure with sensor model properties
%
% OUTPUTS:
%   y: sensor output
%       y(1) = ax (ft/s^2)
%       y(2) = ay (ft/s^2)
%       y(3) = az (ft/s^2)
%       y(4) = p  (rad/s)
%       y(5) = q  (rad/s)
%       y(6) = r  (rad/s)
%       y(7) = phi (rad)
%       y(8) = theta (rad)
%       y(9) = psi (rad)
%       y(10) = p_static  (lb/ft^2)
%       y(11) = delta_p (lb/ft^2)
%       y(12) = alpha (deg)
%       y(13) = beta_f (deg)
%       y(14) = rpm (rev/min)
%       y(15) = delta_e (rad)
%       y(16) = delta_a (rad)
%       y(17) = delta_r (rad)
%       y(18) = delta_f (rad)
%       y(19) = T (temperature)
%       y(20) = PHI (latitude)
%       y(21) = PSI (longitude)
%       y(22) = h (geometric altitude)
%       y(23) = xdot_f (north velocity)
%       y(24) = ydot_f (east velocity)
%       y(25) = zdot_f (down velocity)
%   Dp0: true differential pressure
%   p_T: true total pressure
%   T_i: true indicated temperature (R)
%
% Sam Jaeger
% jaege246@umn.edu
% 12/10/2025
%   Revised 4/8/2026: added temperature sensor

function [y,Dp0,p_T,T_i] = aircraft_sense(x,u,x_dot,phi_theta_psi,axyz,p,T_a,a,n,sense)
       % accelerometer (ft/s^2) -------------------------------------------
        % add in location wrt cg
        accel_xyz(1,1) = axyz(1) - (x(5)^2 + x(6)^2)*sense.xyz_IMU(1)+...
             (x(4)*x(5) - x_dot(6))*sense.xyz_IMU(2)+...
             (x(4)*x(6) + x_dot(5))*sense.xyz_IMU(3);
        
        accel_xyz(2,1) = axyz(2)+ (x(4)*x(5) + x_dot(6))*sense.xyz_IMU(1)-...
            (x(4)^2 + x(6)^2)*sense.xyz_IMU(2)+...
            (x(5)*x(6) - x_dot(4))*sense.xyz_IMU(3);

        accel_xyz(3,1) = axyz(3)+ (x(4)*x(6) - x_dot(5))*sense.xyz_IMU(1)+...
            (x(5)*x(6) + x_dot(4))*sense.xyz_IMU(2)-...
            (x(4)^2 + x(5)^2)*sense.xyz_IMU(3);


        % sensor noise and bias
        accel_xyz = (1 + sense.lam_accel).*accel_xyz + sense.b_accel + diag(sense.sig_accel)*randn(3,1);

        % sensor saturation and resolution
        for ii=1:3 % xyz
            if accel_xyz(ii) > sense.MR_accel(ii) % x dir
                e = sense.MR_accel(ii);
            elseif - accel_xyz(ii) > sense.MR_accel(ii)
                e = -sense.MR_accel(ii);
            else
                e = accel_xyz(ii);
            end
            accel_xyz(ii) = sense.R_accel(ii)*round(e/sense.R_accel(ii));
        end


        % gyro- (rad/s) ---------------------------------------------------
        gyro_xyz = (1 + sense.lam_gyro).*x(4:6) + sense.b_gyro + diag(sense.sig_gyro)*randn(3,1);

        % saturation limits and resolution
        for ii=1:3 % xyz dir     
            if gyro_xyz(ii) > sense.MR_gyro(ii) 
                e = sense.MR_gyro(ii);
            elseif - gyro_xyz(ii) > sense.MR_gyro(ii)
                e = - sense.MR_gyro(ii);
            else
                e = gyro_xyz(ii);
            end
            gyro_xyz(ii) = sense.R_gyro(ii)*round(e/sense.R_gyro(ii));
        end

        % attitude (rad) --------------------------------------------------
        PTP = (1 + sense.lam_phi_theta_psi).*phi_theta_psi + sense.b_phi_theta_psi + diag(sense.sig_phi_theta_psi)*randn(3,1);
                
        % saturation limits and resolution
        for ii=1:3 % xyz dir     
            if PTP(ii) > sense.MR_phi_theta_psi(ii) 
                e = sense.MR_phi_theta_psi(ii);
            elseif - PTP(ii) > sense.MR_phi_theta_psi(ii)
                e = - sense.MR_phi_theta_psi(ii);
            else
                e = PTP(ii);
            end
            PTP(ii) = sense.R_phi_theta_psi(ii)*round(e/sense.R_phi_theta_psi(ii));
        end

        % static pressure (lb/ft^2)----------------------------------------
        p_s = (1 + sense.lam_Ps).*p + sense.b_Ps + sense.sig_Ps*randn(1);

        if p_s > sense.MR_Ps 
            e = sense.MR_Ps;
        elseif - p_s > sense.MR_Ps
            e = - sense.MR_Ps;
        else
            e = p_s;
        end
        p_s = sense.R_Ps*round(e/sense.R_Ps);


        % total pressure (lb/ft^2)-----------------------------------------
        %   in u direction
        u_pitot = x(1) - x(6)*sense.ab_XYZ(2) + x(5)*sense.ab_XYZ(3);
        p_T = p*( 0.2*(u_pitot/a)^2 + 1 )^3.5; % Isentropic Relation, Erb eqn C36

        % differential pressure
        Dp0 = (p_T - p); % true differential pressure
        Dp = (1 + sense.lam_Dp).*Dp0 + sense.b_Dp + sense.sig_Dp*randn(1);

        if Dp > sense.MR_Dp 
            e = sense.MR_Dp;
        elseif - Dp > sense.MR_Dp
            e = - sense.MR_Dp;
        else
            e = Dp;
        end
        Dp = sense.R_Dp*round(e/sense.R_Dp);


        % alpha sense (deg) -----------------------------------------------
        %   add in sensor location
        w_pitot = x(3) - x(5)*sense.ab_XYZ(1) + x(4)*sense.ab_XYZ(2);
        alpha_sen = (1 + sense.lam_alpha).*atan2(w_pitot,u_pitot)*180/pi + sense.b_alpha + sense.sig_alpha*randn(1);

        if alpha_sen > sense.MR_alpha 
            e = sense.MR_alpha;
        elseif - alpha_sen > sense.MR_alpha
            e = - sense.MR_alpha;
        else
            e = alpha_sen;
        end
        alpha_sen = sense.R_alpha*round(e/sense.R_alpha);


        % beta_f sense (deg) ----------------------------------------------
        %   add in sensor location
        v_pitot = x(2) - x(4)*sense.ab_XYZ(3) + x(6)*sense.ab_XYZ(1);
        beta_sen = (1 + sense.lam_beta).*atan2(v_pitot,u_pitot)*180/pi + sense.b_beta + sense.sig_beta*randn(1);

        if beta_sen > sense.MR_beta
            e = sense.MR_beta;
        elseif - alpha_sen > sense.MR_beta
            e = - sense.MR_beta;
        else
            e = beta_sen;
        end
        beta_sen = sense.R_beta*round(e/sense.R_beta);


        % rpm sense--------------------------------------------------------
        rpm_sen = (1 + sense.lam_rpm)*n*60 + sense.b_rpm + sense.sig_rpm*randn(1);

        if rpm_sen > sense.MR_rpm
            e = sense.MR_rpm;
        elseif - rpm_sen > sense.MR_rpm
            e = - sense.MR_rpm;
        else
            e = rpm_sen;
        end
        rpm_sen = sense.R_rpm*round(e/sense.R_rpm);

        % delta sense------------------------------------------------------
        delta_sen = (1 + sense.lam_delta).*u(2:5) + sense.b_delta + (diag(sense.sig_delta)*randn(4,1));
        
        for ii=1:4
            if delta_sen(ii) > sense.MR_delta(ii)
                e = sense.MR_delta(ii);
            elseif - delta_sen(ii) > sense.MR_delta(ii)
                e = - sense.MR_delta(ii);
            else
                e = delta_sen(ii);
            end
            delta_sen(ii) = sense.R_delta(ii)*round(e/sense.R_delta(ii));
        end

        % Lat-Long Sense --------------------------------------------------
        PHI_PSI_H = (1 + sense.lam_PHI_PSI_H).*[x(14:15); -x(9)] + sense.b_PHI_PSI_H + diag(sense.sig_PHI_PSI_H)*randn(3,1);
        
        for ii=1:3
            if PHI_PSI_H(ii) > sense.MR_PHI_PSI_H(ii)
                e = sense.MR_PHI_PSI_H(ii);
            elseif - PHI_PSI_H(ii) > sense.MR_PHI_PSI_H(ii)
                e = - sense.MR_PHI_PSI_H(ii);
            else
                e = PHI_PSI_H(ii);
            end
            PHI_PSI_H(ii) = sense.R_PHI_PSI_H(ii)*round(e/sense.R_PHI_PSI_H(ii));
        end

        % temperature sense -----------------------------------------------
        M = x(1)/a; % Mach number
        T_i = T_a*(1 + 0.2*sense.Kt*M^2); % indicated temperature
        T_sen = (1 + sense.lam_T)*T_i + sense.b_T + randn(1)*sense.sig_T;

        if T_sen > sense.MR_T
            e = aircraft.sense.MR_T;
        elseif - T_sen > sense.MR_T
            e = - sense.MR_T;
        else
            e = T_sen;
        end
        T_sen = sense.R_T*round(e/sense.R_T);
    
        % North-East-Down velocity sensor ---------------------------------
        xyz_dot = (1 + sense.lam_NED_vel).*x_dot(7:9) + sense.b_NED_vel + diag(sense.sig_NED_vel)*randn(3,1);

        for ii=1:3
            if xyz_dot(ii) > sense.MR_NED_vel(ii)
                e = sense.MR_NED_vel(ii);
            elseif - xyz_dot(ii) > sense.MR_NED_vel(ii)
                e = - sense.MR_NED_vel(ii);
            else
                e = xyz_dot(ii);
            end
            xyz_dot(ii) = sense.R_NED_vel(ii)*round(e/sense.R_NED_vel(ii));
        end

        % assemble sensor vector
        y = [accel_xyz; gyro_xyz; PTP; p_s; Dp; alpha_sen; beta_sen; rpm_sen; delta_sen; T_sen; PHI_PSI_H; xyz_dot];
end