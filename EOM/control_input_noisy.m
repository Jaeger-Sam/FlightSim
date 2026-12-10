% This function retuns a vector of control inputs given the simulation time,
%  state vector, saturation limits, and input type. Currently, there are
%  four types of inputs: autonomous (zeros), step, predfined time history,
%  feedback control law as a function of altitude, velocity, and attitude 
%  multiplied by a gain matrix K. Currently this is implemented as a PID
%  altitude holder, PI veloicty holder, PD bank and yaw holder. If altitude
%  error is above a threshold, control law changes into a altitude rate
%  controller.
%
% u = control_input_noisy(t,x,z,u_m1,dt,aircraft)
%
% INPUTS:
%   t: simulation time
%   x: state vector
%   z: noisy sensor vector
%   u_m1: control vector at previous timestep
%   dt: bandwidth of controller
%   aircraft: data structure with the following inputs
%       .feedback -> 3
%           .C: matrix mapping state vector to sensor output
%           .K: gain matrix with size of 5 by 9 for integral control or 5
%               by 7.  
%           .yref: reference / command signal with the following entries
%               [href; href_dot; int(h-href); Vref; int(V-Vref); phi;... 
%               phi_dot; psi; psi_dot] 
%           .ustat: static control input vector
%           .int_control: true / false to use integral states in the
%               altitude and velocity controllers
%           .t_switch: time to switch the reference command
%           .e_h_max: maximum altitude error for PID altitude & PI velocity
%               control, will switch to a climing / descending controller
%               if above this limit
%
% OUTPUTS:
%   u: vector of control inputs
%       u(1): delta_T
%       u(2): delta_e
%       u(3): delta_a
%       u(4): delta_r
%       u(5): delta_f
%
% Sam Jaeger
% jaege246@umn.edu
% 1/3/2024
%   Revised 1/23/2024
%   Revised 3/15/2024
%   Revised 9/21/2025
%   Revised 12/31/2025: added PID altitude, PI velocity, time varing
%       command signal, climbing/descending controller swtiching

function u = control_input_noisy(t,x,z,u_m1,dt,aircraft)
    
    K = aircraft.control.feedback.K;
    yref = aircraft.control.feedback.yref;
    ustat = aircraft.control.feedback.ustat;


    % PID altitude & PD bank controller & PD yaw controller & PI velocity controller
    phi_theta_psi = z(7:9);
    phi = phi_theta_psi(1); theta = phi_theta_psi(2); psi = phi_theta_psi(3);
    if abs(abs(theta*180/pi ) - 90) <= 0.5
        warning('Pitch attitude approaching +- 90 deg')
        theta = sign(theta)*89.5*pi/180;
    end
    phi_dot = [1, sin(phi)*sin(theta)/cos(theta), cos(phi)*sin(theta)/cos(theta)]*z(4:6);
    %h_dot = [sin(theta), -cos(theta)*sin(phi), -cos(theta)*cos(phi)]*x(1:3);
    h_dot = -z(25);
    psi_dot = [sin(phi)/cos(theta), cos(phi)/cos(theta)]*z(5:6);
    %V = norm(x(1:3));
    V = calibrated_airspeed(z(11),aircraft.sense.lam_Dp, aircraft.sense.b_Dp);

    if aircraft.control.feedback.int_control == true
        if aircraft.propulsion.prop_dynamics == true
            i_h_error = 17;
            i_V_error = 18;
        else
            i_h_error = 16;
            i_V_error = 17;
        end
        y = [z(22); h_dot; x(i_h_error); V; x(i_V_error); phi; phi_dot; psi; psi_dot];
        %y = [z(22); h_dot; 0; V; 0; phi; phi_dot; psi; psi_dot];

    else
        y = [z(22); h_dot; V; phi; phi_dot; psi; psi_dot];
    end
    
    % switch between reference conditions
    for mm =1:length(yref(1,:))
        if t >= aircraft.control.feedback.t_switch(mm) 
            Dy = y - yref(:,mm);
        end
    end

    if abs(Dy(1)) >= aircraft.control.feedback.e_h_max % if error altitude is greater than threshold
        % fixed altitude reference rate
        if Dy(1) >= 0 % positive error (above target altitude)
            Dy(2) = y(2) + aircraft.control.feedback.hdot_ref;
            u = K(:,:,3)*Dy + ustat;
        else % negative error (below target altitude)
            Dy(2) = y(2) - aircraft.control.feedback.hdot_ref;
            u = K(:,:,2)*Dy + ustat;
        end
        
    else
        u = K(:,:,1)*Dy + ustat;
    end


    % Control Saturation Limits
    for ii=1:length(u)
        if u(ii) > aircraft.control.max_deflect(ii,1)
            u(ii) = aircraft.control.max_deflect(ii,1);
        elseif u(ii) < aircraft.control.max_deflect(ii,2)
            u(ii) = aircraft.control.max_deflect(ii,2);
        end
        
        % maximum rate 
        du = (u(ii) - u_m1(ii))/dt;
        if abs(du) > aircraft.control.max_deflect_rate(ii)
            u(ii) = sign(du)*dt*aircraft.control.max_deflect_rate(ii) + u_m1(ii);
        end
    end
end