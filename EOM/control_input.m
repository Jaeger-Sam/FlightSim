% This function retuns a vector of control inputs given the simulation time,
%  state vector, saturation limits, and input type. Currently, there are
%  four types of inputs: autonomous (zeros), step, predfined time history,
%  feedback control law as a function of altitude, velocity, and attitude 
%  multiplied by a gain matrix K. Currently this is implemented as a PID
%  altitude holder, PI veloicty holder, PD bank and yaw holder. If altitude
%  error is above a threshold, control law changes into a altitude rate
%  controller.
%
% u = control_input(t,x,u_m1,dt,aircraft)
%
% INPUTS:
%   t: simulation time
%   x: state vector
%   u_m1: current control input vector
%   dt: timestep
%   aircraft: data structure with the following inputs
%     .propulsion:
%       .prop_dynamics: true/false if propeller dynamics are included in
%               simulation
%     .control: 
%       .max_deflect: matrix of saturation states (rad). First column is 
%           lower bound, second column is upper bound.
%       .input_type
%           integer between 1 and 3
%       .auto -> 0 (or anything else)
%           u == 0
%       .step -> 1
%           .tstep: time to apply step function
%           .amp0: u static values before step
%           .amp: u step values
%       .thist -> 2
%           .thist: timevector associated with input time history
%           .uhist: input history matirx (column times, row inputs)
%           .ttol: time tolerance for finding input number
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

function u = control_input(t,x,u_m1,dt,aircraft)
    if aircraft.control.input_type == 1 % step
        if t < aircraft.control.step.tstep
            u = aircraft.control.step.amp0; % vector of 
        else % vector of amplitudes to apply step function to
            u = aircraft.control.step.amp;
        end
        
    elseif aircraft.control.input_type == 2 % predefined time history
        tindex = find(abs(t-aircraft.control.thist.thist)<aircraft.control.thist.ttol,1);
        u = aircraft.control.thist.uhist(:,tindex);

    elseif aircraft.control.input_type == 3 % feedback law
        %C = aircraft.control.feedback.C;
        K = aircraft.control.feedback.K;
        yref = aircraft.control.feedback.yref;
        ustat = aircraft.control.feedback.ustat;


        % PID altitude & PD bank controller & PD yaw controller & PI velocity controller
        phi_theta_psi = attitude_from_quats(x(10:13)');
        phi = phi_theta_psi(1); theta = phi_theta_psi(2); psi = phi_theta_psi(3);
        if abs(abs(theta*180/pi ) - 90) <= 0.5
            warning('Pitch attitude approaching +- 90 deg')
            theta = sign(theta)*89.5*pi/180;
        end
        phi_dot = [1, sin(phi)*sin(theta)/cos(theta), cos(phi)*sin(theta)/cos(theta)]*x(4:6);
        h_dot = [sin(theta), -cos(theta)*sin(phi), -cos(theta)*cos(phi)]*x(1:3);
        psi_dot = [sin(phi)/cos(theta), cos(phi)/cos(theta)]*x(5:6);
        V = norm(x(1:3));

        if aircraft.control.feedback.int_control == true
            if aircraft.propulsion.prop_dynamics == true
                i_h_error = 17;
                i_V_error = 18;
            else
                i_h_error = 16;
                i_V_error = 17;
            end
            y = [-x(9); h_dot; x(i_h_error); V; x(i_V_error); phi; phi_dot; psi; psi_dot];

        else
            y = [-x(9); h_dot; V; phi; phi_dot; psi; psi_dot];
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
    elseif aircraft.control.input_type == 4 % lqr control
        K = aircraft.control.lqr.K;
        ustat = aircraft.control.lqr.ustat;
        xref = aircraft.control.lqr.xref;
        Dy = x([1:6]) - xref([1:6]);
        u = - K*Dy + ustat(1:4);
        u = [u;0];

    else 
        u = zeros(5,1); % no input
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