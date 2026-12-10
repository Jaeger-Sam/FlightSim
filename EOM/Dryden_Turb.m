% Dryden_Turb.fcn computes the Dryden turblence spectra dynamics as well as
% the outputs for the current time.
%
% [xdot_g, x_g] = Dryden_Turb(x,disturb_vec,aircraft,sim_options)
%
% INPUTS:
%   x: aircraft state vector
%   disturb_vec: 4x1 vector of Gaussian noise for the current time
%   aircraft: data structure of aircraft properties
%   sim_options: simulation options
%
% OUTPUTS:
%   xdot_g: 8x1 vector of Dryden spectra dynamics
%   x_g: 6x1 vector of gust
%
% Sam Jaeger
% jaege246@umn.edu
% 4/9/2026
%   revised: 5/28/2026, changed to observable canonical form

function [xdot_g, x_g] = Dryden_Turb(x,disturb_vec,aircraft,sim_options)
    V = norm(x(1:3));
    CCF = false;
    OCF = true;
    
    %Lfa = 1750; % length scale of atmosphere (ft)
    if -x(9) < 1000  && sim_options.disturb.MIL_1797_Length_Scale == true  % within the planetary boundary layer
        Lu = (-x(9))/(0.177 + 0.000823*(-x(9)))^(1.2);
        Lv = Lu/2;
        Lw = (-x(9))/2;

        sig_u = sim_options.disturb.sig_turb/(0.177 + 0.000823*(-x(9)))^(0.4);
        sig_v = sig_u;
        sig_w = sim_options.disturb.sig_turb;

    elseif -x(9) < 1750 && sim_options.disturb.MIL_1797_Length_Scale == false
        Lu = (1750^(2/3))*((-x(9))^(1/3));
        Lv = Lu;
        Lw = -x(9);

        sig_u = sim_options.disturb.sig_turb;
        sig_v = sig_u;
        sig_w = sig_u*((-x(9))/1750)^(1/3);
        
    else
        Lu = 1750;
        Lv = 1750;
        Lw = 1750;

        sig_u = sim_options.disturb.sig_turb;
        sig_v = sim_options.disturb.sig_turb;
        sig_w = sim_options.disturb.sig_turb;
    end

    if OCF == true %observable canonical form
        ug = x(end-7);
        vg = x(end-6);
        vg1 = x(end-5);
        wg = x(end-4);
        wg1 = x(end-3);
        pg = x(end-2);
        qg = x(end-1);
        rg = x(end);

        ug_dot = -V/Lu*ug + sig_u*sqrt(2*V/pi/Lu)*disturb_vec(1);

        vg_dot = [-2*V/Lv, 1; -(V/Lv)^2, 0]*[vg; vg1] + [sqrt(3*V/pi/Lv); ((V/Lv)^(3/2))/sqrt(pi)]*sig_v*disturb_vec(2);
        
        wg_dot = [-2*V/Lw, 1; -(V/Lw)^2, 0]*[wg; wg1] + [sqrt(3*V/pi/Lw); ((V/Lw)^(3/2))/sqrt(pi)]*sig_w*disturb_vec(3);

        pg_dot = -(pi*V/4/aircraft.geom.b_w)*pg + ((pi/4/aircraft.geom.b_w)^(7/6))*sqrt(4*V/5)/(Lw^(1/3))*sig_w*disturb_vec(4);

        qg_dot = -pi*V/4/aircraft.geom.b_w*qg + pi/4/aircraft.geom.b_w*wg_dot(1);

        rg_dot = - pi*V/3/aircraft.geom.b_w*rg + pi/3/aircraft.geom.b_w*vg_dot(1);

        x_g = [ug; vg; wg; pg; qg; rg];
        xdot_g = [ug_dot; vg_dot; wg_dot; pg_dot; qg_dot; rg_dot];
    end


    if CCF  == true   % controllable canonical form 
        u1 = x(end-7);
        v1 = x(end-6);
        v2 = x(end-5);
        w1 = x(end-4);
        w2 = x(end-3);
        p1 = x(end-2);
        q1 = x(end-1);
        r1 = x(end);
    
        % u1dot
        xdot_g(1,1) = (-V/Lu)*u1 + disturb_vec(1);
        
        % v1,v2 dot
        xdot_g(2,1) = v2;
        xdot_g(3,1) = (-(V/Lv)^2)*v1 + (-2*V/Lv)*v2 + disturb_vec(2);
        
        % w1,w2 dot
        xdot_g(4,1) = w2;
        xdot_g(5,1) = (-(V/Lw)^2)*w1 + (-2*V/Lw)*w2 + disturb_vec(3);
        
        % p1 dot
        xdot_g(6,1) = -pi*V/4/aircraft.geom.b_w*p1 + disturb_vec(4);
    
        x_g(1,1) = sqrt(2*V/pi/Lu)*sig_u*u1;
        x_g(2,1) = sqrt(3*V/pi/Lv)*sig_v*[V/sqrt(3)/Lv, 1]*[v1; v2];
        x_g(3,1) = sqrt(4*V/pi/Lw)*sig_w*[V/sqrt(3)/Lw, 1]*[w1; w2];
        x_g(4,1) = ((pi/4/aircraft.geom.b_w)^(7/6))*sqrt(4*V/5)/(Lw^(1/3))*sig_w*p1;
        x_g(5,1) = q1;
        x_g(6,1) = r1;
    
        % % qdot,rdot
        % xdot_g(7) = -pi*V/4/aircraft.geom.b_w*q1 + pi/4/aircraft.geom.b_w*x_g(3);
        % xdot_g(8) = -pi*V/3/aircraft.geom.b_w*r1 + pi/3/aircraft.geom.b_w*x_g(2);
    
        w_g_dot = sqrt(4*V/pi/Lw)*sig_w*[V/sqrt(3)/Lw, 1]*[xdot_g(4); xdot_g(5)];
        v_g_dot = sqrt(3*V/pi/Lv)*sig_v*[V/sqrt(3)/Lv, 1]*[xdot_g(2); xdot_g(3)];
    
        xdot_g(7,1) = -pi*V/4/aircraft.geom.b_w*q1 + pi/4/aircraft.geom.b_w*w_g_dot;
        xdot_g(8,1) = -pi*V/3/aircraft.geom.b_w*r1 + pi/3/aircraft.geom.b_w*v_g_dot;
    end

end