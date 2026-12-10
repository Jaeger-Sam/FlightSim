% SIMULATION_PLOTS.fcn plots output data from SIMULATE_FLIGHT.fcn or 
% RK4.fcn. Options to plot are specified in sim_options. Plots include 3d 
% flight path, state vector plot, mach vs time, flight path angle vs time, 
% alpha/beta vs time, control input vs time, and 3d animation. There are no
% outputs.
%
% SIMULATION_PLOTS(sim_data_out,aircraft,sim_options)
%
% INPUTS:
%   sim_data_out: Data structure from RK4.fcn
%   sim_options: Data structure from INITALIZE_SIMULATION.fcn
%   aircraft: Data structure from INITALIZE_SIMULATION.fcn
%
% OUTPUTS:
%
% Sam Jaeger
% jaege246@umn.edu
% 1/5/2024
%   Revised: added alpha, beta plots as well as control input plots
%   Revised: 1/25/2024 added aircraft data structure
%   Revised: 3/4/2024
%   Revised: 10/20/2024
%   Revised: 10/1/2025, Updated 3d animation section
%   Revised: 12/1/2025, Added sensor model results
%   Revised: 12/31/2025, Added logic for simulation termination
%   Revised: 4/8/2026
%   Revised: 7/23/2026, Changed figure numbers consisent with flight test
%       functions

function SIMULATION_PLOTS(sim_data_out,aircraft,sim_options)
    
    if sim_options.plot.trajectory_3d == true
        figure(100)
        plot3(sim_data_out.XYZ(:,1),sim_data_out.XYZ(:,2),-sim_data_out.XYZ(:,3))
        title('3D flight path','FontSize',20,'Interpreter','latex')
        xlabel('$X$ (ft)','FontSize',20,'Interpreter','latex')
        ylabel('$Y$ (ft)','FontSize',20,'Interpreter','latex')
        zlabel('$-Z$ (ft)','FontSize',20,'Interpreter','latex')
        axis equal
        grid on
    end

    if sim_options.plot.lat_long == true && isempty(sim_data_out.PHI_PSI_H) == false
        figure(101)
        geoplot(sim_data_out.PHI_PSI_H(:,1)*180/pi,sim_data_out.PHI_PSI_H(:,2)*180/pi,'.r',...
            sim_data_out.y(20,:)*180/pi,sim_data_out.y(21,:)*180/pi,'.g'); 
        geobasemap satellite
        title('Lat-Long flight path','FontSize',20,'Interpreter','latex')
        legend('True','Sensed')
    end


    if sim_options.plot.state_vec == true
        if sim_options.save.sense == true && sim_options.save.xdot == true && sim_options.save.atmos == true
            figure(10)
            subplot(4,1,1)
            plot(sim_data_out.t_out,sim_data_out.uvw(:,1) ,sim_data_out.t_out,sim_data_out.uvw(:,2), sim_data_out.t_out, sim_data_out.uvw(:,3)); 
            grid on; 
            xlabel('time (s)','FontSize',15,'Interpreter','latex'); 
            ylabel('velocity (ft/s)','FontSize',15,'Interpreter','latex'); 
            legend('u','v','w','location','eastoutside','Interpreter','latex')
            
            subplot(4,1,2)
            plot(sim_data_out.t_out, sim_data_out.y(4,:)*180/pi,'.', sim_data_out.t_out, sim_data_out.y(5,:)*180/pi,'.', sim_data_out.t_out, sim_data_out.y(6,:)*180/pi,'.',...
                sim_data_out.t_out, sim_data_out.pqr(:,1), sim_data_out.t_out, sim_data_out.pqr(:,2), sim_data_out.t_out, sim_data_out.pqr(:,3)); 
            grid on; 
            xlabel('time (s)','FontSize',15,'Interpreter','latex'); 
            ylabel('angular velocity (deg/s)','FontSize',15,'Interpreter','latex'); 
            legend('$p_m$','$q_m$','$r_m$','$p$','$q$','$r$','location','eastoutside','Interpreter','latex')
            
            subplot(4,1,3)
            plot(sim_data_out.t_out,sim_data_out.XYZ(:,1) , sim_data_out.t_out,sim_data_out.XYZ(:,2), sim_data_out.t_out,-sim_data_out.XYZ(:,3)); 
            grid on; 
            xlabel('time (s)','FontSize',15,'Interpreter','latex'); 
            ylabel('Location (ft)','FontSize',15,'Interpreter','latex'); 
            legend('$x_f$','$y_f$','$-z_f$','location','eastoutside','Interpreter','latex')
            
            subplot(4,1,4)
            plot(sim_data_out.t_out,sim_data_out.y(7,:)*180/pi,'.' , sim_data_out.t_out,sim_data_out.y(8,:)*180/pi,'.', sim_data_out.t_out,sim_data_out.y(9,:)*180/pi,'.',...
                sim_data_out.t_out,sim_data_out.phi ,   sim_data_out.t_out,sim_data_out.theta, sim_data_out.t_out,sim_data_out.psi); 
            grid on; 
            xlabel('time (s)','FontSize',15,'Interpreter','latex'); 
            ylabel('angle (deg) ','FontSize',15,'Interpreter','latex'); 
            ylim([-180 180])
            legend('$\phi_m$','$\theta_m$', '$\psi_m$','$\phi$','$\theta$', '$\psi$', 'location','eastoutside','Interpreter','latex')

        else
            figure(10)
            subplot(4,1,1)
            plot(sim_data_out.t_out,sim_data_out.uvw(:,1) ,sim_data_out.t_out,sim_data_out.uvw(:,2), sim_data_out.t_out, sim_data_out.uvw(:,3)); 
            grid on; 
            xlabel('time (s)','FontSize',15,'Interpreter','latex'); 
            ylabel('velocity (ft/s)','FontSize',15,'Interpreter','latex'); 
            legend('u','v','w','location','eastoutside','Interpreter','latex')
            
            subplot(4,1,2)
            plot(sim_data_out.t_out, sim_data_out.pqr(:,1), sim_data_out.t_out, sim_data_out.pqr(:,2), sim_data_out.t_out, sim_data_out.pqr(:,3)); 
            grid on; 
            xlabel('time (s)','FontSize',15,'Interpreter','latex'); 
            ylabel('angular velocity (deg/s)','FontSize',15,'Interpreter','latex'); 
            legend('$p$','$q$','$r$','location','eastoutside','Interpreter','latex')
            
            subplot(4,1,3)
            plot(sim_data_out.t_out,sim_data_out.XYZ(:,1) , sim_data_out.t_out,sim_data_out.XYZ(:,2), sim_data_out.t_out,-sim_data_out.XYZ(:,3)); 
            grid on; 
            xlabel('time (s)','FontSize',15,'Interpreter','latex'); 
            ylabel('Location (ft)','FontSize',15,'Interpreter','latex'); 
            legend('$x_f$','$y_f$','$-z_f$','location','eastoutside','Interpreter','latex')
            
            subplot(4,1,4)
            plot(sim_data_out.t_out,sim_data_out.phi ,   sim_data_out.t_out,sim_data_out.theta, sim_data_out.t_out,sim_data_out.psi); 
            grid on; 
            xlabel('time (s)','FontSize',15,'Interpreter','latex'); 
            ylabel('angle (deg) ','FontSize',15,'Interpreter','latex'); 
            ylim([-180 180])
            legend('$\phi$','$\theta$', '$\psi$', 'location','eastoutside','Interpreter','latex')
        end
    end

    if sim_options.plot.mach_time == true
        figure(9)
        plot(sim_data_out.t_out, sim_data_out.mach)
        xlabel('time (s)','FontSize',20,'Interpreter','latex')
        ylabel(' Mach ','FontSize',20,'Interpreter','latex')
        grid on
        title(' Mach Number vs Time','FontSize',20,'Interpreter','latex')
    end

    if sim_options.plot.Reynolds_time == true
        figure(11)
        plot(sim_data_out.t_out, sim_data_out.Reynolds)
        xlabel('time (s)','FontSize',20,'Interpreter','latex')
        ylabel(' Re ','FontSize',20,'Interpreter','latex')
        grid on
        title(' Reynolds Number vs Time','FontSize',20,'Interpreter','latex')
    end
    
    if sim_options.plot.flight_path_angle == true
        figure(12)
        plot(sim_data_out.t_out, sim_data_out.gamma)
        xlabel('time (s)','FontSize',20,'Interpreter','latex')
        ylabel(' $\gamma$ (deg) ','FontSize',20,'Interpreter','latex')
        grid on
        title('Flight Path Angle vs Time','FontSize',20,'Interpreter','latex')
    end

    if sim_options.plot.aero_angle == true
        if sim_options.save.sense == true && sim_options.save.xdot == true && sim_options.save.atmos == true
            figure(13)
            subplot(2,1,1)
            plot(sim_data_out.t_out, sim_data_out.y(12,:),'.', sim_data_out.t_out, sim_data_out.y(13,:),'.', ...
                sim_data_out.t_out, sim_data_out.alpha, sim_data_out.t_out, sim_data_out.beta)
            xlabel('time (s)','FontSize',20,'Interpreter','latex')
            ylabel(' $\alpha$, $\beta$ (deg)','FontSize',20, 'Interpreter','latex')
            grid on
            legend(' $\alpha_m$',' $\beta_{f_m}$',' $\alpha$',' $\beta$','FontSize',20, 'Interpreter','latex','Location','eastoutside')
            
            subplot(2,1,2)
            plot(sim_data_out.t_out, sim_data_out.alpha_dot, sim_data_out.t_out, sim_data_out.beta_dot)
            xlabel('time (s)','FontSize',20,'Interpreter','latex')
            ylabel(' $\dot{\alpha}$, $\dot{\beta}$ (deg/s)','FontSize',20,'Interpreter','latex')
            grid on
            legend(' $\alpha$',' $\beta$', 'Interpreter','latex','FontSize',20,'Location','eastoutside')

        else
            figure(13)
            subplot(2,1,1)
            plot(sim_data_out.t_out, sim_data_out.alpha, sim_data_out.t_out, sim_data_out.beta)
            xlabel('time (s)','FontSize',20,'Interpreter','latex')
            ylabel(' $\alpha$, $\beta$ (deg)','FontSize',20, 'Interpreter','latex')
            grid on
            legend(' $\alpha$',' $\beta$','FontSize',20, 'Interpreter','latex','Location','southeast')
            
            subplot(2,1,2)
            plot(sim_data_out.t_out, sim_data_out.alpha_dot, sim_data_out.t_out, sim_data_out.beta_dot)
            xlabel('time (s)','FontSize',20,'Interpreter','latex')
            ylabel(' $\dot{\alpha}$, $\dot{\beta}$ (deg/s)','FontSize',20,'Interpreter','latex')
            grid on
            legend(' $\alpha$',' $\beta$', 'Interpreter','latex','FontSize',20,'Location','southeast')
        end
    end

    if sim_options.plot.attitude == true
        % attitude
        figure(32); hold on
        hg(1)=subplot(3,1,1);
        plot(sim_data_out.t_out,sim_data_out.phi, sim_data_out.t_out,sim_data_out.y(7,:)*180/pi,'.');
        grid on
        xlabel('time (s)','FontSize',20,'Interpreter','latex')
        ylabel('$\phi$ $(deg)$','Interpreter','latex','FontSize',15)
        title('Attitude ','FontSize',20,'Interpreter','latex')
    
        hg(2)=subplot(3,1,2);
        plot(sim_data_out.t_out,sim_data_out.theta, sim_data_out.t_out,sim_data_out.y(8,:)*180/pi,'.'); grid on
        xlabel('time (s)','FontSize',20,'Interpreter','latex')
        ylabel('$\theta$ $(deg)$','Interpreter','latex','FontSize',15)
    
        hg(3)=subplot(3,1,3);
        plot(sim_data_out.t_out,sim_data_out.psi, sim_data_out.t_out,sim_data_out.y(9,:)*180/pi,'.'); grid on
        ylim([-180 180])
        xlabel('time (s)','FontSize',20,'Interpreter','latex')
        ylabel('$\psi$ $(deg)$','Interpreter','latex','FontSize',15)
    
        linkaxes(hg,'x')
        hold off
    end

    if sim_options.plot.load_factor == true
        figure(14)
        title('load factor')
        plot(sim_data_out.t_out, sim_data_out.nz_g)
        xlabel('time (s)','FontSize',20,'Interpreter','latex')
        ylabel('$n_z$ (g)','FontSize',20,'Interpreter','latex')
        grid on
    end

    if sim_options.plot.controls_input == true
        if sim_options.save.sense == true && sim_options.save.xdot == true && sim_options.save.atmos == true
            figure(15)
            title('Control Inputs')
            subplot(4,1,1)
            plot(sim_data_out.t_out, sim_data_out.delta_T)
            xlabel('time (s)','FontSize',20,'Interpreter','latex')
            ylabel('$\delta_T$','FontSize',20,'Interpreter','latex')
            grid on
    
            subplot(4,1,2)
            plot( sim_data_out.t_out, sim_data_out.y(15,:)*180/pi,'.', ...
                sim_data_out.t_out, sim_data_out.delta_e)
            xlabel('time (s)','FontSize',20,'Interpreter','latex')
            ylabel('$\delta_e$ (deg)','FontSize',20,'Interpreter','latex')
            grid on
    
            subplot(4,1,3)
            plot(sim_data_out.t_out, sim_data_out.y(16,:)*180/pi,'.',...
                sim_data_out.t_out, sim_data_out.delta_a)
            xlabel('time (s)','FontSize',20,'Interpreter','latex')
            ylabel('$\delta_a$ (deg)','FontSize',20,'Interpreter','latex')
            grid on
    
            subplot(4,1,4)
            plot(sim_data_out.t_out, sim_data_out.y(17,:)*180/pi,'.',...
                sim_data_out.t_out, sim_data_out.delta_r)
            xlabel('time (s)','FontSize',20,'Interpreter','latex')
            ylabel('$\delta_r$ (deg)','FontSize',20,'Interpreter','latex')
            grid on

        else
            figure(15)
            title('Control Inputs')
            subplot(4,1,1)
            plot(sim_data_out.t_out, sim_data_out.delta_T)
            xlabel('time (s)','FontSize',20,'Interpreter','latex')
            ylabel('$\delta_T$','FontSize',20,'Interpreter','latex')
            grid on
    
            subplot(4,1,2)
            plot(sim_data_out.t_out, sim_data_out.delta_e)
            xlabel('time (s)','FontSize',20,'Interpreter','latex')
            ylabel('$\delta_e$ (deg)','FontSize',20,'Interpreter','latex')
            grid on
    
            subplot(4,1,3)
            plot(sim_data_out.t_out, sim_data_out.delta_a)
            xlabel('time (s)','FontSize',20,'Interpreter','latex')
            ylabel('$\delta_a$ (deg)','FontSize',20,'Interpreter','latex')
            grid on
    
            subplot(4,1,4)
            plot(sim_data_out.t_out, sim_data_out.delta_r)
            xlabel('time (s)','FontSize',20,'Interpreter','latex')
            ylabel('$\delta_r$ (deg)','FontSize',20,'Interpreter','latex')
            grid on
        end
    end

    if sim_options.save.sense == true && sim_options.save.xdot == true && sim_options.save.atmos == true
        if sim_options.plot.accel == true % acceleration
        figure(16)
        title('Acceleration')
        plot(sim_data_out.t_out, sim_data_out.y(1,:),'.', sim_data_out.t_out, sim_data_out.y(2,:),'.',sim_data_out.t_out, sim_data_out.y(3,:),'.',...
            sim_data_out.t_out, sim_data_out.ax, sim_data_out.t_out, sim_data_out.ay, sim_data_out.t_out, sim_data_out.az)
        xlabel('time (s)','FontSize',20,'Interpreter','latex')
        ylabel('$a$ $(ft/s^2)$','FontSize',20,'Interpreter','latex')
        legend(' $(a_x)_{m}$',' $(a_y)_{m}$',' $(a_z)_{m}$',' $(a_x)_{cg}$',' $(a_y)_{cg}$',' $(a_z)_{cg}$', 'Interpreter','latex','FontSize',15,'Location','southeast')
        grid on
        end

        if sim_options.plot.pressure == true
            % static pressure
            figure(17)
            title('Static Pressure')
            plot(sim_data_out.t_out, sim_data_out.y(10,:),'.',...
                sim_data_out.t_out, sim_data_out.p)
            xlabel('time (s)','FontSize',20,'Interpreter','latex')
            ylabel('$p$ $(lb/ft^2)$','FontSize',20,'Interpreter','latex')
            legend('$p_{static}$','$p_{ambient}$', 'Interpreter','latex','FontSize',15,'Location','best')
            grid on
    
            % differential pressure
            figure(18)
            title('Differential Pressure')
            plot(sim_data_out.t_out, sim_data_out.y(11,:),'.',...
                sim_data_out.t_out, sim_data_out.Dp0)
            xlabel('time (s)','FontSize',20,'Interpreter','latex')
            ylabel('$\Delta p$ $(lb/ft^2)$','FontSize',15,'Interpreter','latex')
            legend('$\Delta p_m$','$\Delta p$', 'Interpreter','latex','FontSize',15,'Location','best')
            grid on
        end

        if sim_options.plot.rpm == true % rpm
            figure(19)
            title('RPM')
            plot(sim_data_out.t_out, sim_data_out.y(14,:),'.',...
                sim_data_out.t_out, sim_data_out.n*60)
            xlabel('time (s)','FontSize',20,'Interpreter','latex')
            ylabel('$RPM$','FontSize',20,'Interpreter','latex')
            legend('$RPM_m$','$RPM$', 'Interpreter','latex','FontSize',15,'Location','best')
            grid on
        end

        if sim_options.plot.airspeed == true % airspeeds
            figure(20)
            title('Airspeed')
            plot(sim_data_out.t_out, sim_data_out.uvw(:,1), ...
                sim_data_out.t_out, sim_data_out.V_T,'.', ...
                sim_data_out.t_out, sim_data_out.V_e,'.',...
                sim_data_out.t_out, sim_data_out.V_c,'.',...
                sim_data_out.t_out, sim_data_out.V_i,'.')
            xlabel('time (s)','FontSize',20,'Interpreter','latex')
            ylabel('$V$ $ft/s$','FontSize',20,'Interpreter','latex')
            legend('$u$','$true$','$equivalent$','$calibrated$','$indicated$', 'Interpreter','latex','FontSize',15,'Location','best')
            grid on
        end
       
        if sim_options.plot.altitude == true % Altitude
            figure(21)
            title('Altitude')
            plot(sim_data_out.t_out, sim_data_out.altitude,...
                sim_data_out.t_out, sim_data_out.H_c, ...
                sim_data_out.t_out, sim_data_out.H_ci,'.')
            xlabel('time (s)','FontSize',20,'Interpreter','latex')
            ylabel('$ft$','FontSize',20,'Interpreter','latex')
            legend('$h$','$H_c$','$H_{c_i}$', 'Interpreter','latex','FontSize',15,'Location','eastoutside')
            grid on
        end

        if sim_options.plot.temperature == true
            figure(22)
            title('Temperature')
            plot(sim_data_out.t_out, sim_data_out.T,...
                sim_data_out.t_out, sim_data_out.T_i,...
                sim_data_out.t_out, sim_data_out.y(19,:),'.'); grid on
            xlabel('time (s)','FontSize',20,'Interpreter','latex')
            ylabel('$T$ $(R)$','FontSize',20,'Interpreter','latex')
            legend('$ambient$','$Indicated$ $(True)$','$Indicated$', 'Interpreter','latex','FontSize',15,'Location','best')
        end
    end
    
    % visulaization
    if sim_options.plot.attitude_movie == true
        close all % matlab 2025 has issues when multiple figures are open
        
%         controls_deflection_deg = [sim_data_out.delta_a, ...
%             -sim_data_out.delta_a, ...
%             zeros(length(sim_data_out.t_out),1), ...
%             zeros(length(sim_data_out.t_out),1), ...
%             sim_data_out.delta_r, ...
%             sim_data_out.delta_e,...
%             sim_data_out.delta_e]; % for f-16 model

        controls_deflection_deg = [sim_data_out.delta_e, ...
            -sim_data_out.delta_a, ...
            sim_data_out.delta_a, ...
            sim_data_out.delta_r, ...
            sim_data_out.delta_f,...
             sim_data_out.delta_f]; % for IBIS model

        aircraft_3d_animation(sim_options.plot.model_info_file,...
            sim_data_out.psi, ...            Heading angle [deg]
            sim_data_out.theta, ...              Pitch angle [deg]
            sim_data_out.phi, ...               Roll angle [deg]
            sim_data_out.delta_a/(aircraft.control.max_deflect(3,1)*180/pi), ... Roll  stick command [-1,+1] [-1 -> left,            +1 -> right]
            -sim_data_out.delta_e/(aircraft.control.max_deflect(2,2)*180/pi), ... Pitch stick command [-1,+1] [-1 -> full-back stick, +1 -> full-fwd stick]
            sim_data_out.alpha, ...    AoA [deg]
            sim_data_out.beta, ...  AoS [deg]
            sim_data_out.gamma, ...   Flight path angle [deg]
            sim_data_out.mach, ...                   Mach number
            sim_data_out.altitude/3.28084, ...            Altitude [ft]
            sim_data_out.nz_g,  ...                  Vertical load factor [g]
            controls_deflection_deg, ...Flight control deflection (each column is a control surface)
            sim_options.plot.frame_sample_time, ...      Sample time [sec]
            sim_options.plot.speedx, ...                 Reproduction speed
            sim_options.plot.isave_movie, ...            Save the movie? 0-1
            sim_options.plot.movie_file_name);           % Movie file name
    end
end