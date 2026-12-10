% phase_portrait.fcn draws the phase_portrait of a given system. System
% must be 2 dimensional.
%
% h = phase_portrait(fun_han,x01,x02)
%
% INPUTS:
%   fun_han: function handle of system to draw
%   x01: vector of inital conditions for x_1
%   x02: vector of inital conditions for x_2
%   t_f: final time for simulation
%
% OUTPUTS:
%   h: graphics handle of phase portrait plot
%
% Sam Jaeger
% 8/17/2025

function h = phase_portrait(fun_han,x01,x02, t_f)

    hold on
    for ii=1:length(x01)
        for jj=1:length(x02)
            if ii==1 || jj==1 || ii== length(x01) || jj == length(x02)
            ICS = [x01(ii),x02(jj)]';
            [~,xout] = ode45(@(t,x)fun_han(t,x),[0 t_f],ICS);
    
            xdot = fun_han(0,ICS);
            
            
            
            h = plot(xout(:,1),xout(:,2),'Color','b');
            h = quiver(ICS(1),ICS(2), xdot(1)/norm(xdot),xdot(2)/norm(xdot),'color','r');
            end
        end
    end
    grid on;
    ylim([x02(1) x02(end)])
    xlim([x01(1) x01(end)])
    xlabel('$x_1$','FontSize',20,'Interpreter','latex')
    ylabel('$x_2$','FontSize',20,'Interpreter','latex')
    title('Phase Portrait','FontSize',20,'Interpreter','latex')
    hold off
end