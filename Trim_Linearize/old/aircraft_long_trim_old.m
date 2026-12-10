% INPUTS:
%   V_t: desired trim velocity
%   gamma_t: desired trim flight path angle
%   p_alpha_de: polynomial of alpha-delta_e curve corresponding to Cm = 0
%   aircraft: data structure with aircraft properties
% 
% OUTPUTS
%   alpha_t: trim angle of attack
%   delta_T_t: trim trottle
%   delta_e_t: trim elevator position
%
% Sam Jaeger
% jaege246@umn.edu
% 12/31/2025

function [alpha_t,delta_T_t,delta_e_t]=aircraft_long_trim(V_t,gamma_t,alt_t,p_alpha_de,aircraft)
    rho_t = ATMOS_1976(alt_t,'US');

    alpha_trim_guess = 9.4221*pi/180;
    delta_T_trim_guess = 0.0613;
    options = optimset('Display','iter','PlotFcns',@optimplotfval,'MaxIter',10000,'MaxFunEval',1e6,'TolFun',1e-6,'TolX',1e-6);

    x_trim = fminsearch(@(x)trim_obj(x,V_t,gamma_t,rho_t,p_alpha_de,aircraft),[alpha_trim_guess; delta_T_trim_guess],options)
    %x_trim = fmincon(@(x)trim_obj(x,V_t,gamma_t,rho_t,p_alpha_de,aircraft),[alpha_trim_guess; delta_T_trim_guess],[],[],[],[],[0*pi/180; 0],[10*pi/180; 1],[],options)
    
    alpha_t = x_trim(1);
    delta_T_t = x_trim(2);
    delta_e_t = polyval(p_alpha_de,alpha_t);

%     alpha1 = linspace(0,15,500)*pi/180;
%     dT1 = linspace(0,1,500);
%     for ii=1:length(alpha1)
%         for jj=1:length(dT1)
%             F(ii,jj) = trim_obj([alpha1(ii); dT1(jj)],V_t,gamma_t,rho_t,p_alpha_de,aircraft);
%         end
%     end
%     [ALPHA1,DELTA_T1] = meshgrid(alpha1,dT1);
% 
%     [z_min,z_min_I] = min(F,[],'all'); z_max = max(F,[],'all');
%     ALPHA1(z_min_I)*180/pi
%     DELTA_T1(z_min_I)
%     levels = linspace(z_min,z_min*10,100);
%     figure(201)
%     contourf( ALPHA1*180/pi, DELTA_T1, F', ...
%         levels,'LineStyle','none','ShowText','off');
%     %set(gcf,'position',[window_x0,window_y0,width,height])
%     a=colorbar; 
%     ylabel(a,'$f$','Interpreter','latex','FontSize',15)
%     shading interp
%     xlabel('$\alpha$ $(deg)$','Interpreter','latex','FontSize',15)
%     ylabel('$\delta_T$ ','Interpreter','latex','FontSize',15)


    function f = trim_obj(x,V,gamma,rho,p_alpha_de,aircraft)
        alpha = x(1);
        delta_T = x(2);
        
        n = prop_eq(V,rho,delta_T,[],aircraft);
        J = V/n/aircraft.propulsion.d;
        C_T = polyval(aircraft.propulsion.p_CT,J);
        T = C_T*(n^2)*(aircraft.propulsion.d^4);

        delta_e = polyval(p_alpha_de,alpha);

        [C_L, C_D, ~, ~, ~, ~] = AeroCoefs(alpha, 0, 0, 0, 0, 0, 0, [delta_T;delta_e;0;0;0], aircraft);

        % formulation 1
        f = -(n^2)*(aircraft.propulsion.d^4)*C_T + 0.5*(V^2)*aircraft.geom.S_w*(C_D + C_L*tan(gamma))/(cos(alpha) - sin(alpha)*tan(gamma));
        f = -(n^2)*(aircraft.propulsion.d^4)*C_T + 0.5*(V^2)*aircraft.geom.S_w*(C_D + C_L*tan(gamma));

        %  formulation 2
        %T = C_T*(n^2)*(aircraft.propulsion.d^4);
        %f = C_L/C_D/(aircraft.mass.W*cos(gamma)) - 1/(T - aircraft.mass.W*sin(gamma));

        f = f^2;

        % formulation 3
%         D = (0.5*rho*V^2)*aircraft.geom.S_w*C_D;
%         L = (0.5*rho*V^2)*aircraft.geom.S_w*C_L;
%         Vdot = T*cos(alpha) - D - aircraft.mass.W*sin(gamma);
%         gdot = T*sin(alpha) + L - aircraft.mass.W*cos(gamma);
% 
%         f = Vdot^2 + gdot^2;
    end
end