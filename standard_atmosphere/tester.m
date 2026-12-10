clc;clear all;close all
%   Test Program for atmosphere with plots
%       Modifed to compare to ATMOS from McCormick
%
%       Several errors in the atmo code for US units
%           checked T, P, rho, c, nu agaist ATMOS function for both US and
%           SI units

altitude = 200000; % ft
km_to_ft = 3281;
psi_to_psf =  144;


% standard atmosphere formula
kt = 6.87559*10^(-6);
kt1 = 5.2559;
Hs = 36089.24;
ks = -4.80637*10^(-5);

tic
[Z, Z_L, Z_U, T, P, rho, c, g, mu, nu, k, n, n_sum] = atmo(altitude/km_to_ft,0.5,2);
Z = Z*1000; % convert to actual feet, not thousands of feet
Z_L = Z_L*1000;
for ii=1:length(Z)
    if Z(ii) <60000
        [rho_1(ii), T_1(ii), p_1(ii), a_1(ii), nu_1(ii)] = ATMOS(Z(ii),'US');
        Z_1(ii) = Z(ii);
        mu_1(ii) = nu_1(ii)*rho_1(ii);

        % conditional for formula expression
        if Z_1(ii) <= Hs
            theta(ii) = 1 - kt*Z_1(ii);
            delta(ii) = (1 - kt*Z_1(ii)).^kt1;
            sigma(ii) = (1 - kt*Z_1(ii)).^(kt1-1);

        else
            theta(ii) = 0.751865;
            delta(ii) = 0.223360*exp(ks*(Z_1(ii)-Hs));
            sigma(ii) = 0.297074*exp(ks*(Z_1(ii)-Hs));
        end
    end
end
toc


p_f = p_1(1)*delta;
T_f = T_1(1)*theta;
rho_f = rho_1(1)*sigma;
mu_f = sutherland(T_f,'US');
nu_f = mu_f./rho_f;


%% Plots

figure(10)
plot(T_f,Z_1,'r',T,Z,'.b', T_1,Z_1,'o')
ylabel('$h$ $(ft)$','FontSize',15,'Interpreter','latex')
xlabel('$T$  $(R)$','FontSize',15,'Interpreter','latex')
legend('Formula','1976 atmo','McCormick ATMOS')
grid on

figure(11)
semilogx(p_f,Z_1,'r',P*psi_to_psf, Z,'.b', p_1, Z_1,'o')
ylabel('$h$  $(ft)$','FontSize',15,'Interpreter','latex')
xlabel('$P$  $(lb/ft^2)$','FontSize',15,'Interpreter','latex')
legend('Formula','1976 atmo','McCormick ATMOS')
grid on

figure(12)
semilogx(rho_f,Z_1,'r',rho/32.2,Z,'.b', rho_1,Z_1,'o')
ylabel('$h$  $(ft)$','FontSize',15,'Interpreter','latex')
xlabel('$\rho$  $(slugs/ft^3)$','FontSize',15,'Interpreter','latex')
legend('Formula','1976 atmo','McCormick ATMOS')
grid on

% figure(13)
% plot(c,Z_L,'.', a_1, Z_1,'o')
% ylabel('Z (ft)','FontSize',15,'Interpreter','latex')
% xlabel('c [ft/s]','FontSize',15,'Interpreter','latex')
% legend('1976 atmo','McCormick ATMOS')
% grid on


% figure
% plot(g,Z)
% ylabel('Z')
% xlabel('g[m/s^2]')

% figure(14)
% semilogx(mu_f,Z_1,'r',mu,Z,'.b', mu_1,Z_1,'o')
% ylabel('$h$  $(ft)$','FontSize',15,'Interpreter','latex')
% xlabel('$\mu$  $(lb/ft*s)$','FontSize',15,'Interpreter','latex')
% legend('Formula','1976 atmo','McCormick ATMOS')
% grid on

figure(14)
semilogx(nu_f,Z_1,'r',nu,Z,'.b', nu_1,Z_1,'o')
ylabel('$h$  $(ft)$','FontSize',15,'Interpreter','latex')
xlabel('$\nu$  $(ft^2/s)$','FontSize',15,'Interpreter','latex')
legend('Formula','1976 atmo','McCormick ATMOS')
grid on

% figure
% plot(mu,Z_L)
% ylabel('Z')
% xlabel('\mu')

% figure(14)
% semilogx(nu,Z_L,'.', nu_1, Z_1,'o')
% ylabel('Z [ft]')
% xlabel('\nu [ft^2/s]')
% legend('1976 atmo','McCormick ATMOS')
% grid on


% figure
% plot(k,Z_L)
% ylabel('Z')
% xlabel('k')
% 
% figure
% semilogx(n,Z_U)
% ylabel('Z')
% xlabel('n')
% 
% figure
% semilogx(n_sum,Z_U)
% ylabel('Z')
% xlabel('n_sum')