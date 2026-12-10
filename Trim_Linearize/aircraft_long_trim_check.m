% Sam Jaeger
% 1/1/2026

% aircraft approximate longitudinal trim

%% INPUTS
% need to run IBIS_trim_checkout
V_t = 60;
gamma_t = -3*pi/180;
alt_t = 200;
rho_t = ATMOS_1976(alt_t,'US');
p_alpha_de =  polyfit(alpha(i_CM0),delta_e(j_CM0),5);

qbar_t = 0.5*rho_t*V_t^2;

% guess alpha
alpha_guess = (aircraft.mass.W*cos(gamma_t)/qbar_t/aircraft.geom.S_w - aircraft.aero.C_L_0)/aircraft.aero.S(1,1);

% solve for alpha
alpha_t = fzero(@(alpha)CL_trim(alpha,qbar_t,gamma_t,p_alpha_de,aircraft),alpha_guess);
delta_e_t = polyval(p_alpha_de,alpha_t);

% guess n
n_max = prop_eq(V_t,rho_t,1,[],aircraft) ;
n_guess = n_max*.75;

% solve for n
n_t = fzero(@(n)CD_trim(n,alpha_t,gamma_t,delta_e_t,V_t,rho_t,aircraft),n_guess);

% solve for delta_T
J_t = V_t/n_t/aircraft.propulsion.d;
C_P = polyval(aircraft.propulsion.p_CP,J_t);
delta_T_t = rho_t*(n_t^3)*(aircraft.propulsion.d^5)*C_P/aircraft.propulsion.P_max;

disp(append('alpha_t = ',num2str(alpha_t*180/pi),', delta_e_t = ',num2str(delta_e_t*180/pi),', delta_T_t = ',num2str(delta_T_t)))


%% Functions
function f = CL_trim(alpha,qbar,gamma,p_alpha_de,aircraft)
    delta_e = polyval(p_alpha_de,alpha);
    C_L = AeroCoefs(alpha,0,0,0,0,0,0,[0;delta_e;0;0;0],aircraft);

    f = C_L - aircraft.mass.W*cos(gamma)/qbar/aircraft.geom.S_w;
end

function f = CD_trim(n,alpha,gamma,delta_e,V,rho,aircraft)
    qbar = 0.5*rho*V^2;
    [~, C_D, ~, ~, ~, ~] = AeroCoefs(alpha, 0, 0, 0, 0, 0, 0, [0;delta_e;0;0;0], aircraft);

    J = V/n/aircraft.propulsion.d;
    C_T = polyval(aircraft.propulsion.p_CT,J);
    T = rho*(n^2)*(aircraft.propulsion.d^4)*C_T;

    f = -T + qbar*aircraft.geom.S_w*C_D + aircraft.mass.W*sin(gamma);
    
end