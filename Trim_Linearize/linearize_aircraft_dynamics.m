% linearize_aircraft_dynamics.fcn linearizes the aircraft dynamics about a
% user specified state and input. Returns the A and B matrices,
% eigenvalues, natural frequency, time constant, and damping ratios
% associated with the modal properties of the aircraft.
%
% [A,B,lambda,omega_n_Hz,Tau_s,zeta] = linearize_aircraft_dynamics(x_trim_Euler,u_trim,aircraft,sim_options,print_modal_properties,tol)
%
% INPUTS:
%   x_trim_Euler: state vector using Euler angles to linearize about.
%       x = [u,v,w,p,q,r,x,y,z,phi,theta,psi,lat,lon]^T
%   u_trim: input vector to linearize about
%       u = [delta_T, delta_e, delta_a, delta_r, delta_f]^T
%
% OPTIONAL INPUTS:
%   print_modal_properties: true / false to print modal properties
%   tol: linearization tolerance
%
% OUTPUTS:
%   A: linear state dynamics with position and heading removed
%       x = [u,v,w,p,q,r,phi,theta]^T
%   B: linear state input dynamics with position, heading, and flaps removed
%       u = [delta_T, delta_e, delta_a, delta_r]^T
%   lambda: eigenvalues of A matrix
%   omega_n_Hz: natural frequencies associated with all of the eigenvalues
%               in Hz
%   Tau_s: time constant of the modal properties in (s)
%   zeta: damping ratio of each eigenvalue
%
% Sam Jaeger
% jaege246@umn.edu
% 11/21/2026

function [A,B,lambda,omega_n_Hz,Tau_s,zeta] = linearize_aircraft_dynamics(x_trim_Euler,u_trim,aircraft,sim_options,varargin)
    if nargin==4
        print_modal_properties = true;
        tol = 1e-2;
    elseif nargin ==5
        print_modal_properties = varargin{1};
        tol = 1e-2;
    else
        print_modal_properties = varargin{1};
        tol = varargin{2};
    end
    aircraft.control.feedback.int_control = false;
    sim_options.disturb.gusts = false;
    
    % A matrix
    A = linearize_dyn(@(x)FLIGHT_SIM_EOM_Euler(0, x, u_trim, [0;0;0;0], [0;0], aircraft, sim_options),x_trim_Euler,tol);
    
    % B matrix
    B = linearize_cnt_dyn(@(u)FLIGHT_SIM_EOM_Euler(0, x_trim_Euler, u, [0;0;0;0], [0;0], aircraft, sim_options),x_trim_Euler,u_trim,tol);
    
    % % remove position states, flap states
    % [u,v,w,p,q,r,phi,theta]^T
    A = A([1,2,3,4,5,6,10,11],[1,2,3,4,5,6,10,11]);
    B = B([1,2,3,4,5,6,10,11],1:4);
    lambda = sort(eig(A));
    
    % natural frequency, damping
    omega_n_Hz = sqrt(real(lambda).^2 + imag(lambda).^2)/2/pi;
    Tau_s = 1./omega_n_Hz; % time constant (s)
    zeta = -real(lambda)./(omega_n_Hz*2*pi); % damping ratio (percent)
    
    if print_modal_properties == true
        leg_mode = {'Spiral         = ',...
                    'Phugoid 1      = ',...
                    'Phugoid 2      = ',...
                    'Dutch Roll 1   = ',...
                    'Dutch Roll 2   = ',...
                    'Roll Mode      = ',...
                    'Short Period 1 = ',...
                    'Short Period 2 = '};
        disp('-------------------------------------------------------------------')
        disp('------------------------ Modal Properties -------------------------')
        disp('Mode-----------  tau (s) --- zeta   --- Re(Lambda) --- Im(Lambda) -')
        for ii=1:length(lambda)
            formatSpec = append(leg_mode(ii),' %6.3f  ,  %6.4f  ,    %5.4f   ,   %5.4f \n');
            fprintf(string(formatSpec),Tau_s(ii),zeta(ii),real(lambda(ii)),imag(lambda(ii)))
        end
        disp('-------------------------------------------------------------------')
    end
end