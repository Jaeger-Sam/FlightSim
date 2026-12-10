% attitude_from_quats.fcn returns the Euler-Rodrigues Quaternion from euler
% angles. Positive solution is taken from Equation 11.7.8 in Phillips
% Mechanics of Flight. 
%
% es = quats_from_attitude(phi_theta_psi)
%
% INPUTS:
%   phi_theta_psi: [bank angle (rad), pitch angle (rad), heading  (rad)]
%
% OUTPUTS:
%   es: vector or matrix of quaternions
%
% Written by:
%   Sam Jaeger
%   jaege246@umn.edu
%   10/28/2025


function [es] = quats_from_attitude(phi_theta_psi)
    vect_matrix = size(phi_theta_psi); % check if vector or matrix
    
    if vect_matrix(2) ~= 3 % logic 
        error('Euler angles must have 3 components!')
    end

    es = zeros(length(phi_theta_psi(:,1)),4);
    for ii=1:length(phi_theta_psi(:,1)) % pointing straight up
        es(ii,1) = cos(phi_theta_psi(ii,1)/2)*cos(phi_theta_psi(ii,2)/2)*cos(phi_theta_psi(ii,3)/2) ...
            + sin(phi_theta_psi(ii,1)/2)*sin(phi_theta_psi(ii,2)/2)*sin(phi_theta_psi(ii,3)/2);
        
        es(ii,2) = sin(phi_theta_psi(ii,1)/2)*cos(phi_theta_psi(ii,2)/2)*cos(phi_theta_psi(ii,3)/2) ...
            - cos(phi_theta_psi(ii,1)/2)*sin(phi_theta_psi(ii,2)/2)*sin(phi_theta_psi(ii,3)/2);

        es(ii,3) = cos(phi_theta_psi(ii,1)/2)*sin(phi_theta_psi(ii,2)/2)*cos(phi_theta_psi(ii,3)/2) ...
            + sin(phi_theta_psi(ii,1)/2)*cos(phi_theta_psi(ii,2)/2)*sin(phi_theta_psi(ii,3)/2);
        
        es(ii,4) = cos(phi_theta_psi(ii,1)/2)*cos(phi_theta_psi(ii,2)/2)*sin(phi_theta_psi(ii,3)/2) ...
            - sin(phi_theta_psi(ii,1)/2)*sin(phi_theta_psi(ii,2)/2)*cos(phi_theta_psi(ii,3)/2);
    end
end