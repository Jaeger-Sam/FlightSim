% linearize_dyn.fcn linearizes a nonlinear function numerically to some
% specified tolerance via a central difference method. Uses bisection to 
% converge linearized dynamics by adaptivily changing the step size. Uses a 
% step size of 0.001*x0 to start the bisection process unless otherwise 
% specified by user.
%
%  [A] = linearize_dyn(func_han,x0,tol,x_pert,max_iter)
%
% INPUTS:
%   func_han: function handle of system to linearize
%   x0: state vector to linearize about
%   tol: tolerance to converge linearized dynamics to
%
% OPTIONAL INPUTS:
%   x_pert: state vector of customized pertubations to start bisection if
%       the system is stiff and certain state are very small compared to
%       others.
%   max_iter: maximum number of iterations
%   
%
% OUTPUTS:
%   A: Matrix of linearized system
%
% OPTIONAL OUTPUTS:
%   count: Number of iterations at convergence
%   err: Error at convergence
%   
% Sam Jaeger
% 7/25/2025

function [A,varargout] = linearize_dyn(func_han,x0,tol,varargin)

    nstates = length(x0);
    max_iter = 1000;

    if nargin ==4
        x_pert = varargin{1};
    elseif nargin ==5
        x_pert = varargin{1};
        max_iter = varargin{2};
    end
    
    %linearize the dynamics 
    A = NaN(nstates);
    for ii = 1:nstates

        % define delta x step size
        if exist('x_pert')
            dx = x_pert(ii)*x0(ii);
        else
            dx=0.001*x0(ii);
        end

        if dx==0 % reset delta x if step converges to zero
            dx=0.001;
        end

        err=1;
        count=1; 
        a0=1e9;
        while err>tol
            dx = dx/2;
            if count>max_iter
                disp('Jacobian did not converge to desired tolerance!')
                break
            end
            x = x0;
            x(ii)=x(ii)+dx;
            f_b1 = func_han(x);

            x = x0;
            x(ii)=x(ii)-dx;
            f_b2 = func_han(x);

            a1 = (f_b1-f_b2)'/2/dx;
            err = max(abs((a1-a0)));
            a0=a1;
            count=count+1;
        end
        A(:,ii) = a0;
        varargout{1}(ii) = count-1;
        varargout{2}(ii) = err;
    end
    


    % make all NaN values and Inf values zero
    for ii=1:length(A(:,1)) 
        for jj=1:length(A(1,:))
            if isnan(A(ii,jj)) == true || A(ii,jj) == Inf || A(ii,jj) == -Inf
                A(ii,jj) = 0;
            end
        end
    end 
end