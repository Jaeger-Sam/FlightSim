% linearize_cnt_dyn.fcn linearizes nonlinear dynamics with inputs 
% numerically to some specified tolerance via a central difference method. 
% Uses bisection to converge linearized dynamics by adaptivily changing the
% step size. Uses a step size of 0.001*u0 to start the bisection process 
% unless otherwise specified by user.
%
%  [B,count,err] = linearize_cnt_dyn(func_han,x0,u0,tol,u_pert,max_iter)
%
% INPUTS:
%   func_han: function handle of system to linearize
%   x0: state vector to linearize about
%   u0: input vector to linearize about
%   tol: tolerance to converge linearized dynamics to
%
% OPTIONAL INPUTS:
%   u_pert: input vector of customized pertubations to start bisection if
%       the system is stiff and certain state are very small compared to
%       others.
%   max_iter: maximum number of iterations
%   
%
% OUTPUTS:
%   B: Input matrix of linearized system
%
% OPTIONAL OUTPUTS:
%   count: Number of iterations at convergence
%   err: Error at convergence
%   
% Sam Jaeger
% 1/6/2026

function [B,varargout] = linearize_cnt_dyn(func_han,x0,u0,tol,varargin)

    nstates = length(x0);
    ninputs = length(u0);
    max_iter = 1000;

    if nargin ==5
        u_pert = varargin{1};
    elseif nargin ==6
        u_pert = varargin{1};
        max_iter = varargin{2};
    end
    
    %linearize the dynamics 
    B = NaN(nstates,ninputs);
    for ii = 1:ninputs

        % define delta x step size
        if exist('u_pert')
            dx = u_pert(ii)*u0(ii);
        else
            dx=0.001*u0(ii);
        end

        if dx==0 % reset delta x if step converges to zero
            dx=0.001;
        end

        err=1;
        count=1; 
        b0=1e9;
        while err>tol
            dx = dx/2;
            if count>max_iter
                disp('Jacobian did not converge to desired tolerance!')
                break
            end
            x = u0;
            x(ii)=x(ii)+dx;
            f_b1 = func_han(x);

            x = u0;
            x(ii)=x(ii)-dx;
            f_b2 = func_han(x);

            for jj=1:length(dx)
                b1(:,jj) = (f_b1-f_b2)'/2/dx(jj);
            end
            err = max(abs((b1-b0)));
            b0=b1;
            count=count+1;
        end
        B(:,ii) = b0;
        varargout{1}(ii) = count-1;
        varargout{2}(ii) = err;
    end
    


    % make all NaN values and Inf values zero
    for ii=1:length(B(:,1)) 
        for jj=1:length(B(1,:))
            if isnan(B(ii,jj)) == true || B(ii,jj) == Inf || B(ii,jj) == -Inf
                B(ii,jj) = 0;
            end
        end
    end 
end