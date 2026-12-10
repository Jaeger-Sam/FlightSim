% num_hessian.fcn computes the numerical Hessian of a scalar function with
% a vector input using 2nd order central differencing.
%
% [H,count,err]=num_hessian(func_han,x0,tol,x_pert,max_iter)
%
% INPUTS:
%   func_han: function handle to linearize (must be scalar)
%   x0: linearization point
%   tol: tolerance to converge the linearization to
%
% OPTIONAL INPUTS:
%   x_pert: input vector of customized pertubations to start bisection if
%       the system is stiff and certain state are very small compared to
%       others.
%   max_iter: maximum number of iterations
%
% OUTPUTS
%   H: Hessian -> d2 f(x)/ dx_i dx_j
%
% OPTIONAL OUTPUTS:
%   count: Number of iterations at convergence
%   err: Error at convergence
%   
% Sam Jaeger
% 9/9/2026

function [H,varargout] = num_hessian(func_han,x0,tol,varargin)
    nstates = length(x0);
    max_iter = 100;

    if nargin ==5
        x_pert = varargin{1};
    elseif nargin ==6
        x_pert = varargin{1};
        max_iter = varargin{2};
    end
    
    %linearize the dynamics 
    H = NaN(nstates);
    for ii=1:nstates
        for jj=1:nstates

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
            h0 = 1e9;
            while err>tol
                dx = dx/2;
                if count>max_iter
                    disp('Hessian did not converge to desired tolerance!')
                    break
                end 
               
                x = x0;
                x(ii) = x(ii)+dx;
                x(jj) = x(jj)+dx;
                f_ip1_jp1 = func_han(x);

                x = x0;
                x(ii) = x(ii)-dx;
                x(jj) = x(jj)+dx;
                f_im1_jp1 = func_han(x);

                x = x0;
                x(ii) = x(ii)+dx;
                x(jj) = x(jj)-dx;
                f_ip1_jm1 = func_han(x);

                x = x0;
                x(ii) = x(ii)-dx;
                x(jj) = x(jj)-dx;
                f_im1_jm1 = func_han(x);

                H(ii,jj) = ((f_ip1_jp1 - f_im1_jp1)/2/dx - (f_ip1_jm1 - f_im1_jm1)/2/dx)/2/dx;

                err = abs(H(ii,jj) - h0);
                h0 = H(ii,jj);
                count = count+1;
            end
            varargout{1}(ii,jj) = count-1;
            varargout{2}(ii,jj) = err;
        end
    end
end