% find_eq.fcn computes the equilibrim points of a nonlinear ode function
% defined as \dot{x} = f(x). The user provides a row vector (matrix) of 
% equilibrium point guesses. 
%
%[x_eq] = find_eq(fun_han,x_eq_guess,unique_tol,options)
%
% INPUTS:
%   fun_han: a function handle for the nonlinear ode
%   x_eq_guess: K x N matrix of guesses of equilibrim points
%       K rows - each guess
%       N columns - state dimention
%   unique_tol: tolerance to see if x_eq is unique 
% OPTIONAL INPUTS:
%   options: data structure using optimset for fminsearch 
%
% OUTPUTS:
%   x_eq: matrix of equilibrim points
%
% Sam Jaeger
% 7/1/2025

function  [x_eq] = find_eq(fun_han,x_eq_guess,unique_tol,varargin)
    x_eq = NaN(size(x_eq_guess));

    for ii=1:length(x_eq_guess(1,:))
        if nargin ==4
            x_eq(:,ii) = fminsearch(@(x)norm(fun_han(x)).^2,x_eq_guess(:,ii),varargin{1});    
        else
            options = optimset('Display','off', 'FunValCheck','on');
            x_eq(:,ii) = fminsearch(@(x)norm(fun_han(x)).^2,x_eq_guess(:,ii),options);    
        end
    end
    x_eq = uniquetol(x_eq',unique_tol,'ByRows',true)';  % find unique columns which are equilibrium points
end