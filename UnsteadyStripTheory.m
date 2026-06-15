function [L,M] = unsteadyStripTheory(t,a,b,rho,U)

% rate of change of angle of attack
% 1st derivative: D_alpha
% 2nd derivative: DD_alpha

% rate of change of plunge state
% 1st derivative: D_h
% 2nd derivative: DD_h

% time dependencies:
% pass in time history of alpha, h and derivatives


% time dependent parameters:

% empirical constants
A1 = 0.165;
A2 = 0.335;
b1 = 0.0445;
b2 = 0.3000;

% Wagner function (jones approx.)
phi = @(t) 1 - A1*exp(-b1*U*t/b) - A2*exp(-b2*U*t/b);

% Empirical Lag Relations
Q_3o4 = @(t) U*alpha(t) + h(t) + b*(1/2-a)*D_alpha(t);
D_Q_3o4 = @(t) U* 
% Convolution
Conv = trapz()

L = - (pi*rho*b^2)*(U*D_alpha + DD_h - b*a*DD_alpha) - (2*pi*rho*U*b)*()
M = 

end