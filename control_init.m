function [phi,theta]=control_init(Fd)

A=Fd.den{1};      % A=denominator polynomial
B=Fd.num{1};      % B=numerator polynomial

% The following lines are only valid for the PD controller
% and therefore need to be generalized for the PID and PIDf controllers

theta=[A(2:end) B(1:end)];   
phi = zeros(1:length(theta));

    
