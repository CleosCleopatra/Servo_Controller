function [u,phi]=control_update(phi,theta,e)    % First call gives u at time t=0

% The following lines are only valid for the PD controller
% and therefore need to be generalized for the PID and PIDf controllers

%phi(2)=e;  % e = control error = r-y
phi(fix(length(phi)/2)+1) = e; 
u=0
for i=1:length(phi)
    u=u+phi(i)*theta(i);
end
for i=length(phi):-1:2
    phi(i)=phi(i-1);
end
% Prepare for the next control update
phi(1)=-u;
