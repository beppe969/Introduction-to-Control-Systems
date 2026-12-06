%PENDOLO_SIM Simulate a damped pendulum released from rest at 45 degrees.
%   Run this script with pendolo_dyn.m on the MATLAB path. The first
%   figure shows the state trajectory against time. The second shows
%   the same motion in the phase plane.

% Model parameters for the nonlinear equations in Example 3.1.
global m l beta g
m = 1;                         % Bob mass (kg)
l = 1;                         % Rod length (m)
beta = 0.2;                    % Viscous friction coefficient (N m s/rad)
g = 9.8;                       % Gravitational acceleration (m/s^2)

DT = 0.01;                     % Time between output samples (s)
time = 0:DT:20;
x0 = [pi/4; 0];
options = odeset('RelTol',1e-3,'AbsTol',1e-6);
[T,X] = ode23(@pendolo_dyn,time,x0,options);
% Row k of X contains the state at time T(k).

figure('Name','Pendulum state trajectory');
plot3(T,X(:,1),X(:,2));
xlabel('Time (s)');
ylabel('Angle x_1 (rad)');
zlabel('Angular velocity x_2 (rad/s)');
axis tight
pbaspect([2 1 1]);
[az,el] = view;
view([az+15,el-15]);
box on

figure('Name','Pendulum phase plane');
plot(X(:,1),X(:,2));
xlabel('Angle x_1 (rad)');
ylabel('Angular velocity x_2 (rad/s)');
axis([-1 1 -2.5 2.5]);
