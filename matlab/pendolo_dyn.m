function xdot = pendolo_dyn(t,x)
%PENDOLO_DYN State equations for the damped simple pendulum.
%   XDOT = PENDOLO_DYN(T,X) returns the angular velocity and acceleration
%   at state X = [angle (rad); angular velocity (rad/s)]. The applied
%   torque is zero. ODE23 supplies T when it calls this function.
%   PENDOLO_SIM sets the global model parameters m, l, beta and g.
%
%   G. Calafiore, 2004

global m l beta g

f = 0;                         % Applied torque (N m)
xdot = [x(2);
        (f - m*g*l*sin(x(1)) - beta*x(2))/(m*l^2)];
end
