% EXAMPLE_MASS  Free response of a mass-spring-damper system (Chapter 6).

% time axis
t=0:.05:10;
% compute free response
X= 2*( [0.5; 0]*(cos(3.1225*t).*exp(-0.5*t)) - ...
        [-0.0801; 1.6013]*(sin(3.1225*t).*exp(-0.5*t)) );
% plot results
figure
subplot(211)
plot(t,X(1,:)), grid on
xlabel('t')
ylabel('position: x_1(t)')
subplot(212)
plot(t,X(2,:)), grid on
xlabel('t')
ylabel('velocity: x_2(t)')
