% EXAMPLE_RC  Step response of an RC circuit (Chapter 6).

% numerical data:
RC=2;
x0=0;
ubar=3;
% time axis
t=0:.05:20;
% compute x
x=exp(-t/RC)*x0 + ubar*(1-exp(-t/RC));
% plot result
figure
plot(t,x);
xlabel('t')
ylabel('x(t)')
grid on
