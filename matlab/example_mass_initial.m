% EXAMPLE_MASS_INITIAL  Compute the Chapter 6 free response using INITIAL.

% numerical data:
m=1;
k=10;
beta=1;
% system definition
A=[0 1;-k/m -beta/m];
B=[0; 1/m];
C=[1 0];
D=0;
sys=ss(A,B,C,D);
% time axis
t=0:.05:10;
% initial conditions
x0=[1 0]';
% compute free response
[y,T,X] = initial(sys,x0,t);
X=X';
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
