function [L,Ao]=ossplace(A,C,tol)
% OSSPLACE  Assign the observable poles of a state observer interactively.
%
% function [L,Ao]=ossplace(A,C,tol)
%
% Given the LTI system x_+ = Ax + Bu; y=Cx
% this interactive routine computes
% the observer gain L
% for systems that are not necessarily observable.
%
% INPUTS:
% A: state matrix, dimensions n x n
% C: output matrix, dimensions ny x n
% tol: tolerance used in rank computation (default: sqrt(eps))
%
% RETURNS:
% L: observer gain
% Ao=A-LC: dynamic matrix of the error system
%
% G. Calafiore, 2004

% default value for tol
if nargin < 3 || isempty(tol), tol = sqrt(eps); end
[ny,n]=size(C);
B=zeros(n,1);
% determine the dual system
Ad=A';
Bd=C';
Cd=B';
%
% Compute Kalman reachability form on the dual system
[Atil,Btil,Ctil,r,T]=kalman_rag(Ad,Bd,Cd,tol);
% r: dimension of the reachable part of the dual (= observable part of the primal)
% extract reachable subsystem
A1=Atil(1:r,1:r);
B1=Btil(1:r,:);
% matrix of the non-reachable part:
A2=Atil(r+1:end,r+1:end);
%
disp('**************************************************')
disp([num2str(r), ' eigenvalues of the observable part:'])
disp(num2str(eig(A1)'))
disp([num2str(n-r), ' eigenvalues of the unobservable part:'])
disp(num2str(eig(A2)'))
disp('**************************************************')
disp(['You can reposition ', num2str(r),' eigenvalues']);
if r == 0
    L = zeros(n,ny);
    Ao = A;
    return
end
choice = input('Enter 1 for polynomial coefficients or 2 for the desired poles: ');
if isequal(choice,1)
    coeff = input(sprintf('Enter the %d coefficients in descending powers: ', r+1));
    if ~isvector(coeff) || numel(coeff) ~= r+1 || coeff(1) == 0
        error('Enter a polynomial of degree %d with a nonzero leading coefficient.', r)
    end
    Pc = roots(coeff);
elseif isequal(choice,2)
    Pc = input(sprintf('Enter a vector with %d desired poles: ', r));
else
    error('Choose 1 for a polynomial or 2 for a vector of poles.')
end
if ~isvector(Pc) || numel(Pc) ~= r
    error('Enter exactly %d desired poles.', r)
end
% compute matrix K
Kt1=place(A1,B1,Pc);
% complete the feedback matrix on the dual system
Kt=[Kt1 zeros(ny,n-r)];
% transform back to the original coordinates
K=Kt*T;
% return the observer gain
L=K';
Ao=A-L*C;
% Check:
disp('**************************************************')
disp('Eigenvalues of A-L*C:')
disp(num2str(eig(Ao)'))
disp('**************************************************')
