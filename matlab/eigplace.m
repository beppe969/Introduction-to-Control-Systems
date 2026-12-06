function [K,Acc]=eigplace(A,B,tol)
% EIGPLACE  Assign the reachable poles by interactive state feedback.
%
% function [K,Acc]=eigplace(A,B,tol)
%
% Given the LTI system x_+ = Ax + Bu,
% this interactive function computes the feedback gain K
% for systems that are not necessarily reachable.
%
% DATA:
% A: state matrix, of size n x n
% B: input matrix, of size n x nu
% tol: tolerance used in rank computations (default: sqrt(eps))
%
% RETURNS:
% K: feedback gain
% Acc=A-BK: closed-loop dynamic matrix.
%
% G. Calafiore, 2004

% default values for tol
if nargin < 3 || isempty(tol), tol = sqrt(eps); end
[n,nu]=size(B);
C=zeros(1,n);
%
% Compute Kalman reachability form
[Atil,Btil,Ctil,r,T]=kalman_rag(A,B,C,tol);
% r: dimension of the reachable part
% extract reachable subsystem
A1=Atil(1:r,1:r);
B1=Btil(1:r,:);
% matrix of the unreachable part:
A2=Atil(r+1:end,r+1:end);
%
disp('**************************************************')
disp([num2str(r), ' Eigenvalues of the reachable part:'])
disp(num2str(eig(A1)'))
disp([num2str(n-r), ' Eigenvalues of the unreachable part:'])
disp(num2str(eig(A2)'))
disp('**************************************************')
disp(['You can reposition ', num2str(r),' eigenvalues']);
if r == 0
    K = zeros(nu,n);
    Acc = A;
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
% compute matrix Kb
Kt1=place(A1,B1,Pc);
% complete the feedback matrix
Kt=[Kt1 zeros(nu,n-r)];
% map back to the original coordinates
K=Kt*T;
Acc=A-B*K;
% Verification:
disp('**************************************************')
disp('Eigenvalues of A-B*K:')
disp(num2str(eig(Acc)'))
disp('**************************************************')
