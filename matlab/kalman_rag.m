function [Atil,Btil,Ctil,r,T] = kalman_rag(A,B,C,tol,verb)
% KALMAN_RAG  Kalman decomposition with the reachable states first.
%
% function [Atil,Btil,Ctil,r,T] = kalman_rag(A,B,C,tol,verb)
%
% Given the state representation (A,B,C), compute the equivalent
% representation in Kalman form for non-reachability.
%
% A,B,C: original state representation
% tol: tolerance for computing the subspace dimensions (default tol=sqrt(eps))
% verb: if verb=0, no informational messages are displayed (default verb=0)
%
% Atil,Btil,Ctil: state representation in Kalman form for non-reachability
% r: dimension of the reachable subspace
% T: change-of-basis matrix z=Tx that transforms the original system
% (described in the variable x) into the system in Kalman form (in the variable z)
%
% G. Calafiore, 2004

% default values for tol and verb
if nargin < 4 || isempty(tol), tol = sqrt(eps); end
if nargin < 5 || isempty(verb), verb = 0; end
% The subsystem may have no states after the reachability reduction in ragoss.
if isempty(A)
    Atil = A; Btil = B; Ctil = C; r = 0; T = eye(0);
    return
end
% Compute Kalman form through ctrbf:
[Ab,Bb,Cb,Tb,k]=ctrbf(A,B,C,tol);
r=sum(k); % dimension of reachable part
n=size(A,1);
% compute T matrix
E=[zeros(r,n-r) eye(r); eye(n-r) zeros(n-r,r)];
T=E*Tb;
% compute Kalman form in the layout used in the text:
Atil=E*Ab*E';
Btil=E*Bb;
Ctil=Cb*E';
% display information
if verb
    Ar=Atil(1:r,1:r);
    Anr=Atil(r+1:end,r+1:end);
    disp('**************************************************')
    disp(['dimension of reachable subspace: ',num2str(r)])
    disp([num2str(r), ' eigenvalues of the reachable part:'])
    disp(num2str(eig(Ar)'))
    disp([num2str(n-r), ' eigenvalues of the unreachable part:'])
    disp(num2str(eig(Anr)'))
    disp('**************************************************')
end;
