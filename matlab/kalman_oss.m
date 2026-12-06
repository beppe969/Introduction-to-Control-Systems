function [Atil,Btil,Ctil,r,T] = kalman_oss(A,B,C,tol,verb)
% KALMAN_OSS  Kalman decomposition with the observable states first.
%
% function [Atil,Btil,Ctil,r,T] = kalman_oss(A,B,C,tol,verb)
%
% Given the state-space representation (A,B,C), computes the equivalent
% representation in Kalman canonical form for non-observability.
%
% A,B,C: original state-space representation
% tol: tolerance used to compute the subspace dimensions
% verb: if verb=0, no informational messages are displayed (default verb=0)
%
% Atil,Btil,Ctil: state-space representation in Kalman form for non-observability
% r: dimension of the observable subspace
% T: change-of-basis matrix z=Tx that transforms the original system
% (described in the variable x) into the system in Kalman form
% (described in the variable z)
%
% G. Calafiore, 2004

% default values for tol and verb
if nargin < 4 || isempty(tol), tol = sqrt(eps); end
if nargin < 5 || isempty(verb), verb = 0; end
% Compute Kalman form for non-reachability on the dual system:
[Ab,Bb,Cb,r,Tb] = kalman_rag(A',C',B',tol,0);
n=size(A,1);
% Re-dualize the system
Atil=Ab'; Btil=Cb'; Ctil=Bb';
% change-of-basis matrix:
T=(inv(Tb))';
%
% display information
if verb
    Ao=Atil(1:r,1:r);
    Ano=Atil(r+1:end,r+1:end);
    disp('**************************************************')
    disp(['dimension of the observable subspace: ',num2str(r)])
    disp([num2str(r), ' eigenvalues of the observable part:'])
    disp(num2str(eig(Ao)'))
    disp([num2str(n-r), ' eigenvalues of the unobservable part:'])
    disp(num2str(eig(Ano)'))
    disp('**************************************************')
end;
