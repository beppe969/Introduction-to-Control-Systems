function [Abar,Bbar,Cbar] = ragoss(A,B,C,tol,verb)
% RAGOSS  Extract the reachable and observable subsystem.
%
% [Abar,Bbar,Cbar] = ragoss(A,B,C,tol,verb)
%
% Given the state-space representation (A,B,C), extracts
% the completely reachable and observable subsystem.
%
% A,B,C: original state-space representation
% tol: tolerance used to compute the subspace dimensions
% verb: if verb=0, no informational messages are displayed (default verb=0)
%
% Abar,Bbar,Cbar: completely reachable and observable subsystem.
%
% G. Calafiore, 2004

% default values for tol and verb
if nargin < 4 || isempty(tol), tol = sqrt(eps); end
if nargin < 5 || isempty(verb), verb = 0; end
% Compute the Kalman form for reachability.
[Atil,Btil,Ctil,r,Tr]=kalman_rag(A,B,C,tol);
% Extract the reachable subsystem.
A1=Atil(1:r,1:r); B1=Btil(1:r,:); C1=Ctil(:,1:r);
% Compute the Kalman form for observability.
[Ab,Bb,Cb,ro,To]=kalman_oss(A1,B1,C1,tol);
% Extract the observable subsystem.
Abar=Ab(1:ro,1:ro); Bbar=Bb(1:ro,:); Cbar=Cb(:,1:ro);
if verb
    disp('**************************************************')
    disp(['dimension of the reachable subspace: ',num2str(r)])
    ross=rank(obsv(A,C),tol);
    disp(['dimension of the observable subspace: ',num2str(ross)])
    disp(['dimension of the reachable & observable subspace: ',num2str(ro)])
    disp('Reachable & observable eigenvalues:')
    disp(num2str(eig(Abar)'))
    disp('Unreachable and/or unobservable eigenvalues:')
    lamnro=[eig(Atil(r+1:end,r+1:end)); eig(Ab(ro+1:end,ro+1:end))]';
    disp(num2str(lamnro));
    disp('**************************************************')
end;
