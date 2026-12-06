function PC = ErlangC(m, ro)
%ERLANGC Probability that an arrival must wait in a stable M/M/m queue.
%   PC = ErlangC(m, ro) takes the number of servers m and the utilization
%   ro = lam/(m*mu), where lam is the arrival rate and mu is the service
%   rate of one server. The utilization must lie in [0,1).
%
%   See also ErlangB, mmm.

validateattributes(m, {'numeric'}, {'real','scalar','finite','integer','positive'});
validateattributes(ro, {'numeric'}, {'real','scalar','finite','nonnegative','<',1});
blocking = ErlangB(m-1, m*ro);
weightedBlocking = ro * blocking(end);
PC = weightedBlocking / (1 - ro + weightedBlocking);
end
