function PB = ErlangB(m, ro)
%ERLANGB Blocking probabilities for an M/M/c/c loss system.
%   PB = ErlangB(m, ro) returns a row vector for c = 1,...,m servers.
%   PB(c) is the probability that an arriving customer finds all c servers
%   busy. The offered load ro is the arrival rate divided by the service
%   rate of one server. ErlangB(0, ro) gives the recursion's initial value 1.
%
%   G. Calafiore, 2004.

validateattributes(m, {'numeric'}, {'real','scalar','finite','integer','nonnegative'});
validateattributes(ro, {'numeric'}, {'real','scalar','finite','nonnegative'});
if m == 0
    PB = 1;
    return
end
PB = zeros(1, m);
previous = 1;
for c = 1:m
    PB(c) = ro * previous / (c + ro * previous);
    previous = PB(c);
end
end
