function [A, target, reachable, certain] = hitting_system(P, Y)
% Prepare the first-step equations shared by HITPROB and HITTIME.
validateattributes(P, {'numeric','logical'}, {'2d','square','nonempty','real','finite','nonnegative'});
n = size(P,1);
unitRoundoff = eps;
if isa(P,'single')
    unitRoundoff = double(eps('single'));
end
P = double(P);
if any(abs(sum(P,1) - 1) > 10*n*unitRoundoff)
    error('The entries in each column of P must sum to one.');
end
if islogical(Y)
    if ~isvector(Y) || numel(Y) ~= n
        error('A logical target mask must have one entry per state.');
    end
    target = Y(:);
else
    target = false(n,1);
    if ~isempty(Y)
        validateattributes(Y, {'numeric'}, {'vector','real','integer','>=',1,'<=',n});
        target(Y) = true;
    end
end

% A finite chain can miss the target forever with positive probability
% exactly when it can enter a state with no path to the target, before
% visiting any target state. Both questions use graph reachability.
reachable = predecessors(P, target, true(n,1));
certain = ~predecessors(P, ~reachable, ~target);

% Form I-P.' using the off-diagonal column sum for 1-P(j,j).
% This retains small exit probabilities from a state with a long sojourn.
P(1:n+1:end) = 0;
A = diag(sum(P,1)) - P.';
end

function reached = predecessors(P, start, allowed)
% Follow positive-probability edges backwards from the starting set.
reached = start;
front = start;
while any(front)
    front = any(P(front,:) > 0,1).' & allowed & ~reached;
    reached = reached | front;
end
end
