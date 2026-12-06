function P = cmd_embedded(Q)
%CMD_EMBEDDED Transition matrix of the jump chain of a finite CTMC.
%   P = CMD_EMBEDDED(Q) takes a continuous-time generator in the book's
%   column convention. For i different from j, Q(i,j) is the rate of
%   jumping from j to i. Each column sums to zero. At an absorbing state j
%   we set P(j,j) = 1, so that the discrete chain stays there indefinitely.
%
%   Example from Chapter 19:
%     Q = [-4 2 2; 1 -2 4; 3 0 -6];
%     P = cmd_embedded(Q);   % [0 1 1/3; 1/4 0 2/3; 3/4 0 0]
validateattributes(Q, {'numeric'}, {'2d','square','nonempty','real','finite'});
unitRoundoff = eps;
if isa(Q,'single')
    unitRoundoff = double(eps('single'));
end
Q = double(Q);
n = size(Q,1);
exitRate = -diag(Q);
P = Q;
P(1:n+1:end) = 0;
if any(P(:) < 0) || any(exitRate < 0)
    error('Off-diagonal rates must be nonnegative and diagonal entries nonpositive.');
end
if any(abs(sum(P,1).' - exitRate) > (10*n*unitRoundoff) * exitRate)
    error('Each column of the generator must sum to zero.');
end
for j = 1:n
    if exitRate(j) > 0
        P(:,j) = P(:,j) / exitRate(j);
    else
        P(j,j) = 1;
    end
end
end
