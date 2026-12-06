function k = hittime(P, Y)
%HITTIME Expected number of steps to first enter a target set.
%   k = HITTIME(P,Y) returns the mean entrance time for each initial state
%   of a finite Markov chain. Column j of P gives the probabilities of
%   moving from j. Supply Y as state indices or as a logical mask.
%   A start in Y takes zero steps. An initial state with any positive
%   probability of missing Y forever has an infinite mean entrance time.
%
%   Example: a fair game ends when either player holds all four chips.
%     P = [1 .5 0 0 0; 0 0 .5 0 0; 0 .5 0 .5 0; 0 0 .5 0 0; 0 0 0 .5 1];
%     k = hittime(P,[1 5]);   % [0; 3; 4; 3; 0] steps until the game ends
%     k = hittime(P,1);       % [0; Inf; Inf; Inf; Inf] for player A's ruin
%
%   See also HITPROB.
[A, target, ~, certain] = hitting_system(P,Y);
k = inf(size(target));
k(target) = 0;
interior = certain & ~target;
if any(interior)
    k(interior) = A(interior,interior) \ ones(nnz(interior),1);
end
end
