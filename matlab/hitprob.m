function h = hitprob(P, Y)
%HITPROB Probability of ever entering a target set in a finite Markov chain.
%   h = HITPROB(P,Y) returns a column vector. The entry h(i) is the
%   probability of visiting Y at some step k >= 0 when starting in i.
%   P(i,j) is the probability of moving from state j to state i. Supply Y
%   as a vector of MATLAB state indices or as a logical mask.
%
%   Example: gambler's ruin in Chapter 18. The third state means two chips.
%     p = 0.4; q = 1-p;
%     P = [1 q 0 0 0; 0 0 q 0 0; 0 p 0 q 0; 0 0 p 0 0; 0 0 0 p 1];
%     h = hitprob(P,1);       % h(3) = 0.6923, probability of losing all chips
%
%   See also HITTIME.
[A, ~, reachable, certain] = hitting_system(P,Y);
h = double(certain);
interior = reachable & ~certain;
if any(interior)
    % Only the states with two possible outcomes have unknown probabilities.
    h(interior) = A(interior,interior) \ sum(double(P(certain,interior)),1).';
end
end
