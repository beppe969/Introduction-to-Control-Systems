% STATIONARY_DTMC  Stationary weather probabilities from Chapter 18.
% Columns correspond to the current weather: fine (F), rain (R) and snow (S).
P = [0   0.25 0.25;
     0.5 0.5  0.25;
     0.5 0.25 0.5];
n = size(P,1);
v = null(P-eye(n));
% This irreducible chain has a one-dimensional null space.
v = v/sum(v)    % [0.2; 0.4; 0.4]
