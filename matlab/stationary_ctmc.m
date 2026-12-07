% STATIONARY_CTMC  Availability of the repairable component in Chapter 19.
% Columns correspond to the current state: up (U, operational) or down (D, failed).
failureRate = 1;
repairRate = 9;
Q = [-failureRate  repairRate;
      failureRate -repairRate];
v = null(Q);
% This irreducible chain has a one-dimensional null space.
v = v/sum(v)    % [0.9; 0.1] at an arbitrary observation time
