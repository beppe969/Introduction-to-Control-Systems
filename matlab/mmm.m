function [pix, N, S, Pc] = mmm(lam, mu, m, x)
%MMM Stationary state probabilities and mean values for an M/M/m queue.
%   [pix, N, S, Pc] = mmm(lam, mu, m, x) takes the arrival rate lam,
%   service rate mu of one server, number of servers m (default 1), and
%   number of customers x in the system (default 0).
%
%   pix is the stationary probability of x customers, N is the mean number
%   in the system, S is the mean sojourn time, and Pc is the probability
%   that an arrival must wait. At zero load, S is one mean service time.
%
%   G. Calafiore, 2004.

if nargin < 3, m = 1; end
if nargin < 4, x = 0; end
validateattributes(lam, {'numeric'}, {'real','scalar','finite','nonnegative'});
validateattributes(mu, {'numeric'}, {'real','scalar','finite','positive'});
validateattributes(m, {'numeric'}, {'real','scalar','finite','integer','positive'});
validateattributes(x, {'numeric'}, {'real','scalar','finite','integer','nonnegative'});
ro = lam/m/mu;
if ro >= 1
    error('mmm:Unstable', 'A stationary distribution requires lam < m*mu.');
end
if m == 1
    pix = (1-ro) * ro^x;
    Pc = ro;
    S = 1 / (mu*(1-ro));
    N = ro / (1-ro);
elseif lam == 0
    pix = double(x == 0);
    N = 0;
    S = 1/mu;
    Pc = 0;
else
    % States 0,...,m-1 have weights (lam/mu)^i/i!. From state m on,
    % successive weights have ratio ro. Scale before summing the weights.
    i = 0:m;
    logWeights = i*log(m*ro) - gammaln(i+1);
    logTail = logWeights(end) - log1p(-ro);
    logTerms = [logWeights(1:end-1), logTail];
    scale = max(logTerms);
    logNormalizer = scale + log(sum(exp(logTerms-scale)));
    if x < m
        pix = exp(logWeights(x+1) - logNormalizer);
    else
        pix = exp(logWeights(end) - logNormalizer + (x-m)*log(ro));
    end
    Pc = exp(logTail - logNormalizer);
    N = m*ro + Pc*ro/(1-ro);
    S = N/lam;
end
end
