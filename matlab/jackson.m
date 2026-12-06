function [lam, ro, Nmean, Tmean, Nstation, Tstation, px] = jackson(R, mu, gam, mult, x)
%JACKSON Solve an open Jackson network of M/M/m stations.
%   [lam, ro, Nmean, Tmean, Nstation, Tstation, px] = ...
%       jackson(R, mu, gam, mult, x)
%   R(i,j) is the probability that a customer leaving station j goes to i.
%   mu gives the service rate of one server at each station. gam gives the
%   external arrival rates. mult gives the server counts (default all 1).
%   x gives the requested occupancy at each station (default all 0).
%
%   lam is the column of station throughputs. ro is the row of server
%   utilizations. Nmean is the mean number of customers in the network.
%   Tmean is the mean time from entry to exit (NaN for zero external flow).
%   Nstation and Tstation are row vectors of the corresponding station
%   means. px(i) is the marginal probability of x(i) customers at station i.
%   The joint probability of the configuration x is prod(px).
%
%   Example from Chapter 20 (rates per hour):
%     R = [0 .6 .6; .8 0 0; .2 0 0];
%     [lam, ro, N, T] = jackson(R, [70 50 100], [20 0 0], [2 1 1]);
%
%   G. Calafiore, 2000. See also mmm.

stations = numel(mu);
if nargin < 4, mult = ones(1,stations); end
if nargin < 5, x = zeros(1,stations); end
validateattributes(mu, {'numeric'}, {'real','vector','finite','positive'});
validateattributes(gam, {'numeric'}, {'real','vector','numel',stations,'finite','nonnegative'});
validateattributes(mult, {'numeric'}, {'real','vector','numel',stations,'finite','integer','positive'});
validateattributes(x, {'numeric'}, {'real','vector','numel',stations,'finite','integer','nonnegative'});
validateattributes(R, {'numeric'}, {'real','size',[stations stations],'finite','nonnegative'});
if any(sum(R,1) > 1 + stations*eps)
    error('jackson:Routing', 'Routing probabilities out of each station must sum to at most one.');
end
flowMatrix = eye(stations) - R;
if rcond(flowMatrix) == 0
    error('jackson:ClosedClass', 'Check that customers can leave the network from every station.');
end
lam = flowMatrix \ gam(:);
ro = lam.' ./ (mu(:).' .* mult(:).');
if any(ro >= 1 | ro < 0)
    error('jackson:Unstable', 'A stationary network requires every utilization to be in [0,1).');
end

% Jackson's product form gives the marginal law of each node as M/M/m.
Nstation = zeros(1,stations);
Tstation = zeros(1,stations);
px = zeros(1,stations);
for i = 1:stations
    [px(i), Nstation(i), Tstation(i)] = mmm(lam(i), mu(i), mult(i), x(i));
end
Nmean = sum(Nstation);
if sum(gam) > 0
    Tmean = Nmean / sum(gam);
else
    Tmean = NaN;
end
end
