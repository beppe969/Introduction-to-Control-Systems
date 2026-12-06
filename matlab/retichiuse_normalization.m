function g = retichiuse_normalization(lam, mu, M, mult)
%RETICHIUSE_NORMALIZATION Normalizing constants for a closed M/M/m network.
%   g = retichiuse_normalization(lam, mu, M, mult) takes the relative
%   throughputs lam, the per-server service rates mu, and the total
%   population M. mult gives the number of servers at each station and
%   defaults to one per station. The throughput ratios may use any common
%   scale. Use the same scale for all subsequent product-form calculations.
%
%   g(n+1,k) is the normalizing constant for n customers at the first k
%   stations. Thus g(M+1,end) is the constant for the entire network.
%
%   Example with throughputs obtained from the routing matrix:
%     R = [0 .5 .5; .2 0 .8; .4 .6 0].';
%     lam = null(eye(3)-R); lam = lam/lam(1);
%     g = retichiuse_normalization(lam, [1 .5 .2], 4);
%
%   Example from Chapter 20:
%     R = [0 .2 1; .6 0 0; .4 .8 0];
%     lam = [1 .6 .88];       % R*lam.' = lam.'
%     g = retichiuse_normalization(lam, [1 .5 1.2], 4);
%
%   G. Calafiore, 2007.

stations = numel(mu);
if nargin < 4, mult = ones(1,stations); end
validateattributes(mu, {'numeric'}, {'real','vector','finite','positive'});
validateattributes(lam, {'numeric'}, {'real','vector','numel',stations,'finite','nonnegative'});
validateattributes(M, {'numeric'}, {'real','scalar','finite','integer','nonnegative'});
validateattributes(mult, {'numeric'}, {'real','vector','numel',stations,'finite','integer','positive'});

u = lam(:)./mu(:);
g = ones(M+1,stations);
for k = 1:stations
    % Going from j-1 to j customers gives a weight ratio u(k)/min(j,m_k).
    weights = ones(M+1,1);
    for j = 1:M
        weights(j+1) = weights(j) * (u(k)/min(j,mult(k)));
    end
    if k == 1
        g(:,1) = weights;
    else
        for n = 1:M
            g(n+1,k) = weights(1:n+1).' * g(n+1:-1:1,k-1);
        end
    end
end
end
