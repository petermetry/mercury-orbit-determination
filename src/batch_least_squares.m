function fit = batch_least_squares(obs, c, use)
%BATCH_LEAST_SQUARES  Iterated weighted least squares with a priori information.
%
% use = [1 1]: range and range-rate (default), [1 0]: range only, [0 1]: range-rate only.
% Stops when no component changes by more than 1 % of its uncertainty.

if nargin < 3, use = [1, 1]; end
W0 = diag(1 ./ c.sigma0.^2);
w  = use(:) ./ c.sigma_obs.^2;
x  = c.x0;
fit.states = x;

for k = 1:20
    Y      = propagate(@(t, y) orbit_rates(y, c), 0, obs.t, [x; reshape(eye(6), 36, 1)]);
    [z, H] = range_and_rate(Y, c);
    e      = [obs.range, obs.rate] - z;

    L = W0;                                      % normal matrix
    b = W0 * (c.x0 - x);
    for i = 1:numel(obs.t)
        L = L + H(:, :, i)' * diag(w) * H(:, :, i);
        b = b + H(:, :, i)' * (w .* e(i, :)');
    end

    D  = diag(1 ./ sqrt(diag(L)));               % scaling: the units differ by ten orders
    P  = D * inv(D*L*D) * D;                     %#ok<MINV>
    P  = (P + P') / 2;
    dx = D * ((D*L*D) \ (D*b));
    x  = x + dx;

    change = max(abs(dx) ./ sqrt(diag(P)));
    fit.residuals(:, :, k) = e;
    fit.history(k, :)      = [sqrt(mean(e.^2, 1)), change];
    fit.states(:, k+1)     = x;
    if change < 0.01, break, end
end

fit.x     = x;
fit.P     = P;
fit.sigma = sqrt(diag(P));
end
