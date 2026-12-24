function [z, H] = range_and_rate(Y, c)
%RANGE_AND_RATE  Computed observables and their partials with respect to the state at t = 0.
%
% Y: one row per observation, state followed by the transition matrix.
% z: n-by-2, range [km] and range-rate [km/s].   H: 2-by-6-by-n.

n    = size(Y, 1);
d    = Y(:, 1:2) - repmat(c.station', n, 1);
v    = Y(:, 3:4);
rho  = sqrt(sum(d.^2, 2));
u    = d ./ [rho, rho];                          % station to spacecraft
rate = sum(u .* v, 2);
z    = [rho, rate];

H = zeros(2, 6, n);
for i = 1:n
    local = zeros(2, 6);                         % partials at the time of the observation
    local(1, 1:2) = u(i, :);
    local(2, 1:2) = (v(i, :) - rate(i)*u(i, :)) / rho(i);
    local(2, 3:4) = u(i, :);
    H(:, :, i) = local * reshape(Y(i, 7:42), 6, 6);
end
end
