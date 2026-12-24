function [altitude, sigma] = altitude_and_sigma(Y, P, c)
%ALTITUDE_AND_SIGMA  Altitude and its 1-sigma uncertainty along the orbit.
%
% P is the covariance of the state at t = 0. It is carried forward with the
% transition matrix in Y and projected on the radial direction.

r        = sqrt(sum(Y(:, 1:2).^2, 2));
altitude = r - c.R;
sigma    = zeros(size(r));
for i = 1:numel(r)
    g        = [Y(i, 1:2)/r(i), 0, 0, 0, 0] * reshape(Y(i, 7:42), 6, 6);
    sigma(i) = sqrt(g * P * g');
end
end
