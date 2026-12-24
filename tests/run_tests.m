function run_tests()
%RUN_TESTS  Checks of the dynamics, the partials and the estimator.
%
% Run it from anywhere: run('tests/run_tests.m') or run_tests.

root = fileparts(fileparts(mfilename('fullpath')));
addpath(fullfile(root, 'src'));

transition_matrix();
closed_orbit();
synthetic_tracking();
occultation(root);
fprintf('all tests passed\n');
end


function transition_matrix()
% The integrated transition matrix agrees with central differences.
c    = mercury_case();
T    = 9000;
Y    = propagate(@(t, y) orbit_rates(y, c), 0, T, [c.x0; reshape(eye(6), 36, 1)]);
Phi  = reshape(Y(7:42), 6, 6);
step = [1e-2; 1e-2; 1e-5; 1e-5; 1e-1; 1e-1];
D    = zeros(6);
for j = 1:6
    e = zeros(6, 1);  e(j) = step(j);
    p = propagate(@(t, y) orbit_rates(y, c), 0, T, c.x0 + e);
    m = propagate(@(t, y) orbit_rates(y, c), 0, T, c.x0 - e);
    D(:, j) = (p - m)' / (2*step(j));
end
worst = max(max(abs(Phi(1:4, :) - D(1:4, :)) ./ repmat(max(abs(D(1:4, :))), 4, 1)));
check(worst < 1e-5, 'transition matrix against central differences: %.1e', worst);
end


function closed_orbit()
% Without sunlight the spacecraft is back at its starting point after one period.
c     = mercury_case();
c.srp = 0;
x     = c.x0;
a     = 1 / (2/norm(x(1:2)) - norm(x(3:4))^2/x(5));
Y     = propagate(@(t, y) orbit_rates(y, c), 0, 2*pi*sqrt(a^3/x(5)), x);
miss  = 1e6 * norm(Y(1:2)' - x(1:2));
check(miss < 1, 'closed orbit without sunlight: misses by %.1e mm', miss);
end


function synthetic_tracking()
% The estimator recovers known states, with errors that match its covariance.
c = mercury_case();
rng(1);
runs  = 12;
value = zeros(1, runs);
for k = 1:runs
    truth     = c.x0 + c.sigma0 .* randn(6, 1);
    obs.t     = (1020:60:7620)';
    Y         = propagate(@(t, y) orbit_rates(y, c), 0, obs.t, [truth; reshape(eye(6), 36, 1)]);
    q         = range_and_rate(Y, c);
    obs.range = q(:, 1) + c.sigma_obs(1) * randn(size(obs.t));
    obs.rate  = q(:, 2) + c.sigma_obs(2) * randn(size(obs.t));
    fit       = batch_least_squares(obs, c);
    value(k)  = nees(fit.x - truth, fit.P);
end
check(mean(value) > 0.4 && mean(value) < 1.8, ...
    'synthetic tracking: squared error over covariance %.2f (1 expected)', mean(value));
end


function value = nees(e, P)
% Normalised estimation error squared per component: 1 on average if P is right.
s     = sqrt(diag(P));
value = (e./s)' * ((P ./ (s*s')) \ (e./s)) / numel(e);
end


function occultation(root)
% No observation was taken while Mercury was in the way, and the gap has the right length.
c    = mercury_case();
obs  = read_observables(fullfile(root, 'data', 'observables.txt'));
fit  = batch_least_squares(obs, c);
Y    = propagate(@(t, y) orbit_rates(y, c), 0, obs.t, fit.x);
seen = ~behind_planet(Y(:, 1:2)', c.station, c.R);
[~, i] = max(diff(obs.t));
edge = [obs.t(i) + 60; obs.t(i+1) - 60];          % the first and last missing observation
Y    = propagate(@(t, y) orbit_rates(y, c), 0, edge, fit.x);
gone = behind_planet(Y(:, 1:2)', c.station, c.R);
check(all(seen) && all(gone), 'the gap in the data is the time behind Mercury');
end


function check(ok, varargin)
text = sprintf(varargin{:});
if ~ok, error('run_tests:failed', 'FAILED  %s', text); end
fprintf('ok  %s\n', text);
end
