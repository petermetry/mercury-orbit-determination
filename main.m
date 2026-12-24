% Orbit determination of a Mercury orbiter from range and range-rate.
%
% Run this file in MATLAB or GNU Octave. It prints the tables, draws the
% plots and writes the numbers to results/.

clear; clc; close all
root = fileparts(mfilename('fullpath'));
addpath(fullfile(root, 'src'));
out = fullfile(root, 'results');
if ~exist(out, 'dir'), mkdir(out); end

c   = mercury_case();
obs = read_observables(fullfile(root, 'data', 'observables.txt'));

%% Estimate the state with both observables, then with one at a time
both       = batch_least_squares(obs, c, [1 1]);
range_only = batch_least_squares(obs, c, [1 0]);
rate_only  = batch_least_squares(obs, c, [0 1]);

fid = fopen(fullfile(out, 'summary.txt'), 'w');
say = @(varargin) [fprintf(varargin{:}), fprintf(fid, varargin{:})];

say('%d pairs of range and range-rate, t = %g to %g s\n\n', numel(obs.t), obs.t(1), obs.t(end));
say('iteration   rms range [km]   rms range-rate [km/s]   largest change / sigma\n');
for k = 1:size(both.history, 1)
    say('%6d %18.4e %21.4e %23.2e\n', k, both.history(k, :));
end

name = {'x [km]', 'y [km]', 'vx [km/s]', 'vy [km/s]', 'GM [km^3/s^2]', 'Cs [-]'};
say('\n%-15s %15s %18s %12s %12s %12s\n', 'state at t = 0', 'a priori', 'estimate', ...
    'sigma', 'range only', 'rate only');
for i = 1:6
    say('%-15s %15.6f %18.9f %12.2e %12.2e %12.2e\n', name{i}, c.x0(i), both.x(i), ...
        both.sigma(i), range_only.sigma(i), rate_only.sigma(i));
end

%% Orbit, altitude and its uncertainty; the same orbit with eclipses
t    = (0:30:obs.t(end))';
Y    = propagate(@(t, y) orbit_rates(y, c), 0, t, [both.x; reshape(eye(6), 36, 1)]);
[altitude, sigma] = altitude_and_sigma(Y, both.P, c);

c_ecl = c;  c_ecl.eclipse = true;
Ye   = propagate(@(t, y) orbit_rates(y, c_ecl), 0, t, both.x);
change = sqrt(sum(Ye(:, 1:2).^2, 2)) - sqrt(sum(Y(:, 1:2).^2, 2));

hidden = behind_planet(Y(:, 1:2)', c.station, c.R)';   % Mercury between spacecraft and Earth
shadow = behind_planet(Y(:, 1:2)', c.sun, c.R)';       % Mercury between spacecraft and Sun

a = 1 / (2/norm(both.x(1:2)) - norm(both.x(3:4))^2/both.x(5));
say('\nsemi-major axis %.1f km, period %.1f min, altitude %.0f to %.0f km\n', a, ...
    2*pi*sqrt(a^3/both.x(5))/60, min(altitude), max(altitude));
say('altitude uncertainty (1 sigma): %.1f to %.1f cm\n', 1e5*min(sigma), 1e5*max(sigma));
say('altitude change if sunlight stops in the shadow: %.2f to %.2f m\n', 1e3*min(change), 1e3*max(change));

% The gap in the data against the time Mercury is in the way
[~, i] = max(diff(obs.t));
tg  = (obs.t(i):obs.t(i+1))';
Yg  = propagate(@(t, y) orbit_rates(y, c), 0, tg, both.x);
tg  = tg(behind_planet(Yg(:, 1:2)', c.station, c.R));
say('gap in the data: %g to %g s (%.0f min)\n', obs.t(i), obs.t(i+1), (obs.t(i+1) - obs.t(i))/60);
say('Mercury hides the spacecraft from Earth from %g to %g s\n', tg(1), tg(end));

% Can the tracking data tell whether the Sun was shut off in the shadow?
shut = batch_least_squares(obs, c_ecl);
say('\nresiduals with sunlight all the time:  %.3f m, %.4f mm/s\n', [1e3 1e6] .* both.history(end, 1:2));
say('residuals with eclipses in the model:  %.3f m, %.4f mm/s\n', [1e3 1e6] .* shut.history(end, 1:2));
fclose(fid);

%% Files for the figures and animations
write_csv(fullfile(out, 'orbit.csv'), ...
    't_s,x_km,y_km,altitude_km,sigma_altitude_km,eclipse_change_km,hidden_from_earth,in_shadow', ...
    [t, Y(:, 1:2), altitude, sigma, change, hidden, shadow]);
n = size(both.residuals, 3);
write_csv(fullfile(out, 'residuals.csv'), ['t_s', sprintf(',range_km_%d,rate_kms_%d', [1; 1] * (0:n-1))], ...
    [obs.t, reshape(both.residuals, [], 2*n)]);
write_csv(fullfile(out, 'states.csv'), 'x_km,y_km,vx_kms,vy_kms,GM_km3s2,Cs', both.states');
write_csv(fullfile(out, 'covariance.csv'), 'x,y,vx,vy,GM,Cs', both.P);

%% Plots
h = t/3600;
figure('Name', 'Altitude');
subplot(2, 1, 1); plot(h, altitude); grid on
ylabel('altitude [km]'); title('Altitude above Mercury')
subplot(2, 1, 2); plot(h, 1e5*sigma); grid on
xlabel('time [h]'); ylabel('1 \sigma [cm]'); title('Uncertainty of the altitude')

figure('Name', 'Eclipses');
plot(h, 1e3*change, h, 1e3*sigma, '--', h, -1e3*sigma, '--'); grid on
xlabel('time [h]'); ylabel('[m]'); title('Altitude change when sunlight stops in the shadow')
legend('change', '1 \sigma of the estimate', 'Location', 'southwest')

figure('Name', 'Residuals');
subplot(2, 1, 1); plot(obs.t/3600, 1e5*both.residuals(:, 1, end), '.'); grid on
ylabel('range [cm]'); title('Residuals after the last iteration')
subplot(2, 1, 2); plot(obs.t/3600, 1e6*both.residuals(:, 2, end), '.'); grid on
xlabel('time [h]'); ylabel('range-rate [mm/s]')
