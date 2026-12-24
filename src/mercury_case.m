function c = mercury_case()
%MERCURY_CASE  Constants, geometry and a priori state. Units: km, s, kg.
%
% Two-dimensional problem with Mercury at the origin. Sun, Earth and the
% ground station are fixed.

c.AU      = 149597870.70;       % km
c.light   = 299792.458;         % km/s
c.R       = 2440.0;             % radius of Mercury
c.R_earth = 6378.14;

c.s       = [cosd(18); sind(18)];                 % direction from the Sun to Mercury
c.sun     = -0.41 * c.AU * c.s;
c.station = c.sun + [c.AU; 0] + c.R_earth * [cosd(120); sind(120)];

% Solar radiation pressure on the spacecraft at 1 AU, before the factor (1 + Cs)
flux = 1371;                    % W/m^2
area = 5.2;                     % m^2
mass = 1107.25;                 % kg
c.srp     = flux / (1e3*c.light) * area / mass / 1e3;    % km/s^2
c.eclipse = false;              % true: no sunlight in the shadow of Mercury

% State: x, y [km], vx, vy [km/s], GM [km^3/s^2], specular coefficient Cs [-]
c.x0        = [-2840.98; 761.22; -0.853853; -2.802925; 22032.55; 0.083];
c.sigma0    = [0.1; 0.1; 1e-5; 1e-5; 0.5; 0.01];
c.sigma_obs = [1e-3; 1e-7];     % range 1 m, range-rate 0.1 mm/s
end
