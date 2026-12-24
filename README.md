# Orbit determination of a Mercury orbiter

A ground station on Earth measures the distance to a spacecraft around Mercury (range) and, from the Doppler shift, how fast that distance changes (range-rate). From 222 such pairs over almost two orbits, this project estimates the position and velocity of the spacecraft, the gravitational parameter GM of Mercury and the reflectivity of the spacecraft. The method is an iterated weighted least-squares fit, written in MATLAB.

The case is modelled on ESA's Mercury Planetary Orbiter, part of BepiColombo. It is a two-dimensional problem with simulated tracking data.

![The orbit around Mercury with the line of sight to Earth](figures/tracking.gif)

*Four and a half hours in 14 seconds. The signal stops whenever Mercury is in the way.*

## Results

| State at t = 0 | a priori | estimate | 1 sigma |
|---|---:|---:|---:|
| x [km] | -2840.98 | -2841.118408 | 0.000027 |
| y [km] | 761.22 | 761.275445 | 0.000059 |
| vx [km/s] | -0.853853 | -0.853849779 | 0.000000043 |
| vy [km/s] | -2.802925 | -2.802937314 | 0.000000021 |
| GM of Mercury [km³/s²] | 22032.55 | 22031.77987 | 0.00024 |
| specular coefficient Cs | 0.083 | 0.095 | 0.008 |

The position is known to 3 and 6 cm and GM to one part in 10⁸. The reflectivity gains little: its uncertainty only drops from 0.010 to 0.008.

![Residuals before and after each correction](figures/residuals.gif)

*Observed minus computed. The a priori orbit is 5.6 km off (rms). Two corrections bring the misfit down to the noise: 11 cm in range and 0.02 mm/s in range-rate.*

**Doppler does nearly all the work.** Range-rate alone gives the position to 3 and 6 cm, the same as both observables together. Range alone gives 20 and 46 cm. The two accuracies, 1 m and 0.1 mm/s, have a ratio of 10 000 s, while the orbit needs only 1360 s to turn by one radian. In that time a velocity error of 0.1 mm/s grows to 14 cm, far less than the 1 m of the range. In [galileo-ekf-orbit-determination](https://github.com/petermetry/galileo-ekf-orbit-determination) the ratio is 10 s, and there the range wins.

**The 33-minute gap is Mercury itself.** No data arrive between 7620 and 9600 s. The estimated orbit puts the spacecraft behind the planet from 7661 to 9556 s, which covers exactly the missing observations.

**Eclipses matter at this accuracy.** The dynamic model keeps the sunlight on all the time. If it stops in Mercury's shadow, the altitude changes by up to 0.87 m, thirty times the uncertainty of 3 cm. The tracking data can tell the two models apart: with eclipses the residuals grow from 0.11 to 0.34 m and from 0.02 to 0.13 mm/s, so these data were simulated with the Sun always on.

![Altitude, its uncertainty and the effect of eclipses](figures/altitude.png)

## Method

The forces are the point-mass gravity of Mercury and solar radiation pressure along the fixed direction from the Sun to Mercury:

```math
\ddot{\mathbf r} = -\frac{GM}{r^3}\,\mathbf r + \frac{\Phi}{c}\left(\frac{1\ \mathrm{AU}}{d}\right)^2 \frac{A}{m}\,(1+C_s)\,\hat{\mathbf s}
```

The 6 x 6 state transition matrix is integrated together with the orbit (`ode113`, tolerance 1e-13) and carries the partials of every observation back to t = 0. Each iteration solves the normal equations with the a priori values as extra observations:

```math
\Delta\mathbf x = \Big(P_0^{-1} + \sum_i H_i^\top R^{-1} H_i\Big)^{-1}\Big(P_0^{-1}(\mathbf x_0-\mathbf x) + \sum_i H_i^\top R^{-1}\mathbf e_i\Big), \qquad H_i = \tilde H_i\,\Phi(t_i, 0)
```

It stops when no component moves by more than 1 % of its uncertainty, which takes three iterations.

## Run it

```matlab
main                         % tables, plots and results/
run('tests/run_tests.m')
```

Both run in a few seconds, in MATLAB or GNU Octave. GitHub runs them in MATLAB at every push. The figures and animations are drawn from `results/` in Python:

```bash
pip install -r graphics/requirements.txt
python graphics/figures.py
python graphics/animate.py          # needs ffmpeg
```

The tests compare the transition matrix with finite differences, check that the orbit closes when the sunlight is off, and fit twelve synthetic data sets to see that the errors are as large as the covariance says. The last one checks the gap in the data against the estimated orbit.

| file | purpose |
|---|---|
| `src/batch_least_squares.m` | the estimator |
| `src/orbit_rates.m` | equations of motion and transition matrix |
| `src/range_and_rate.m` | computed observables and their partials |
| `src/behind_planet.m` | is the Sun or the Earth hidden by Mercury? |
| `src/mercury_case.m` | constants, geometry, a priori values |
| `data/observables.txt` | time [s], range [km], range-rate [km/s] |

## Limits

Sun, Earth, Mercury and the ground station stand still. Light time, the media along the signal path, Mercury's oblateness and the pull of the Sun are left out. The accuracies used for the weights (1 m, 0.1 mm/s) are five to ten times larger than the noise in the data, so the uncertainties above are on the cautious side.
