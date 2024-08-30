# A clock at large angles

At a release angle of 90°, the swing takes about 18% longer than the small-angle prediction. Using that prediction to infer length from the measured period squares the error factor. Even a perfect stopwatch would give a length about 39% too large.

```sh
python3 period.py 5 30 60 90 120
```

[period.py](period.py) calculates the undamped period divided by 2π√(L/g). Length and gravity cancel. Composite Simpson quadrature doubles the panel count until successive estimates of the normalized elliptic integral differ by less than 10⁻¹⁰. Convergence slows near ±180°, where the period diverges.

## Estimate a pendulum from video timestamps

If you have the angle of the bob in several frames, you can fit the whole motion. The example below synthesizes eight seconds of unevenly spaced observations with 0.2° Gaussian measurement noise.

```sh
python3 experiment.py simulate --angle 70 --length 0.85 --damping 0.08 > angles.csv
python3 experiment.py fit --angle 70 < angles.csv
```

With the default seed I get **0.85003 m** and **0.08008 s⁻¹**, with a residual RMS of **0.210°**. This checks recovery on synthetic data from the same model.

For an observed trace use a CSV with columns `time_s,angle_deg`. Time zero is the release from rest. Measure signed angles from the downward vertical. Supply the actual release angle in degrees with `--angle`. The time column must increase. For a partial swing with fewer than two zero crossings, give a starting length in metres via `--initial`.

## Solver notes

The equation integrated in [motion.py](motion.py) is

```
θ″ + d θ′ + (g / L) sin θ = 0
```

Here *d* multiplies angular velocity directly. A fourth-order Runge–Kutta step evolves the angle, angular velocity and their sensitivities to log length and damping. Steps stop at observation times.

[fit.py](fit.py) seeds the length with the median half-period between zero crossings and uses a damped least-squares update. The search covers 0.01–100 m and damping from 0 to 10 s⁻¹. Gravity defaults to 9.81 m/s². Length and gravity cannot be recovered independently from these angles.

The fit is local. Noisy zero crossings or missed cycles can produce a poor initial guess. Compare residuals from nearby starting lengths. A converged result can still fit the wrong oscillation count. The model omits pivot friction with a constant torque and quadratic air resistance.

Run `python3 -m unittest -v` for the arithmetic-geometric mean cross-check, quarter-turn timing, dissipated energy, finite-difference sensitivity checks and recovery on irregular samples. Python 3.10+ suffices.
