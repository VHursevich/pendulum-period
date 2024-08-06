# A clock at large angles

The familiar small-angle period is short by a factor of about 1.18 when the release angle is 90 degrees. Length and gravity cancel out of the ratio, so the input is just an angle in degrees.

```sh
python3 period.py 5 30 60 90 120
```

Substitution turns the time integral into a complete elliptic integral. The program evaluates its normalized form with composite Simpson quadrature, doubling the panel count until successive estimates agree to within 1e-10. Near 180 degrees convergence becomes slow. +180 and −180 are excluded.

`python3 -m unittest` compares the result to an independent arithmetic-geometric mean calculation.
