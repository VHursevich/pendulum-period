"""Fit length and linear damping to irregular angle measurements."""

import itertools
from dataclasses import dataclass
from math import degrees, exp, isfinite, log, pi, radians, sqrt
from statistics import median

from motion import track
from period import ratio


@dataclass(frozen=True)
class Estimate:
    length_m: float
    damping_per_s: float
    rms_deg: float
    steps: int
    converged: bool


def initial_length(observations, angle, gravity):
    """Use successive half-periods to estimate a local starting point."""
    crossing = []
    for (t, a), (s, b) in itertools.pairwise(observations):
        if a < 0 <= b or a > 0 >= b:
            crossing.append(t + (s - t) * a / (a - b))
    if len(crossing) < 2:
        raise ValueError("need two zero crossings or an initial length")
    period = 2 * median(b - a for a, b in itertools.pairwise(crossing))
    return gravity * (period / (2 * pi * ratio(angle))) ** 2


def fit(observations, angle, gravity=9.81, initial=None, iterations=40):
    rows = list(observations)
    if (
        len(rows) < 5
        or not all(isfinite(a) for _, a in rows)
        or not 0 < abs(angle) < 180
    ):
        raise ValueError("need five finite observations and a nonzero release angle")
    if not all(isfinite(t) and t >= 0 for t, _ in rows) or any(
        t >= s for (t, _), (s, _) in itertools.pairwise(rows)
    ):
        raise ValueError("observation times must strictly increase")
    if not (isfinite(gravity) and gravity > 0 and iterations >= 1):
        raise ValueError("invalid gravity or iteration count")
    if initial is None:
        initial = initial_length(rows, angle, gravity)
    if not 0.01 <= initial <= 100:
        raise ValueError("supply an initial length in 0.01..100 m")
    times = [t for t, _ in rows]

    def evaluate(u, d):
        score = xx = xy = yy = rx = ry = 0.0
        for (_, a), p in zip(rows, track(times, angle, exp(u), d, gravity)):
            residual = p.angle - radians(a)
            x, y = p.angle_log_length, p.angle_drag
            xx += x * x
            xy += x * y
            yy += y * y
            rx += x * residual
            ry += y * residual
            score += residual**2
        return score, xx, xy, yy, rx, ry

    u, d = log(initial), 0.05
    penalty = 0.001
    state = evaluate(u, d)
    converged = False
    for step in range(1, iterations + 1):
        score, xx, xy, yy, rx, ry = state
        if min(xx, yy) <= 1e-16 or xx * yy - xy**2 <= 1e-12 * xx * yy:
            raise ValueError("measure a wider range of swing phases")
        # Levenberg–Marquardt step with diagonal scaling. If damping would
        # turn negative, solve again along the d=0 boundary.
        a, b = xx * (1 + penalty), yy * (1 + penalty)
        det = a * b - xy**2
        du = (xy * ry - b * rx) / det
        dd = (xy * rx - a * ry) / det
        if d + dd < 0:
            dd = -d
            du = -(rx + xy * dd) / a
        nu = max(log(0.01), min(log(100), u + du))
        nd = min(10, d + dd)
        if max(abs(nu - u), abs(nd - d)) < 1e-9 and penalty < 1:
            converged = True
            break
        candidate = evaluate(nu, nd)
        if candidate[0] < score:
            u, d, state = nu, nd, candidate
            penalty = max(1e-10, penalty / 4)
        else:
            penalty *= 8
    return Estimate(exp(u), d, degrees(sqrt(state[0] / len(rows))), step, converged)
