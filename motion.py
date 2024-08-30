"""Nonlinear pendulum and forward sensitivities. Radians internally."""

from dataclasses import dataclass
from math import ceil, cos, isfinite, radians, sin, sqrt


@dataclass(frozen=True)
class State:
    angle: float
    speed: float
    angle_log_length: float
    angle_drag: float


def derivative(state, k, drag):
    q, v, u, w, r, z = state
    # q'' = -k sin(q) - drag q'. The two sensitivity pairs differentiate
    # that equation with respect to log(length) and drag respectively.
    force = k * sin(q)
    stiffness = k * cos(q)
    return (
        v,
        -force - drag * v,
        w,
        force - stiffness * u - drag * w,
        z,
        -v - stiffness * r - drag * z,
    )


def advance(y, dt, k, drag):
    def stage(slopes, h):
        return derivative(tuple(a + h * b for a, b in zip(y, slopes)), k, drag)

    a = derivative(y, k, drag)
    b = stage(a, dt / 2)
    c = stage(b, dt / 2)
    d = stage(c, dt)
    return tuple(
        value + dt / 6 * (f + 2 * g + 2 * h + i)
        for value, f, g, h, i in zip(y, a, b, c, d)
    )


def track(times, angle, length, drag, gravity=9.81):
    """Yield the state at each requested time after release from rest."""
    if not all(map(isfinite, (length, drag, gravity, angle))) or not (
        0 < length and 0 <= drag and 0 < gravity and abs(angle) < 180
    ):
        raise ValueError("invalid physical parameters")
    k = gravity / length
    # Limit step size by the fastest rate and hit every observation exactly.
    rate = max(1, sqrt(k), drag)
    current = 0
    state = (radians(angle), 0.0, 0.0, 0.0, 0.0, 0.0)
    budget = 200000
    for i, t in enumerate(times):
        if not isfinite(t) or t < current or (i > 0 and t == current):
            raise ValueError("times must be finite, nonnegative and increasing")
        n = ceil((t - current) * rate * 24)
        if n > budget:
            raise ValueError("trajectory too long for the integration budget")
        budget -= n
        if n:
            step = (t - current) / n
            for _ in range(n):
                state = advance(state, step, k, drag)
        current = t
        yield State(state[0], state[1], state[2], state[4])
