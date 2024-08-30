import math
import unittest

from fit import fit
from motion import track
from period import ratio


class Motion(unittest.TestCase):
    def test_exact_period_from_quadrature(self):
        for angle in [10, 90, 145]:
            length = 1.3
            period = 2 * math.pi * math.sqrt(length / 9.81) * ratio(angle)
            quarter, half, end = track(
                [period / 4, period / 2, period], angle, length, 0
            )
            self.assertAlmostEqual(quarter.angle, 0, places=6)
            self.assertAlmostEqual(half.angle, -math.radians(angle), places=6)
            self.assertAlmostEqual(end.angle, math.radians(angle), places=6)

    def test_energy_decay(self):
        previous = math.inf
        for s in track([i * 0.04 for i in range(120)], 80, 0.5, 0.1):
            energy = s.speed**2 / 2 + 9.81 / 0.5 * (1 - math.cos(s.angle))
            self.assertLessEqual(energy, previous + 1e-10)
            previous = energy

    def test_sensitivities_against_finite_difference(self):
        def at(u, d):
            return next(track([1.37], 65, math.exp(u), d))

        state = at(0, 0.1)
        h = 1e-5
        dx = (at(h, 0.1).angle - at(-h, 0.1).angle) / (2 * h)
        dy = (at(0, 0.1 + h).angle - at(0, 0.1 - h).angle) / (2 * h)
        self.assertAlmostEqual(state.angle_log_length, dx, places=6)
        self.assertAlmostEqual(state.angle_drag, dy, places=6)

    def test_fit_noisy_irregular_samples(self):
        times = [(i + 0.1 * math.sin(i)) / 17 for i in range(120)]
        values = track(times, -55, 1.21, 0.06)
        data = [
            (t, math.degrees(s.angle) + 0.3 * math.sin(13 * t))
            for t, s in zip(times, values)
        ]
        result = fit(data, -55)
        self.assertTrue(result.converged)
        self.assertAlmostEqual(result.length_m, 1.21, places=3)
        self.assertAlmostEqual(result.damping_per_s, 0.06, places=3)

    def test_undamped_boundary(self):
        times = [i / 20 for i in range(100)]
        result = fit(
            [(t, math.degrees(s.angle)) for t, s in zip(times, track(times, 35, 1, 0))],
            35,
        )
        self.assertTrue(result.converged)
        self.assertLess(result.damping_per_s, 1e-6)

    def test_bad_series(self):
        with self.assertRaises(ValueError):
            fit([(0, 3)] * 5, 5)
        with self.assertRaises(ValueError):
            fit([(i, 4) for i in range(5)], 4)
        with self.assertRaises(ValueError):
            list(track([0, 2, 1], 90, 1, 0))
        with self.assertRaises(ValueError):
            list(track([1e7], 90, 1, 0))
