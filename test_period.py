import math, unittest
from period import ratio


class Clock(unittest.TestCase):
    def test_reference(self):
        for theta in [0, -5, 50, 90, 120, 165, 179]:
            a, b = 1, math.cos(math.radians(theta / 2))
            for _ in range(12):
                a, b = (a + b) / 2, math.sqrt(a * b)
            self.assertAlmostEqual(ratio(theta), 1 / a, places=8)

    def test_limit(self):
        self.assertRaises(ValueError, ratio, 180)
