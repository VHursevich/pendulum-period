from math import radians, sin, sqrt, pi, fsum


def ratio(degrees):
    if not -180 < degrees < 180:
        raise ValueError("angle must lie strictly inside ±180")
    k = sin(radians(degrees) / 2)
    if abs(k) == 1:
        raise ArithmeticError("angle too close to the separatrix")

    def f(t):
        return 1 / sqrt(1 - (k * sin(t)) ** 2)

    prev = 0
    for power in range(4, 19):
        n = 2**power
        area = (
            f(0)
            + f(pi / 2)
            + fsum((4 if i % 2 else 2) * f(i * pi / (2 * n)) for i in range(1, n))
        ) / (3 * n)
        if abs(area - prev) < 1e-10:
            return area
        prev = area
    raise ArithmeticError("quadrature did not converge")


if __name__ == "__main__":
    import argparse

    p = argparse.ArgumentParser()
    p.add_argument("angles", nargs="+", type=float)
    for a in p.parse_args().angles:
        print(f"{a:7.2f}°  {ratio(a):.8f}")
