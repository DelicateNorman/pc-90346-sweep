"""Two independent finite numerical checks inside the sweep plateau.
No asymptotic inference or full sorting simulation.
"""

from math import sin, pi, ceil, sqrt


def run(p, a, b, h, offset):
    delta = 0.018
    P = p + offset

    def freq(u, R):
        return u * (u - R) / R**3

    def slope(u, R):
        return u * (2 * R - 3 * u) / R**4

    def center(r):
        # Local resonance by Newton iteration, on the chosen side of the turn.
        x = r
        for _ in range(7):
            x -= (freq(P, x) - freq(p, r)) / slope(P, x)
        assert abs(freq(P, x) - freq(p, r)) < 1.0e-13
        return x

    def plateau(r, R):
        width = abs((2 * p - r) / r**3 / slope(p, r)) * delta
        assert abs(R - r) < (1 - sqrt(delta)) * width

    def raw(r, R, phi):
        # Exact physical velocities, evaluated relative to the drive phase.
        # d/dz = (h beta)^(-1) d/dt.  F=2 on the checked plateau.
        rate = h * abs(slope(p, r))
        plateau(r, R)
        return -2 * h * rate * sin(phi) / rate, (freq(P, R) - freq(p, r)) / rate

    phi0 = (-pi / 6 if slope(p, a) > 0 else 7 * pi / 6) + 0.19
    q0 = 0.12
    R0 = center(a) + h * q0

    def direct(step):
        n = ceil((b - a) / (h * step))
        dz = (b - a) / (h * n)
        R, phi = R0, phi0
        for j in range(n):
            r = a + j * h * dz

            def inc(k, c):
                return raw(r + h * c * dz, R + k[0] * c * dz, phi + k[1] * c * dz)

            k1 = raw(r, R, phi)
            k2 = inc(k1, 0.5)
            k3 = inc(k2, 0.5)
            k4 = inc(k3, 1)
            R += dz * (k1[0] + 2 * k2[0] + 2 * k3[0] + k4[0]) / 6
            phi += dz * (k1[1] + 2 * k2[1] + 2 * k3[1] + k4[1]) / 6
        return R, phi

    def moving(step):
        # Time-centred kick-drift-kick on (q,phi).
        n = ceil((b - a) / (h * step))
        dz = (b - a) / (h * n)
        q, phi = q0, phi0
        for j in range(n):
            r = a + (j + 0.5) * h * dz
            x = center(r)
            dx = slope(p, r) / slope(P, x)
            q -= dz * (sin(phi) + dx / 2)
            R = x + h * q
            plateau(r, R)
            # Use the factored frequency difference to avoid cancellation.
            omega_diff = (
                P
                * h
                * q
                * (x * R * (x + R) - P * (x * x + x * R + R * R))
                / (x * R) ** 3
            )
            phi += dz * omega_diff / (h * abs(slope(p, r)))
            q -= dz * (sin(phi) + dx / 2)
        return center(b) + h * q, phi

    def dist(v, w):
        return max(abs(v[0] - w[0]) / h, abs(v[1] - w[1]))

    exact = direct(0.01)
    assert dist(exact, direct(0.02)) < 1.0e-5
    coarse = dist(exact, moving(0.02))
    fine = dist(exact, moving(0.01))
    assert fine < 0.35 * coarse and fine < 0.002
    assert abs(exact[0] - center(b)) < h and exact[0] - R0 > 0.9 * (b - a)
    return fine


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    for spec in ((0.15, 1.30, 1.54), (1.6, 1.25, 1.50), (1.1, 1.76, 1.93)):
        errors = [run(*spec, h, x) for h in (0.004, 0.002) for x in (-0.001, 0, 0.001)]
        print(
            "p",
            spec[0],
            "paths",
            len(errors),
            "max scaled discrepancy",
            format(max(errors), ".3g"),
        )
