"""Symbol, boundary and discrete routing checks for PC-90346."""

from fractions import Fraction
from math import comb
import sympy as s


def algebra():
    R, P, t = s.symbols("R P t")
    energy = (P / R - 1) ** 2 / 2
    om = -s.diff(energy, R)
    assert s.factor(s.diff(om, R) - P * (2 * R - 3 * P) / R**4) == 0
    assert s.factor(s.diff(om, P) - (2 * P - R) / R**3) == 0
    assert s.factor(om.subs(P, R - P) - om) == 0
    assert s.factor(R - 3 * (R - P) + 2 * (R - 3 * P / 2)) == 0
    assert s.factor(om.subs(P, R / 2 + t) - om.subs(P, R / 2) - t * t / R**3) == 0
    # Differentiate the corrected coordinates formally in the sweep variable.
    B, Q, F, U, J, h, theta = s.symbols("beta Q F U J h theta", real=True)
    # U=Omega_R, J=F_R. Dots denote total r derivatives.
    Bd, Fd, Ud = s.symbols("beta_d F_d U_d")
    for sign in (-1, 1):
        rp = -F * s.sin(theta)
        qp = sign * U * rp - B
        phip = sign * Q / (B * h * h) - J * s.cos(theta)
        for raw, coef, target in ((rp, sign * B * F, 0), (qp, B * U * F, -B)):
            correction = h * h * coef * s.cos(theta) / Q
            velocity = raw - sum(
                s.diff(correction, x) * dx
                for x, dx in [(theta, phip), (Q, qp), (B, Bd), (F, Fd), (U, Ud)]
            )
            rem = s.cancel((velocity - target) * Q**2 / h**2)
            assert not rem.has(h)
            assert s.degree(rem, Q) <= 1
            # Reversing the sign of either correction would leave a leading drift.
            assert s.limit(2 * raw - velocity - target, h, 0) != 0
    print(
        "Both signs, two corrections and negative controls; frequency roots and reflected strip: OK"
    )


def exchange(m):
    # Exercise the actual routing with two intermediary parts, not the recurrence.
    left = [Fraction(0)] * m + [Fraction(3, 8)]
    right = [Fraction(1)] * m + [Fraction(5, 8)]
    for i in range(m):
        for j in range(m):
            left[i], left[m] = left[m], left[i]
            right[j], right[m] = right[m], right[j]
            left[m] = right[m] = (left[m] + right[m]) / 2
            left[i], left[m] = left[m], left[i]
            right[j], right[m] = right[m], right[j]
    assert (left[m], right[m]) == (Fraction(3, 8), Fraction(5, 8))
    assert sum(left[:m]) + sum(right[:m]) == m
    for j in range(1, m + 1):
        # At least m heads in m+j-1 trials.
        ref = Fraction(
            sum(comb(m + j - 1, k) for k in range(m, m + j)), 2 ** (m + j - 1)
        )
        assert right[j - 1] == ref
    residue = sum(right[:m]) / m
    assert residue**2 <= Fraction(2, m)
    return residue


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    algebra()
    for m in (1, 2, 3, 4, 8, 16, 32, 64):
        print("m", m, "remaining fraction", exchange(m))
