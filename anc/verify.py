#!/usr/bin/env python3
"""Standalone exact verification suite for:
Zero-regularity barycentric rigidity of mass-energy equivalence and the kinematic signature quartet.

Uses only the Python 3 standard library (fractions) so that offline container replay
runs with zero external dependencies.
"""
from fractions import Fraction


def verify_conserved_charge_obstruction():
    for c in (Fraction(1), Fraction(3)):
        for v in (Fraction(1, 5), Fraction(1, 2)):
            for w in (Fraction(-1, 3), Fraction(2, 5)):
                u = (v + w) / (1 + v * w / (c * c))
                lhs = 1 / (1 - (u * u) / (c * c))
                rhs = ((1 + v * w / (c * c)) ** 2) / (
                    (1 - (v * v) / (c * c)) * (1 - (w * w) / (c * c))
                )
                assert lhs == rhs
    print("[PASS] 1. Conserved-charge boost identity verified over Q.")


def verify_kappa_rigidity():
    for k in (Fraction(-1, 4), Fraction(0), Fraction(1), Fraction(1, 9)):
        for w in (Fraction(-1, 3), Fraction(1, 4), Fraction(2, 5)):
            if k * w * w >= 1:
                continue
            u_from_w = 2 * w / (1 + k * w * w)
            assert (1 - k * u_from_w * u_from_w) == (
                (1 - k * w * w) / (1 + k * w * w)
            ) ** 2
            for v in (Fraction(-1, 5), Fraction(1, 3)):
                if k * v * v >= 1 or 1 + k * w * v <= 0 or 1 - k * w * v <= 0:
                    continue
                v1 = (w + v) / (1 + k * w * v)
                v2 = (w - v) / (1 - k * w * v)
                assert (v1 - w) == v * (1 - k * w * w) / (1 + k * w * v)
                assert (v2 - w) == -v * (1 - k * w * w) / (1 - k * w * v)

    # Check general 2D symmetric collision sufficiency for all kappa using rational rotations
    # cos(th) = (1 - t^2)/(1 + t^2), sin(th) = 2*t/(1 + t^2), and exact Pythagorean w with
    # sqrt(1 - k*w^2) rational (e.g., k = 1, w = 3/5 => sqrt(1 - k*w^2) = 4/5;
    # k = 0, w = 2/3 => 1; k = -1, w = 3/4 => 5/4):
    test_kw = [
        (Fraction(1), Fraction(3, 5), Fraction(4, 5)),
        (Fraction(0), Fraction(2, 3), Fraction(1)),
        (Fraction(-1), Fraction(3, 4), Fraction(5, 4)),
    ]
    for k, w, s_kw in test_kw:
        assert s_kw * s_kw == 1 - k * w * w
        for vx, vy in ((Fraction(1, 5), Fraction(2, 7)), (Fraction(-1, 4), Fraction(1, 6))):
            for t in (Fraction(1, 2), Fraction(2), Fraction(-3, 4)):
                ct = (1 - t * t) / (1 + t * t)
                st = 2 * t / (1 + t * t)
                assert ct * ct + st * st == 1
                ux = vx * ct - vy * st
                uy = vx * st + vy * ct

                def boost_x(zx, zy):
                    den = 1 + k * w * zx
                    # (zx + w)/den, s_kw * zy / den
                    return (zx + w) / den, (s_kw * zy) / den, den

                v1x, v1y, d1 = boost_x(vx, vy)
                v2x, v2y, d2 = boost_x(-vx, -vy)
                u1x, u1y, du1 = boost_x(ux, uy)
                u2x, u2y, du2 = boost_x(-ux, -uy)

                assert 1 - k * (v1x * v1x + v1y * v1y) == (1 - k * w * w) * (
                    1 - k * (vx * vx + vy * vy)
                ) / (d1 * d1)
                assert (d1 + d2) == (du1 + du2)
                assert (d1 * v1x + d2 * v2x) == (du1 * u1x + du2 * u2x)
                assert (d1 * v1y + d2 * v2y) == (du1 * u1y + du2 * u2y)
    print("[PASS] 2. Exact kappa-norm identity and zero-regularity rigidity verified over Q.")


def verify_carroll_and_sharpness():
    for vx, vy in ((Fraction(1, 3), Fraction(1, 4)), (Fraction(-2, 5), Fraction(1, 7))):
        for b1, b2 in ((Fraction(1, 5), Fraction(-1, 6)), (Fraction(1, 4), Fraction(1, 3))):
            for t in (Fraction(1, 2), Fraction(-2, 3)):
                ct = (1 - t * t) / (1 + t * t)
                st = 2 * t / (1 + t * t)
                ux = vx * ct - vy * st
                uy = vx * st + vy * ct
                d1 = 1 + b1 * vx + b2 * vy
                d2 = 1 - b1 * vx - b2 * vy
                du1 = 1 + b1 * ux + b2 * uy
                du2 = 1 - b1 * ux - b2 * uy
                assert (d1 + d2) == (du1 + du2)
                assert (d1 * (vx / d1) + d2 * (-vx / d2)) == (
                    du1 * (ux / du1) + du2 * (-ux / du2)
                )
                assert (vx / d1) != (vx / d2)

    # Galilean kink formula over Q:
    for E0 in (Fraction(1), Fraction(5, 2)):
        for m in (Fraction(1), Fraction(3, 4)):
            for w in (Fraction(2, 3), Fraction(-1, 2)):
                for v in (Fraction(1, 5), Fraction(3, 7)):
                    E_in = (E0 + Fraction(1, 2) * m * ((w + v) ** 2)) + (
                        E0 + Fraction(1, 2) * m * ((w - v) ** 2)
                    )
                    E_out = 2 * (E0 + Fraction(1, 2) * m * (w * w + v * v))
                    assert E_in == E_out
                    flux_in = (E0 + Fraction(1, 2) * m * ((w + v) ** 2)) * (w + v) + (
                        E0 + Fraction(1, 2) * m * ((w - v) ** 2)
                    ) * (w - v)
                    flux_out = E_out * w
                    assert (flux_in - flux_out) / E_in == (2 * m * v * v * w) / (
                        2 * E0 + m * (w * w + v * v)
                    )

    # Euclidean orientation-reversal counterexample at w = 2*cE, v = cE (k = -1/cE^2):
    for cE in (Fraction(1), Fraction(7, 3)):
        k_euc = -Fraction(1) / (cE * cE)
        den_in1 = 1 + k_euc * (2 * cE) * cE
        den_in2 = 1 - k_euc * (2 * cE) * cE
        assert den_in1 == Fraction(-1) and den_in2 == Fraction(3)
        assert abs(den_in1) + abs(den_in2) == Fraction(4)
    print("[PASS] 3. Carrollian branch, Galilean kink, and Euclidean breakdown verified over Q.")


if __name__ == "__main__":
    verify_conserved_charge_obstruction()
    verify_kappa_rigidity()
    verify_carroll_and_sharpness()
    print("ALL CHECKS PASSED.")
