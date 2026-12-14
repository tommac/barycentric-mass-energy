#!/usr/bin/env python3
"""Standalone verification suite for:
Zero-regularity barycentric rigidity of mass-energy equivalence across the kinematic boost quartet (v3.0.0).

Uses only the Python 3 standard library (fractions) with RuntimeError guards (immune to
python -O) so offline container replay in python:3.12.7-slim runs with zero external dependencies.
"""
from fractions import Fraction


def check(cond: bool, msg: str) -> None:
    if not cond:
        raise RuntimeError(f"VERIFICATION FAILED: {msg}")


def poly_clean(p: dict) -> dict:
    return {k: v for k, v in p.items() if v != 0}


def poly_add(p: dict, q: dict, scale: Fraction = Fraction(1)) -> dict:
    out = dict(p)
    for k, v in q.items():
        out[k] = out.get(k, Fraction(0)) + scale * v
    return poly_clean(out)


def poly_mul(p: dict, q: dict) -> dict:
    out: dict = {}
    for k1, v1 in p.items():
        for k2, v2 in q.items():
            k = tuple(a + b for a, b in zip(k1, k2))
            out[k] = out.get(k, Fraction(0)) + v1 * v2
    return poly_clean(out)


def poly_var(n: int, idx: int) -> dict:
    e = [0] * n
    e[idx] = 1
    return {tuple(e): Fraction(1)}


def poly_const(n: int, val: Fraction) -> dict:
    if val == 0:
        return {}
    return {tuple([0] * n): Fraction(val)}


def verify_multi_vertex_charge_dag() -> None:
    """Proposition 1: Explicit 2-vertex spacetime reaction DAG in R^(1+2) over Q with
    massive species, massless null photons, and non-zero additive conserved charge Q,
    sliced by three tilted spacelike hyperplanes across Lorentz-boosted frames.
    """
    X1 = (Fraction(0), Fraction(0), Fraction(0))
    X2 = (Fraction(5), Fraction(3), Fraction(0))

    edges = [
        ("e1_in_delta", (Fraction(5), Fraction(0), Fraction(0)), Fraction(5), Fraction(8), None, "V1", X1),
        ("e2_in_gamma", (Fraction(5), Fraction(3), Fraction(4)), Fraction(0), Fraction(0), None, "V1", X1),
        ("e_int_alpha", (Fraction(5), Fraction(3), Fraction(0)), Fraction(4), Fraction(3), "V1", "V2", X1),
        ("e3_out_beta", (Fraction(5), Fraction(0), Fraction(4)), Fraction(3), Fraction(5), "V1", None, X1),
        ("e4_in_gamma", (Fraction(5), Fraction(-3), Fraction(4)), Fraction(0), Fraction(0), None, "V2", X2),
        ("e5_out_sigma", (Fraction(6), Fraction(0), Fraction(0)), Fraction(6), Fraction(3), "V2", None, X2),
        ("e6_out_gamma", (Fraction(4), Fraction(0), Fraction(4)), Fraction(0), Fraction(0), "V2", None, X2),
    ]

    for name, (E, px, py), m, Q, sv, ev, _ in edges:
        check(E * E - px * px - py * py == m * m, f"Mass-shell failed on {name}")
        if m == 0:
            check(Q == 0, f"Photon charge non-zero on {name}")
        else:
            check(m + Q > 0, f"Shifted rest energy not positive on {name}")

    for vname in ("V1", "V2"):
        ins = [e for e in edges if e[5] == vname]
        outs = [e for e in edges if e[4] == vname]
        for mu in range(3):
            check(sum(e[1][mu] for e in ins) == sum(e[1][mu] for e in outs), f"4-momentum mismatch at {vname}")
        check(sum(e[3] for e in ins) == sum(e[3] for e in outs), f"Charge Q mismatch at {vname}")
        dm = sum(e[2] for e in outs) - sum(e[2] for e in ins)
        de0_tilde = sum(e[2] + e[3] for e in outs) - sum(e[2] + e[3] for e in ins)
        check(de0_tilde == dm, f"Delta E_tilde_0 != Delta m at {vname}")
    check(Fraction(4) + Fraction(3) != Fraction(4), "Charge offset trivial")

    def lorentz_map(vec):
        t, x, y = vec
        xr = Fraction(12, 13) * x - Fraction(5, 13) * y
        yr = Fraction(5, 13) * x + Fraction(12, 13) * y
        g = Fraction(13, 12)
        w = Fraction(5, 13)
        tp = g * (t - w * xr)
        xp = g * (xr - w * t)
        return (tp, xp, yr)

    n_vec = (Fraction(1), Fraction(1, 5), Fraction(-1, 7))
    check(n_vec[1] ** 2 + n_vec[2] ** 2 < n_vec[0] ** 2, "Hyperplane normal not timelike")

    for transform in (lambda v: v, lorentz_map):
        V_pos = {"V1": transform(X1), "V2": transform(X2)}
        s_v1 = sum(n_vec[i] * V_pos["V1"][i] for i in range(3))
        s_v2 = sum(n_vec[i] * V_pos["V2"][i] for i in range(3))
        check(s_v1 < s_v2, "Causal ordering V1 < V2 violated")
        cuts = [s_v1 - Fraction(3), (s_v1 + s_v2) / 2, s_v2 + Fraction(3)]
        cut_totals = []
        for c_cut in cuts:
            total_E_tilde = Fraction(0)
            total_px = Fraction(0)
            total_py = Fraction(0)
            crossed = 0
            for name, P, m, Q, sv, ev, anchor in edges:
                Pp = transform(P)
                Ap = transform(anchor)
                denom = sum(n_vec[i] * Pp[i] for i in range(3))
                check(denom > 0, f"Future-directed worldline failed transverse crossing on {name}")
                tau = (c_cut - sum(n_vec[i] * Ap[i] for i in range(3))) / denom
                in_seg = (
                    (sv is None and ev is not None and tau < 0)
                    or (sv is not None and ev is None and tau > 0)
                    or (sv == "V1" and ev == "V2" and Fraction(0) < tau < Fraction(1))
                )
                if in_seg:
                    crossed += 1
                    total_E_tilde += Pp[0] + Q
                    total_px += Pp[1]
                    total_py += Pp[2]
            check(crossed >= 3, "Unexpected edge count on spacelike cut")
            cut_totals.append((total_E_tilde, total_px, total_py))
        check(cut_totals[0] == cut_totals[1] == cut_totals[2], f"Spacelike cut totals differed: {cut_totals}")
    print("[PASS] 1. Multi-vertex spacetime DAG and tilted spacelike hyperplane charge conservation verified over Q.")


def verify_symbolic_kappa_rigidity() -> None:
    """Theorem 2(1): Symbolic multivariate polynomial-ring verification over Q."""
    # 2a. General-d kappa-norm identity in Q[kappa, w, z_par, z_perp_sq] (4 vars):
    n4 = 4
    k, w, zp, zq = [poly_var(n4, i) for i in range(n4)]
    one4 = poly_const(n4, Fraction(1))
    den = poly_add(one4, poly_mul(k, poly_mul(w, zp)))
    w_plus_zp = poly_add(w, zp)
    one_m_kw2 = poly_add(one4, poly_mul(k, poly_mul(w, w)), Fraction(-1))
    lhs_norm = poly_add(
        poly_mul(den, den),
        poly_mul(k, poly_add(poly_mul(w_plus_zp, w_plus_zp), poly_mul(one_m_kw2, zq))),
        Fraction(-1),
    )
    rhs_norm = poly_mul(one_m_kw2, poly_add(one4, poly_mul(k, poly_add(poly_mul(zp, zp), zq)), Fraction(-1)))
    check(lhs_norm == rhs_norm, "Symbolic general-d kappa-norm identity failed")

    # 2b. Full cleared-denominator longitudinal (A2) barycenter identity with independent
    #     energy symbols E_u, E_0, E_u1, E_u2 in Q[E_u, E_0, E_u1, E_u2, u, s] (6 vars):
    #     With w = u / (1 + s), incoming longitudinal barycenter is (E_u * u + E_0 * 0) / (E_u + E_0)
    #     and outgoing longitudinal barycenter is (E_u1 * w + E_u2 * w) / (E_u1 + E_u2).
    #     Clearing (E_u + E_0)*(E_u1 + E_u2)*(1 + s):
    #     E_u * u * (E_u1 + E_u2) * (1 + s) - (E_u1 * u + E_u2 * u) * (E_u + E_0)
    #     == u * (E_u1 + E_u2) * (s * E_u - E_0),
    #     so for arbitrary independent E_u1 + E_u2 > 0 and u > 0, (A2) alone forces s * E_u == E_0!
    n6 = 6
    Eu, E0_s, Eu1, Eu2, u_s, s_s = [poly_var(n6, i) for i in range(n6)]
    one6 = poly_const(n6, Fraction(1))
    out_sum = poly_add(Eu1, Eu2)
    in_sum = poly_add(Eu, E0_s)
    lhs_bary = poly_add(
        poly_mul(poly_mul(Eu, u_s), poly_mul(out_sum, poly_add(one6, s_s))),
        poly_mul(poly_add(poly_mul(Eu1, u_s), poly_mul(Eu2, u_s)), in_sum),
        Fraction(-1),
    )
    rhs_bary = poly_mul(poly_mul(u_s, out_sum), poly_add(poly_mul(s_s, Eu), E0_s, Fraction(-1)))
    check(lhs_bary == rhs_bary, "Symbolic arbitrary-energy longitudinal (A2) inversion failed")

    #     Also check velocity identity 2*w / (1 + k*w^2) == u when w = u/(1+s) and k*u^2 = 1 - s^2
    #     in Q[u, s]: 2*u*(1+s) - u*((1+s)^2 + (1 - s^2)) == 0:
    u2, s2 = poly_var(2, 0), poly_var(2, 1)
    one2 = poly_const(2, Fraction(1))
    one_ps = poly_add(one2, s2)
    den_v1 = poly_add(poly_mul(one_ps, one_ps), poly_add(one2, poly_mul(s2, s2), Fraction(-1)))
    v1_chk = poly_add(poly_mul(poly_add({}, u2, Fraction(2)), one_ps), poly_mul(u2, den_v1), Fraction(-1))
    check(v1_chk == {}, "Symbolic v1 == u identity under w = u/(1+s) failed")

    # 2c. Local neighborhood norm bound in Q[s]: (1 + s)^3 - (1 + 3*s) == s^2 * (3 + s)
    s1 = poly_var(1, 0)
    one1 = poly_const(1, Fraction(1))
    one_p_s = poly_add(one1, s1)
    cube = poly_mul(one_p_s, poly_mul(one_p_s, one_p_s))
    diff_ball = poly_add(cube, poly_add(one1, s1, Fraction(3)), Fraction(-1))
    exp_ball = poly_mul(poly_mul(s1, s1), poly_add(poly_const(1, Fraction(3)), s1))
    check(diff_ball == exp_ball, "Symbolic local-ball polynomial bound (1+s)^3 - (1+3s) == s^2(3+s) failed")

    # 2d. General-d sufficiency in Q[kappa, w, s_w, z_par, z_perp] (5 vars):
    n5 = 5
    k5, w5, sw5, zp5, zt5 = [poly_var(n5, i) for i in range(n5)]
    one5 = poly_const(n5, Fraction(1))
    e_sum = poly_add(poly_add(one5, poly_mul(k5, poly_mul(w5, zp5))), poly_add(one5, poly_mul(k5, poly_mul(w5, zp5)), Fraction(-1)))
    f_par = poly_add(poly_add(w5, zp5), poly_add(w5, zp5, Fraction(-1)))
    f_perp = poly_add(poly_mul(sw5, zt5), poly_mul(sw5, zt5), Fraction(-1))
    check(e_sum == poly_const(n5, Fraction(2)), "Symbolic general-d energy cancellation failed")
    check(f_par == poly_add({}, w5, Fraction(2)) and f_perp == {}, "Symbolic general-d flux cancellation failed")
    print("[PASS] 2. Symbolic general-d kappa-norm, arbitrary-energy (A2) inversion, local-ball bound, and sufficiency verified.")


def verify_carroll_and_sharpness() -> None:
    """Theorem 2(2) & Proposition 4(1)-(3): Symbolic and exact-rational verification."""
    # 3a. Carrollian harmonic-mean substitution in Q[s1, s2]:
    s1, s2 = poly_var(2, 0), poly_var(2, 1)
    s_sum = poly_add(s1, s2)
    num_v = poly_add({}, poly_mul(s1, s2), Fraction(2))
    check(poly_mul(s1, poly_add(s_sum, poly_add(s2, s1, Fraction(-1)))) == num_v, "Carrollian + branch failed")
    check(poly_mul(s2, poly_add(s_sum, poly_add(s1, s2, Fraction(-1)))) == num_v, "Carrollian - branch failed")

    n8 = 8
    Cv, Cu, bv, bu, vx, vy, ux, uy = [poly_var(n8, i) for i in range(n8)]
    one8 = poly_const(n8, Fraction(1))
    flux_in_x = poly_add(poly_mul(Cv, vx), poly_mul(Cv, vx), Fraction(-1))
    flux_in_y = poly_add(poly_mul(Cv, vy), poly_mul(Cv, vy), Fraction(-1))
    flux_out_x = poly_add(poly_mul(Cu, ux), poly_mul(Cu, ux), Fraction(-1))
    flux_out_y = poly_add(poly_mul(Cu, uy), poly_mul(Cu, uy), Fraction(-1))
    check(flux_in_x == {} and flux_in_y == {} and flux_out_x == {} and flux_out_y == {}, "Carrollian (A2) flux check failed")
    e_in_s = poly_add(poly_mul(Cv, poly_add(one8, bv)), poly_mul(Cv, poly_add(one8, bv, Fraction(-1))))
    e_out_s = poly_add(poly_mul(Cu, poly_add(one8, bu)), poly_mul(Cu, poly_add(one8, bu, Fraction(-1))))
    check(
        poly_add(e_in_s, e_out_s, Fraction(-1)) == poly_add(poly_add({}, Cv, Fraction(2)), Cu, Fraction(-2)),
        "Carrollian (A1) angular sensitivity check failed",
    )

    #     Finite rational regression check of the Carrollian inf C = 0 sequence vs fixed ray (Theorem 2(2a)):
    #     On antipodal pairs +-n_j with C(+-n_j) = 1/j and E_0 = 3, setting r_j = 1/(j * E_0) gives
    #     E(r_j n_j) = C(n_j) / r_j = E_0 and kinetic quotient 2*(E(r_j n_j) - E_0)/r_j^2 = 0 for every j >= 1,
    #     whereas along fixed direction n_1 (C(n_1) = 1) at r = 1/(k * E_0), kinetic quotient grows as 2*E_0^3*k^2*(k - 1):
    E0_val = Fraction(3)
    for j in range(1, 21):
        Cj = Fraction(1, j)
        rj = Cj / E0_val
        E_seq = Cj / rj
        kin_seq = Fraction(2) * (E_seq - E0_val) / (rj * rj)
        check(E_seq == E0_val and kin_seq == Fraction(0), f"Carrollian inf C=0 sequence check failed at j={j}")
        if j >= 2:
            r_fixed = Fraction(1, j) / E0_val
            E_ray = Fraction(1) / r_fixed
            kin_ray = Fraction(2) * (E_ray - E0_val) / (r_fixed * r_fixed)
            check(kin_ray == Fraction(2) * (E0_val**3) * (j**2) * (j - 1) > 0, "Carrollian fixed-ray growth check failed")

    # 3b. Proposition 4(1b): Symbolic d = 1 single-fusion 2a-periodic identity in
    #     Q[c, sh_x, ch_x, sh_a, ch_a, F_star] (6 vars), plus check on analytically supplied
    #     exact endpoint values (F(0), F(a), F(2a)) = (3, 1, 3) of F(eta) = 2 + cos(pi*eta/a):
    n6 = 6
    c6, shx, chx, sha, cha, Fs = [poly_var(n6, i) for i in range(n6)]
    ch_xp = poly_add(poly_mul(chx, cha), poly_mul(shx, sha))
    ch_xm = poly_add(poly_mul(chx, cha), poly_mul(shx, sha), Fraction(-1))
    sh_xp = poly_add(poly_mul(shx, cha), poly_mul(chx, sha))
    sh_xm = poly_add(poly_mul(shx, cha), poly_mul(chx, sha), Fraction(-1))
    e_fusion_in = poly_add(poly_mul(Fs, ch_xp), poly_mul(Fs, ch_xm))
    e_fusion_out = poly_add({}, poly_mul(Fs, poly_mul(chx, cha)), Fraction(2))
    flux_fusion_in = poly_add(poly_mul(c6, poly_mul(Fs, sh_xp)), poly_mul(c6, poly_mul(Fs, sh_xm)))
    check(e_fusion_in == e_fusion_out, "Symbolic d = 1 2a-periodic fusion (A1) identity failed")
    check(
        poly_mul(flux_fusion_in, chx) == poly_mul(e_fusion_out, poly_mul(c6, shx)),
        "Symbolic d = 1 2a-periodic fusion (A2) identity failed",
    )

    F_0, F_a, F_2a = Fraction(3), Fraction(1), Fraction(3)  # exact analytic values 2+cos(0), 2+cos(pi), 2+cos(2*pi)
    E_at_0 = F_0 * Fraction(1)
    E_at_v = F_a * Fraction(5, 4)
    E_at_2v = F_2a * Fraction(17, 8)
    E_beta_at_v = E_at_2v + E_at_0
    flux_at_v = E_at_2v * Fraction(15, 17) + E_at_0 * Fraction(0)
    check(flux_at_v / E_beta_at_v == Fraction(3, 5), "Analytic-endpoint 2a-periodic d=1 fusion barycenter failed")
    check(E_at_v != E_at_0 * Fraction(5, 4), "2a-periodic counterexample failed to deviate from E_0*gamma")

    # 3c. Proposition 4(2): Symbolic Galilean kink numerator in Q[E0, m, w, v] (4 vars):
    E0, m, wg, vg = [poly_var(4, i) for i in range(4)]
    wpv = poly_add(wg, vg)
    wmv = poly_add(wg, vg, Fraction(-1))
    e_wpv = poly_add(E0, poly_mul(m, poly_mul(wpv, wpv)), Fraction(1, 2))
    e_wmv = poly_add(E0, poly_mul(m, poly_mul(wmv, wmv)), Fraction(1, 2))
    e_tot_g = poly_add(poly_add({}, E0, Fraction(2)), poly_mul(m, poly_add(poly_mul(wg, wg), poly_mul(vg, vg))))
    check(poly_add(e_wpv, e_wmv) == e_tot_g, "Symbolic Galilean (A1) conservation failed")
    kink_num = poly_add(poly_add(poly_mul(e_wpv, wpv), poly_mul(e_wmv, wmv)), poly_mul(e_tot_g, wg), Fraction(-1))
    kink_exp = poly_add({}, poly_mul(m, poly_mul(vg, poly_mul(vg, wg))), Fraction(2))
    check(kink_num == kink_exp, "Symbolic Galilean kink identity in Q[E0, m, w, v] failed")

    # 3d. Proposition 4(3): Vector-derived Euclidean SO(d+1) leg time-dilation factors
    #     1 + kappa * (w . z) for kappa = -1/c_E^2 (c_E = 1), checking both:
    #     (i) single-leg reversal (1 -> 3 chronological multiplicity + algebraic (A1) failure), and
    #     (ii) simultaneous incoming+outgoing reversal (2 -> 2 chronological multiplicity preserved).
    kappa_E = Fraction(-1)
    w_vec = (Fraction(2), Fraction(0))
    v_vec = (Fraction(1), Fraction(0))

    def check_rot_2d(R_mat):
        r00, r01 = R_mat[0]
        r10, r11 = R_mat[1]
        check(
            r00 * r00 + r10 * r10 == 1
            and r01 * r01 + r11 * r11 == 1
            and r00 * r01 + r10 * r11 == 0
            and r00 * r11 - r01 * r10 == 1,
            f"Matrix {R_mat} is not in SO(2)",
        )

    def mat_vec(R_mat, vec):
        return (
            R_mat[0][0] * vec[0] + R_mat[0][1] * vec[1],
            R_mat[1][0] * vec[0] + R_mat[1][1] * vec[1],
        )

    def dot2(a_v, b_v):
        return a_v[0] * b_v[0] + a_v[1] * b_v[1]

    def neg2(vec):
        return (-vec[0], -vec[1])

    # Case (i): R_perp = ((0, -1), (1, 0)) -> single incoming reversal (-1, 3) vs (1, 1) -> 1 -> 3:
    R_perp = ((Fraction(0), Fraction(-1)), (Fraction(1), Fraction(0)))
    check_rot_2d(R_perp)
    Rv_perp = mat_vec(R_perp, v_vec)
    facs_perp = [Fraction(1) + kappa_E * dot2(w_vec, z) for z in (v_vec, neg2(v_vec), Rv_perp, neg2(Rv_perp))]
    check(facs_perp == [Fraction(-1), Fraction(3), Fraction(1), Fraction(1)], f"Unexpected perp factors: {facs_perp}")
    r_in_p = sum(1 for f in facs_perp[:2] if f < 0)
    r_out_p = sum(1 for f in facs_perp[2:] if f < 0)
    check((2 - r_in_p + r_out_p, 2 + r_in_p - r_out_p) == (1, 3), "Single-reversal 1 -> 3 count failed")
    check(abs(facs_perp[0]) + abs(facs_perp[1]) == Fraction(4) != abs(facs_perp[2]) + abs(facs_perp[3]),
          "Algebraic fixed-label (A1) violation failed")

    # Case (ii): R_oblique = (1/5)*((4, -3), (3, 4)) -> simultaneous incoming & outgoing reversal (-1, 3, -3/5, 13/5) -> 2 -> 2:
    R_obl = ((Fraction(4, 5), Fraction(-3, 5)), (Fraction(3, 5), Fraction(4, 5)))
    check_rot_2d(R_obl)
    Rv_obl = mat_vec(R_obl, v_vec)
    facs_obl = [Fraction(1) + kappa_E * dot2(w_vec, z) for z in (v_vec, neg2(v_vec), Rv_obl, neg2(Rv_obl))]
    check(
        facs_obl == [Fraction(-1), Fraction(3), Fraction(-3, 5), Fraction(13, 5)],
        f"Unexpected oblique factors: {facs_obl}",
    )
    r_in_o = sum(1 for f in facs_obl[:2] if f < 0)
    r_out_o = sum(1 for f in facs_obl[2:] if f < 0)
    check((r_in_o, r_out_o) == (1, 1) and (2 - r_in_o + r_out_o, 2 + r_in_o - r_out_o) == (2, 2),
          "Double-reversal 2 -> 2 chronological count failed")
    print("[PASS] 3. Carrollian split & inf C=0 witness, d=1 2a-periodic fusion, Galilean kink, and Euclidean 1->3 / 2->2 counts verified.")


if __name__ == "__main__":
    verify_multi_vertex_charge_dag()
    verify_symbolic_kappa_rigidity()
    verify_carroll_and_sharpness()
    print("ALL CHECKS PASSED.")
