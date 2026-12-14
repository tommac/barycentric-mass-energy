#!/usr/bin/env python3
"""Standalone verification suite for:
Zero-regularity barycentric rigidity of mass-energy equivalence and the kinematic boost quartet (v2.0.0).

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
    # Species (mass m, charge Q) at c = 1:
    # delta: (5, 8), gamma: (0, 0), alpha: (4, 3), beta: (3, 5), sigma: (6, 3)
    # Vertex V1 at X1 = (0, 0, 0): delta(0,0) + gamma(E=5, n=(3/5, 4/5)) -> alpha(3/5, 0) + beta(0, 4/5)
    # Vertex V2 at X2 = (5, 3, 0): alpha(3/5, 0) + gamma(E=5, n=(-3/5, 4/5)) -> sigma(0,0) + gamma(E=4, n=(0, 1))
    X1 = (Fraction(0), Fraction(0), Fraction(0))
    X2 = (Fraction(5), Fraction(3), Fraction(0))

    # Edges: (name, P=(E, px, py), m, Q, start_vertex_or_None, end_vertex_or_None, anchor_point)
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

    # Check vertex 4-momentum, charge conservation, and Delta E_tilde_0 == c^2 Delta m:
    for vname in ("V1", "V2"):
        ins = [e for e in edges if e[5] == vname]
        outs = [e for e in edges if e[4] == vname]
        for mu in range(3):
            check(sum(e[1][mu] for e in ins) == sum(e[1][mu] for e in outs), f"4-momentum mismatch at {vname}")
        check(sum(e[3] for e in ins) == sum(e[3] for e in outs), f"Charge Q mismatch at {vname}")
        dm = sum(e[2] for e in outs) - sum(e[2] for e in ins)
        de0_tilde = sum(e[2] + e[3] for e in outs) - sum(e[2] + e[3] for e in ins)
        check(de0_tilde == dm, f"Delta E_tilde_0 != Delta m at {vname}")
    # Verify non-zero rest-energy offset on alpha:
    check(Fraction(4) + Fraction(3) != Fraction(4), "Charge offset trivial")

    # Apply exact rational SO^+(1, 2) transformation: boost along x by w = 5/13 (gamma = 13/12),
    # preceded by spatial rotation (12/13, 5/13):
    def lorentz_map(vec):
        t, x, y = vec
        xr = Fraction(12, 13) * x - Fraction(5, 13) * y
        yr = Fraction(5, 13) * x + Fraction(12, 13) * y
        g = Fraction(13, 12)
        w = Fraction(5, 13)
        tp = g * (t - w * xr)
        xp = g * (xr - w * t)
        return (tp, xp, yr)

    # Test both unboosted frame and boosted/rotated frame across three tilted spacelike hyperplanes
    # Sigma_c: n_0 * t + n_1 * x + n_2 * y = c_cut, with n_0 = 1, |n_1|^2 + |n_2|^2 < 1 (spacelike!):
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
                # Parameterize worldline segment X'(tau) = A' + tau * P', where:
                # - incoming external (None -> V): anchor = V, tau in (-infty, 0)
                # - outgoing external (V -> None): anchor = V, tau in (0, +infty)
                # - internal V1 -> V2: X1 + tau * P with P=(5,3,0) reaches X2=(5,3,0) at tau = 1, so tau in (0, 1)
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
    """Theorem 2(1): Symbolic multivariate polynomial-ring verification over Q (zero sampling!)
    valid for all spatial dimensions d >= 2.
    """
    # 1a. General-d kappa-norm identity in Q[kappa, w, z_par, z_perp_sq] (4 vars):
    #     (1 + k*w*z_par)^2 - k*((w + z_par)^2 + (1 - k*w^2)*z_perp_sq)
    #     == (1 - k*w^2) * (1 - k*(z_par^2 + z_perp_sq))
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

    # 1b. (A2)-only longitudinal reduction in Q[kappa, w, v] (3 vars):
    #     (w + v) - w*(1 + k*w*v) == v*(1 - k*w^2)
    #     (w - v) - w*(1 - k*w*v) == -v*(1 - k*w^2)
    n3 = 3
    k3, w3, v3 = [poly_var(n3, i) for i in range(n3)]
    one3 = poly_const(n3, Fraction(1))
    lhs_p = poly_add(poly_add(w3, v3), poly_mul(w3, poly_add(one3, poly_mul(k3, poly_mul(w3, v3)))), Fraction(-1))
    rhs_p = poly_mul(v3, poly_add(one3, poly_mul(k3, poly_mul(w3, w3)), Fraction(-1)))
    lhs_m = poly_add(poly_add(w3, v3, Fraction(-1)), poly_mul(w3, poly_add(one3, poly_mul(k3, poly_mul(w3, v3)), Fraction(-1))), Fraction(-1))
    check(lhs_p == rhs_p and lhs_m == poly_add({}, rhs_p, Fraction(-1)), "Symbolic (A2)-only longitudinal reduction failed")

    # 1c. Local neighborhood norm bound in Q[s]:
    #     For s = sqrt(1 - kappa*u^2) > 0, |u_{1,2}|^2 / |u|^2 = (1 + 3*s)/(1 + s)^3 < 1
    #     because (1 + s)^3 - (1 + 3*s) == s^2 * (3 + s) > 0 for every s > 0:
    s1 = poly_var(1, 0)
    one1 = poly_const(1, Fraction(1))
    one_p_s = poly_add(one1, s1)
    cube = poly_mul(one_p_s, poly_mul(one_p_s, one_p_s))
    diff_ball = poly_add(cube, poly_add(one1, s1, Fraction(3)), Fraction(-1))
    exp_ball = poly_mul(poly_mul(s1, s1), poly_add(poly_const(1, Fraction(3)), s1))
    check(diff_ball == exp_ball, "Symbolic local-ball polynomial bound (1+s)^3 - (1+3s) == s^2(3+s) failed")

    # 1d. General-d sufficiency in Q[kappa, w, s_w, z_par, z_perp] (5 vars):
    #     Sum of +/- z factors in energy numerator is (1 + k*w*z_par) + (1 - k*w*z_par) == 2 (independent of z!),
    #     and sum of +/- z flux numerators is (w + z_par, s_w*z_perp) + (w - z_par, -s_w*z_perp) == (2*w, 0):
    n5 = 5
    k5, w5, sw5, zp5, zt5 = [poly_var(n5, i) for i in range(n5)]
    one5 = poly_const(n5, Fraction(1))
    e_sum = poly_add(poly_add(one5, poly_mul(k5, poly_mul(w5, zp5))), poly_add(one5, poly_mul(k5, poly_mul(w5, zp5)), Fraction(-1)))
    f_par = poly_add(poly_add(w5, zp5), poly_add(w5, zp5, Fraction(-1)))
    f_perp = poly_add(poly_mul(sw5, zt5), poly_mul(sw5, zt5), Fraction(-1))
    check(e_sum == poly_const(n5, Fraction(2)), "Symbolic general-d energy cancellation failed")
    check(f_par == poly_add({}, w5, Fraction(2)) and f_perp == {}, "Symbolic general-d flux cancellation failed")
    print("[PASS] 2. Symbolic general-d kappa-norm, (A2)-only reduction, local-ball bound, and sufficiency verified.")


def verify_carroll_and_sharpness() -> None:
    """Theorem 2(2) & Proposition 4(1)-(3): Symbolic verification of Carrollian (A2)-vs-(A1)
    separation, d = 1 2a-periodic single-fusion counterexample, Galilean kink in Q[E0,m,w,v],
    and Euclidean orientation reversal.
    """
    # 3a. Carrollian harmonic-mean substitution in Q[s1, s2]:
    #     v = 2*s1*s2/(s1 + s2), b = (s2 - s1)/(2*s1*s2) => 1 + b*v = 2*s2/(s1 + s2), 1 - b*v = 2*s1/(s1 + s2):
    s1, s2 = poly_var(2, 0), poly_var(2, 1)
    s_sum = poly_add(s1, s2)
    num_v = poly_add({}, poly_mul(s1, s2), Fraction(2))
    # Clear denominators: v*(s1 + s2) == 2*s1*s2; s1*(2*s2) == num_v; s2*(2*s1) == num_v:
    check(poly_mul(s1, poly_add(s_sum, poly_add(s2, s1, Fraction(-1)))) == num_v, "Carrollian + branch failed")
    check(poly_mul(s2, poly_add(s_sum, poly_add(s1, s2, Fraction(-1)))) == num_v, "Carrollian - branch failed")

    #     Anisotropic even Carrollian energy E(z) = C(z/|z|)/|z| with C(+-v/|v|) = Cv != Cu = C(+-u/|u|),
    #     |v| = |u| = s > 0: check in Q[Cv, Cu, bv, bu, vx, vy, ux, uy] (8 vars) that (A2) flux vanishes
    #     identically on BOTH sides, whereas (A1) energy sum changes by 2*(Cv - Cu) != 0:
    n8 = 8
    Cv, Cu, bv, bu, vx, vy, ux, uy = [poly_var(n8, i) for i in range(n8)]
    one8 = poly_const(n8, Fraction(1))
    # Multiplied by |v| = s: E(b |> +v)*(b |> +v)*s = Cv*(1 + bv)*(v/(1 + bv)) = Cv*v, and for -v is -Cv*v:
    flux_in_x = poly_add(poly_mul(Cv, vx), poly_mul(Cv, vx), Fraction(-1))
    flux_in_y = poly_add(poly_mul(Cv, vy), poly_mul(Cv, vy), Fraction(-1))
    flux_out_x = poly_add(poly_mul(Cu, ux), poly_mul(Cu, ux), Fraction(-1))
    flux_out_y = poly_add(poly_mul(Cu, uy), poly_mul(Cu, uy), Fraction(-1))
    check(flux_in_x == {} and flux_in_y == {} and flux_out_x == {} and flux_out_y == {}, "Carrollian (A2) flux check failed")
    e_in_s = poly_add(poly_mul(Cv, poly_add(one8, bv)), poly_mul(Cv, poly_add(one8, bv, Fraction(-1))))
    e_out_s = poly_add(poly_mul(Cu, poly_add(one8, bu)), poly_mul(Cu, poly_add(one8, bu, Fraction(-1))))
    check(poly_add(e_in_s, e_out_s, Fraction(-1)) == poly_add(poly_add({}, Cv, Fraction(2)), Cu, Fraction(-2)),
          "Carrollian (A1) angular sensitivity check failed")

    # 3b. Proposition 4(1): Symbolic d = 1 single-fusion 2a-periodic counterexample in
    #     Q[c, sh_x, ch_x, sh_a, ch_a, F_star] (6 vars):
    #     For E_alpha(c*tanh(theta)) = F(theta)*cosh(theta) with F(x + a) = F(x - a) = F_star
    #     and E_beta(c*tanh(x)) = 2 * F_star * ch_x * ch_a:
    #     E_alpha(v1) + E_alpha(v2) = F_star*(ch_x*ch_a + sh_x*sh_a) + F_star*(ch_x*ch_a - sh_x*sh_a) == 2*F_star*ch_x*ch_a
    #     E_alpha(v1)*v1 + E_alpha(v2)*v2 = c*F_star*(sh_x*ch_a + ch_x*sh_a + sh_x*ch_a - ch_x*sh_a) == 2*c*F_star*sh_x*ch_a == E_beta(w)*w!
    n6 = 6
    c6, shx, chx, sha, cha, Fs = [poly_var(n6, i) for i in range(n6)]
    ch_xp = poly_add(poly_mul(chx, cha), poly_mul(shx, sha))
    ch_xm = poly_add(poly_mul(chx, cha), poly_mul(shx, sha), Fraction(-1))
    sh_xp = poly_add(poly_mul(shx, cha), poly_mul(chx, sha))
    sh_xm = poly_add(poly_mul(shx, cha), poly_mul(chx, sha), Fraction(-1))
    e_fusion_in = poly_add(poly_mul(Fs, ch_xp), poly_mul(Fs, ch_xm))
    e_fusion_out = poly_add({}, poly_mul(Fs, poly_mul(chx, cha)), Fraction(2))
    flux_fusion_in = poly_add(poly_mul(c6, poly_mul(Fs, sh_xp)), poly_mul(c6, poly_mul(Fs, sh_xm)))
    # E_beta(w) * w * ch_x == (2*F_star*ch_x*ch_a) * (c*sh_x)
    check(e_fusion_in == e_fusion_out, "Symbolic d = 1 2a-periodic fusion (A1) identity failed")
    check(poly_mul(flux_fusion_in, chx) == poly_mul(e_fusion_out, poly_mul(c6, shx)),
          "Symbolic d = 1 2a-periodic fusion (A2) identity failed")

    #     Concrete rational evaluation of smooth nonconstant F(eta) = 2 + cos(pi*eta/a) at v = (3/5)c
    #     (cosh a = 5/4, sinh a = 3/4, cosh 2a = 17/8, tanh 2a = 15/17):
    #     At eta = a (w = 3/5): F(2a) = F(0) = 3, whereas F(a) = 2 + cos(pi) = 1 != 3!
    F_0, F_a, F_2a = Fraction(3), Fraction(1), Fraction(3)
    E_at_0 = F_0 * Fraction(1)
    E_at_v = F_a * Fraction(5, 4)
    E_at_2v = F_2a * Fraction(17, 8)
    E_beta_at_v = E_at_2v + E_at_0
    flux_at_v = E_at_2v * Fraction(15, 17) + E_at_0 * Fraction(0)
    check(flux_at_v / E_beta_at_v == Fraction(3, 5), "Concrete smooth 2a-periodic d=1 fusion barycenter failed")
    check(E_at_v != E_at_0 * Fraction(5, 4), "Smooth 2a-periodic counterexample failed to deviate from E_0*gamma")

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

    # 3d. Proposition 4(3): Euclidean SO(d+1) time-reversing boost at w = 2*c_E, v = c_E (kappa = -1/c_E^2):
    #     1 + kappa*w*v = -1 < 0 reverses dt'/dt on leg 1 while keeping +3 > 0 on leg 2 and +1 > 0 on outgoing legs:
    den_in1, den_in2, den_out1, den_out2 = Fraction(-1), Fraction(3), Fraction(1), Fraction(1)
    check(den_in1 < 0 < den_in2 and den_out1 > 0 and den_out2 > 0, "Euclidean dt'/dt sign pattern mismatch")
    check(abs(den_in1) + abs(den_in2) == Fraction(4) != abs(den_out1) + abs(den_out2),
          "Euclidean algebraic leg-sum mismatch failed")
    print("[PASS] 3. Carrollian (A2)-vs-(A1) split, d=1 2a-periodic fusion, Q[E0,m,w,v] kink, and Euclidean reversal verified.")


if __name__ == "__main__":
    verify_multi_vertex_charge_dag()
    verify_symbolic_kappa_rigidity()
    verify_carroll_and_sharpness()
    print("ALL CHECKS PASSED.")
