# Zero-regularity barycentric rigidity of mass-energy equivalence across the kinematic boost quartet

**Tom Maciejewski** · Preprint, 2026 · [Read the paper (PDF)](paper.pdf) · [![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25180378.svg)](https://doi.org/10.5281/zenodo.25180378)

## Abstract

Reaction-sum derivations of mass-energy equivalence $E_0 = m c^2$ from inelastic collisions or radiative recoil determine rest energy only up to additive functions $Q(\alpha)$ of conserved reaction charges: adding any reaction invariant $Q(\alpha)$ (with $Q(\gamma) = 0$ on massless null states) to $m_\alpha c^2\gamma(v)$ preserves Lorentz-frame conservation across oriented spacelike hyperplanes, Newtonian kinetic calibration, and $\Delta\tilde{E}_0 = c^2\Delta m$ while shifting $\tilde{E}_\alpha(0) = m_\alpha c^2 + Q(\alpha)$. Taking the standard $\kappa$-boost ($\kappa \in \mathbb{R}$) and Carrollian ($c = 0$) velocity actions as kinematic inputs, we classify all positive functions $E : B_\varepsilon(0) \to (0, \infty)$ (with zero continuity, measurability, differentiability, or isotropy assumed and no independent momentum postulated) on boosted symmetric elastic collisions of a single species in dimension $d \ge 2$. For every $\kappa \in \mathbb{R}$, inertiality of the energy barycenter $X_E = (\sum_i E_i x_i)/(\sum_i E_i)$ alone forces $E(u) = E_0(1 - \kappa|u|^2)^{-1/2}$ locally on $B_\varepsilon(0)$ and automatically implies additive energy conservation; in the Carrollian branch, barycenter inertiality forces $E(u) = C(u/|u|)/|u|$ for $u \neq 0$ with arbitrary $E(0) > 0$ and positive even $C$, while energy conservation fixes $C$ constant. Defining Newtonian kinetic inertia by $m = \lim_{u \to 0^+} 2(E(u) - E(0))/u^2$, finite $m > 0$ singles out Lorentzian kinematics ($\kappa = 1/c^2 > 0$) among the four boost actions and enforces $E_0 = m c^2$. Sharpness results cover $d = 1$ scattering, the $2a$-periodic rapidity classification for single-speed $d = 1$ fusion, the Galilean barycenter kink, and Euclidean time-reversing rotations.

## What was done

- Conserved-charge counterexample family for reaction-sum laws (Proposition 1): constructs additive conserved-charge shifts E_tilde_alpha(v) = m_alpha c^2 gamma(v) + Q(alpha) (with massless null states E_tilde_gamma = c |p_gamma|, Q(gamma) = 0) that preserve Lorentz-frame conservation across oriented spacelike hyperplanes of finite multi-vertex reaction DAGs, Newtonian kinetic calibration, and Delta E_tilde_0 = c^2 Delta m while shifting rest energy to m_alpha c^2 + Q(alpha).
- Zero-regularity barycentric rigidity, (A2)-only finite-kappa sufficiency, and local ball classification (Theorem 2 & Corollary 3): for an arbitrary positive function E : B_eps(0) -> (0, infty) in dimension d >= 2 (with no continuity, measurability, differentiability, isotropy, or independent momentum assumptions), inertiality of the energy barycenter (A2) alone across boosted symmetric elastic collisions inside B_eps(0) forces E(u) = E_0 (1 - kappa |u|^2)^(-1/2) for all kappa in R (which then satisfies (A1) automatically), whereas in the Carrollian branch (c = 0) (A2) forces E(u) = C(u/|u|)/|u| on u != 0 (leaving E(0) > 0 arbitrary and even angular profiles open until (A1) fixes C constant), singling out Lorentzian boosts among the four specified boost actions when Newtonian kinetic inertia m = lim_{u -> 0+} 2(E(u) - E(0))/u^2 is finite and strictly positive (E_0 = m c^2).
- Sharpness in dimension, fusion quantifiers, Galilean kink, and Euclidean orientation reversal (Proposition 4): proves total non-rigidity of identical-particle elastic scattering in d = 1, proves the exact 2a-periodic rapidity classification F(eta + a) = F(eta - a) for a single fixed-speed 2-to-1 fusion in d = 1 (refuting single-speed rigidity via smooth periodic modulations while recovering full zero-regularity rigidity from fusions on any open speed interval (0, v_*)), derives the exact Galilean energy-barycenter velocity jump, and contrasts algebraic leg-label failure with t'-chronological 2-to-2 breakdown under time-reversing Euclidean SO(d+1) rotations.

## Contents

| File | What it is |
|---|---|
| [`paper.pdf`](paper.pdf) | The paper (11 pages) |
| [`paper.tex`](paper.tex) | Its LaTeX source |
| [`anc/verify.py`](anc/verify.py) | Standalone Python 3 verification suite (standard library only; RuntimeError guards) checking multi-vertex DAG hyperplane conservation with conserved charges over Q, symbolic polynomial-ring proofs of the general-d kappa-norm, (A2)-only longitudinal reduction, local ball bound (1+s)^3 - (1+3s) = s^2(3+s) > 0, and general-d sufficiency, Carrollian anisotropic (A2)-vs-(A1) separation, d = 1 2a-periodic single-fusion counterexamples, and symbolic Q[E_0,m,w,v] Galilean kink identities. |
| [`anc/verification-output.txt`](anc/verification-output.txt) | What the scripts printed when this version was built |

## Checking the computations

```bash
python3 anc/verify.py
```

## Citing this paper

```bibtex
@misc{maciejewski2026barycentricmc2,
  author = {Maciejewski, Tom},
  title  = {Zero-regularity barycentric rigidity of mass-energy equivalence across the kinematic boost quartet},
  year   = {2026},
  note   = {Preprint},
  doi    = {10.5281/zenodo.25180378},
}
```

## Status

This is a preprint and has not been peer reviewed. If you find an error, please open an issue.

## License

The paper is licensed under [CC BY 4.0](LICENSE). The code in `anc/` is under the [MIT License](LICENSE-CODE).
