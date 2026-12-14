# Zero-regularity barycentric rigidity of mass-energy equivalence across the kinematic boost quartet

**Tom Maciejewski** · Preprint, 2026 · [Read the paper (PDF)](paper.pdf) · [![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25204137.svg)](https://doi.org/10.5281/zenodo.25204137)

## Abstract

Whenever a relativistic reaction family admits a nonzero additive species invariant $Q(\alpha)$ vanishing on massless states, reaction-sum conservation and low-speed kinetic calibration alone need not fix absolute rest energy: adding $Q(\alpha)$ to $m_\alpha c^2\gamma(v)$ preserves Lorentz-frame conservation across oriented spacelike hyperplanes, Newtonian kinetic calibration, and $\Delta\tilde{E}_0 = c^2\Delta m$ while shifting $\tilde{E}_\alpha(0) = m_\alpha c^2 + Q(\alpha)$. Taking the standard $\kappa$-boost ($\kappa \in \mathbb{R}$) and Carrollian ($c = 0$) velocity actions on worldline slopes as kinematic inputs, we classify all positive functions $E : B_\varepsilon(0) \cap \Omega \to (0, \infty)$ (with zero continuity, measurability, differentiability, or isotropy assumed and no independent momentum postulated) on orientation-preserving boosted symmetric elastic collisions of a single species in dimension $d \ge 2$. For every $\kappa \in \mathbb{R}$, inertiality of the energy barycenter $X_E = (\sum_i E_i x_i)/(\sum_i E_i)$ alone forces $E(u) = E_0(1 - \kappa|u|^2)^{-1/2}$ and automatically implies additive energy conservation; in the Carrollian branch, barycenter inertiality forces $E(u) = C(u/|u|)/|u|$ ($u \neq 0$) with arbitrary $E(0) > 0$ and positive even $C$ (diverging along every fixed ray, and unrestrictedly as $u \to 0$ iff $\inf C > 0$), while energy conservation fixes $C$ constant. Defining kinetic-curvature inertia by $m = \lim_{u \to 0} 2(E(u) - E(0))/|u|^2$, finite $m > 0$ singles out Lorentzian kinematics ($\kappa = 1/c^2 > 0$), enforces $E_0 = m c^2$, and eliminates positive-energy charge shifts ($Q(\alpha) > -m_\alpha c^2$). Sharpness covers $d = 1$ scattering, $2a$-periodic single-speed $d = 1$ fusion, the Galilean kink, and the $(2 - r_{\mathrm{in}} + r_{\mathrm{out}}) \to (2 + r_{\mathrm{in}} - r_{\mathrm{out}})$ Euclidean leg-reversal law.

## What was done

- Conditional conserved-charge shift construction (Proposition 1): whenever a relativistic reaction family admits a nonzero additive species invariant Q(alpha) vanishing on massless states, adding Q(alpha) to m_alpha c^2 gamma(v) preserves Lorentz-frame conservation across spacelike hyperplanes of finite reaction DAGs, Newtonian kinetic calibration, and Delta E_tilde_0 = c^2 Delta m while shifting rest energy to m_alpha c^2 + Q(alpha).
- Zero-regularity barycentric rigidity across the boost quartet (Theorem 2 & Corollary 3): on any ball B_eps(0) in dimension d >= 2, inertiality of the energy barycenter (A2) alone forces E(u) = E_0 (1 - kappa |u|^2)^(-1/2) and additive energy conservation (A1) for every kappa in R; in the Carrollian branch (c = 0), (A2) forces E(u) = C(u/|u|)/|u| (u != 0) with arbitrary positive even C (diverging along every fixed ray, and unrestrictedly as u -> 0 iff inf C > 0), while (A1) fixes C constant; finite positive kinetic-curvature inertia m > 0 uniquely selects Lorentzian kinematics (E_0 = m c^2) and eliminates positive-energy charge shifts (Q(alpha) > -m_alpha c^2).
- Dimensional, fusion-quantifier, Galilean, and Euclidean chronological sharpness (Proposition 4): proves d = 1 scattering non-rigidity, the 2a-periodic rapidity classification for single-speed d = 1 fusion vs. open-interval recovery, the Galilean barycenter kink, and the exact (2 - r_in + r_out) -> (2 + r_in - r_out) chronological counting law for time-reversing Euclidean SO(d+1) rotations (contrasting 1 -> 3 single reversal with 2 -> 2 double reversal).

## Contents

| File | What it is |
|---|---|
| [`paper.pdf`](paper.pdf) | The paper (12 pages) |
| [`paper.tex`](paper.tex) | Its LaTeX source |
| [`anc/verify.py`](anc/verify.py) | Standalone Python 3 verification suite (standard library only; RuntimeError guards) checking a 2-vertex radiative spacetime DAG across 3 tilted spacelike cuts, symbolic Q-polynomial kappa-norm and arbitrary-energy longitudinal barycenter inversion, Carrollian (A2)-vs-(A1) and inf C = 0 ray/sequence regression checks, d = 1 2a-periodic fusion algebra, Galilean kink in Q[E0,m,w,v], and vector-derived Euclidean single- and double-reversal SO(2)/SO(3) examples. |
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
  doi    = {10.5281/zenodo.25204137},
}
```

## Status

This is a preprint and has not been peer reviewed. If you find an error, please open an issue.

## License

The paper is licensed under [CC BY 4.0](LICENSE). The code in `anc/` is under the [MIT License](LICENSE-CODE).
