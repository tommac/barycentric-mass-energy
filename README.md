# Zero-regularity barycentric rigidity of mass-energy equivalence and the kinematic signature quartet

**Tom Maciejewski** · Preprint, 2026 · [Read the paper (PDF)](paper.pdf) · [![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24910065.svg)](https://doi.org/10.5281/zenodo.24910065)

## Abstract

Derivations of mass-energy equivalence $E_0=m c^2$ from inelastic collisions or radiation recoil (Einstein; Ehlers–Rindler–Penrose; Rohrlich; Sonego–Pin; Feigenbaum) assume smoothness of $E(\vec{v})$ and—as we prove in a rigorous obstruction proposition—fix rest energy only up to an additive function $Q(\alpha)$ of conserved reaction charges (such as particle count in elastic mechanics or baryon number in nuclear physics), leaving $\tilde{E}_\alpha(\vec{v})=m_\alpha c^2\gamma(v)+Q(\alpha)$ consistent with frame-invariant conservation across all spacelike hyperplanes, $\Delta\tilde{E}_0=c^2\Delta m$, and $\tilde{E}_0(\gamma)=0$. We resolve both obstructions using purely elastic two-body collisions of a single species in dimension $d\ge2$, assuming zero regularity (neither continuity, measurability, differentiability, nor isotropy of $E:\Omega\to(0,\infty)$), no momentum vector or four-vector postulate, no radiation, and no inelasticity. Requiring only energy conservation and inertial motion of the energy barycenter $\vec{X}_E=(E_1\vec{x}_1+\dots+E_n\vec{x}_n)/(E_1+\dots+E_n)$ across boosted symmetric scatterings $(\vec{v},-\vec{v})\to(R\vec{v},-R\vec{v})$, a five-line algebraic argument classifies all solutions across Lorentzian ($\kappa=1/c^2>0$), Galilean ($\kappa=0$), Euclidean ($\kappa=-1/c_E^2<0$), and Carrollian ($c=0$) boost kinematics. Positive rest energy ($E_0>0$) and positive Newtonian inertia ($m>0$) coexist if and only if the signature is Lorentzian, upgrading $E(\vec{u})$ to $m c^2(1-|\vec{u}|^2/c^2)^{-1/2}$ with $E_0=m c^2$. Counterexamples prove sharpness in $d$, barycentric inertiality, and signature.

## What was done

- Conserved-charge obstruction to inelastic and radiative proofs (Proposition 1): proves that adding any conserved reaction invariant Q(alpha) to m_alpha c^2 gamma(v) preserves frame-invariant conservation across all spacelike hyperplanes, Delta E_0 = c^2 Delta m, and E_0(gamma) = 0 while shifting rest energy to m_alpha c^2 + Q(alpha).
- Zero-regularity barycentric rigidity and kinematic quartet classification (Theorem 2 & Corollary 3): for an arbitrary positive set-theoretic function E(v) > 0 in dimension d >= 2 (with zero continuity, measurability, differentiability, isotropy, or momentum assumptions), energy conservation and inertial motion of the energy barycenter in boosted symmetric elastic collisions classify all solutions across Lorentzian, Galilean, Euclidean, and Carrollian boost kinematics, uniquely singling out Lorentzian signature and E_0 = m c^2 when E_0 > 0 and m > 0.
- Sharpness in dimension, barycentric inertiality, and signature (Proposition 4): proves complete non-rigidity in d = 1 elastic scattering (and instant recovery via one symmetric fusion), derives the exact Galilean energy-barycenter velocity kink, and establishes global non-existence in Euclidean signature under orientation-reversing rotations.

## Contents

| File | What it is |
|---|---|
| [`paper.pdf`](paper.pdf) | The paper (10 pages) |
| [`paper.tex`](paper.tex) | Its LaTeX source |
| [`anc/verify.py`](anc/verify.py) | Standalone Python 3 verification suite (standard library only; under a second) checking the conserved-charge boost identity, exact rational kappa-norm and 2D collision sufficiency identities, Carrollian branch, Galilean kink, and Euclidean orientation-reversal breakdown. |
| [`anc/verification-output.txt`](anc/verification-output.txt) | What the scripts printed when this version was built |

## Checking the computations

```bash
python3 anc/verify.py
```

## Citing this paper

```bibtex
@misc{maciejewski2026barycentricmc2,
  author = {Maciejewski, Tom},
  title  = {Zero-regularity barycentric rigidity of mass-energy equivalence and the kinematic signature quartet},
  year   = {2026},
  note   = {Preprint},
  doi    = {10.5281/zenodo.24910065},
}
```

## Status

This is a preprint and has not been peer reviewed. If you find an error, please open an issue.

## License

The paper is licensed under [CC BY 4.0](LICENSE). The code in `anc/` is under the [MIT License](LICENSE-CODE).
