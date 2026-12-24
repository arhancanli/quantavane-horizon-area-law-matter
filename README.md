# The areas of the black hole and cosmological horizons of static spacetimes with matter

**Arhan Canli** (Quantavane). Preprint, version 1.1, 24 December 2026: [`paper/main.pdf`](paper/main.pdf). Not peer reviewed.

## The result
Consider a static region between a black hole horizon of area A_b and a cosmological horizon of area A_c, with cosmological constant Λ > 0 (units G = c = 1).

**Theorem 1.** If the matter obeys the dominant energy condition, then

(A) A_b + A_c + √(A_b A_c) ≤ 12π/Λ.

The region is S² × [0,1], both horizons are nondegenerate, and the metric is smooth across them. No symmetry is assumed, and the state need not be close to a known solution.

**Corollary 2.** For charge e (electric and magnetic together, Gauss units) and otherwise uncharged matter, 4Λe² ≤ 1 and A_b + A_c + √(A_b A_c) ≤ (6π/Λ)(1 + √(1 − 4Λe²)). If both areas are at least 4πe/√Λ, a stronger bound holds, with equality for Reissner-Nordström-de Sitter.

**Proposition 7.** If the light rays that join equal fractions of the two areas span a smooth null hypersurface, there is an exact formula for the difference of the two sides of (A). Then equality holds only for the Schwarzschild-de Sitter and Nariai solutions.

## What it says in simple cases
- No matter: for Schwarzschild-de Sitter there is equality for every mass. So for a black hole of given area below 4π/Λ the other horizon is largest for the Schwarzschild-de Sitter solution.
- A charged black hole held by a string (C-metric, outside the theorem): an exact formula shows that (A) holds strictly; with a strut of negative energy it fails.
- One horizon (A_b → 0): A_c ≤ 12π/Λ, the area in de Sitter space. This is known under weaker conditions.
- Small Λ, black hole fixed, with r_c = √(3/Λ) − 𝓜: the inequality reads r_b ≤ 2𝓜. This is only a reading of the formula.

## What was known
- K. Maeda, T. Koike, M. Narita, A. Ishibashi ([arXiv:gr-qc/9712029](https://arxiv.org/abs/gr-qc/9712029), Theorem 2) derived (A) in 1997, without equilibrium, with the dominant energy condition and the hypothesis that the null hypersurfaces between the horizons carry a suitable foliation. For static states this hypothesis is removed here.
- G. W. Gibbons ([arXiv:hep-th/9809167](https://arxiv.org/abs/hep-th/9809167), (44)) obtained (A) in 1998 for time symmetric slices, a static one for example, if an inverse mean curvature flow runs from one horizon to the other. Its existence is assumed there; without it (A) can fail for time symmetric slices that are not static. Version 1.0 did not cite this work.
- The integral identity on null hypersurfaces: P. T. Chruściel, T.-T. Paetz ([arXiv:1401.3789](https://arxiv.org/abs/1401.3789), (40)), with Λ P. T. Chruściel, L. Ifsits ([arXiv:1603.07018](https://arxiv.org/abs/1603.07018), (5.34)); from a horizon J. Tafel ([arXiv:1505.07775](https://arxiv.org/abs/1505.07775)). Between two finite sections of a null hypersurface, for Λ ≤ 0: G. Alexandre ([Zenodo, December 2026](https://doi.org/10.5281/zenodo.25484739)).
- The level set method: D. Stern ([arXiv:1908.09754](https://arxiv.org/abs/1908.09754)); S. Hirsch, D. Kazaras, M. Khuri ([arXiv:2002.01534](https://arxiv.org/abs/2002.01534)). Proposition 3 of the paper is their Proposition 3.2 with the cosmological constant added. For the average area of level sets on closed manifolds with positive scalar curvature see S. Hirsch, D. Kazaras, M. Khuri, Y. Zhang ([arXiv:2209.12857](https://arxiv.org/abs/2209.12857)). Added here: its use between two horizons, the limit to a null hypersurface, and the choice of this hypersurface by transport of the area.
- With the null energy condition and a nonnegative energy density on horizons, other statements: [area bounds](https://github.com/arhancanli/quantavane-horizon-area-bound) and [the inequality near the Schwarzschild-de Sitter and Nariai solutions](https://github.com/arhancanli/quantavane-static-horizon-area-law).
- Without equilibrium (A) can fail, already for time symmetric initial data with nonnegative energy density: see the references in the paper.

## What is not shown
- (A) under weaker conditions on the matter. Under the null energy condition alone it is false: Schwarzschild-de Sitter with a smaller constant Λ' < Λ is a counterexample, with negative energy density. With the null energy condition and a nonnegative density the question is open.
- Several black holes, rotating states, degenerate horizons, regions other than S² × [0,1].
- That equality in (A) holds only for the two solutions named above, if the null hypersurface is not smooth. The paper names two quoted theorems that one would need.

## Programs
Python 3.9 or newer; numpy, and scipy for `spacelike.py`. Each program ends with one RESULT line and contains controls: wrong formulas that it has to reject. No proof depends on a program.

| Program | What it tests |
|---|---|
| `exact_checks.py` | exact: the pointwise algebra behind the integral identity, relations between the horizons of the Reissner-Nordström-de Sitter and Kerr-de Sitter metrics, the margin for the C-metric |
| `spacelike.py` | floating point: the integral identity on spacelike hypersurfaces in Schwarzschild-de Sitter that are not spherical, and the limit to a null hypersurface with a crease |
| `null_identity.py` | floating point: the identity on null hypersurfaces that are not spherical |
| `kds.py` | floating point: its consequences for Kerr-de Sitter |

    cd programs && ./run_and_check.sh python3 exact_checks.py

The paper compiles with any LaTeX: `pdflatex main.tex` twice.

## Status
Not peer reviewed, and nobody outside the project has checked it. The proofs have not been formalized in a proof assistant. AI tools were used for assistance in all parts of this work: finding and writing the proof, the programs, the literature search, the internal checks and the text. The author takes responsibility for the content.

## Licence
Copyright (c) 2026 Arhan Canli (Quantavane). Text: CC BY 4.0 (`LICENSE`). Programs: MIT (`LICENSE-CODE`).
