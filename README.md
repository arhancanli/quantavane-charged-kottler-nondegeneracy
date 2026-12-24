# Non-degeneracy of the charged Riemannian Kottler metrics, and static Einstein–Maxwell black holes with negative cosmological constant

**Arhan Canli** (Quantavane). Preprint, version 1.0, 24 December 2026: `paper/main.pdf`. Not peer reviewed.

A charged Kottler metric is the static black hole with cosmological constant Λ < 0 and an electric field (Reissner–Nordström–anti-de Sitter). With time replaced by a periodic imaginary time it becomes a Riemannian metric on R² × N, g = f dt² + dr²/f + r²γ with f = K + r² − 2M/r^(n−1) + Q²/r^(2n−2) and a closed horizon N of dimension n ≥ 2, Ric γ = (n−1)Kγ, K = 1, 0, −1. The electric field becomes imaginary. The question is whether the linearised Einstein–Maxwell equations, in harmonic and Lorenz gauge, have a solution in L² at this metric. If they have none, solutions with prescribed data at infinity can be constructed near it.

## Results
**Theorem 1.** If N has constant curvature, there is no L² kernel, for every mass and every charge with a non-degenerate horizon, with one exception: K = 1 and

(n+1) r_h² = (n−1)(1 − q),  q = Q²/r_h^(2n−2) < 1.

There the kernel has dimension one. For closed Einstein horizons only modes of tensor type can remain, and there are none, for any charge, under a lower bound on the Lichnerowicz Laplacian of N that is the same as without charge.

**The exception in plain words.** Keep the electric potential fixed and change the size of the hole. If the horizon is a sphere and the potential is below a critical value, there is a smallest temperature; above it there are two holes, a small and a large one, with the same temperature and potential. The exceptional holes are those at the smallest temperature, where the two merge and the specific heat at fixed potential changes sign through infinity. For flat and hyperbolic horizons, and for spheres with a potential at or above the critical value, there is no exception.

**Theorem 2.** Near every other hole whose horizon has constant curvature, or is Einstein with that bound, and for every small change of the metric and of the electric potential at infinity that does not depend on time, there is a stationary charged black hole with these data, unique in a gauge. It is static if the metric at infinity has no time–space components and the vector potential there is zero. The charge need not be small. Examples: flat horizons (black branes) of any temperature T > 0 with a slightly non-uniform potential.

## What is due to others
- Chruściel and Delay ([arXiv:1612.00281](https://arxiv.org/abs/1612.00281)), Chruściel, Delay and Klinger ([arXiv:1701.03718](https://arxiv.org/abs/1701.03718), [arXiv:1708.04947](https://arxiv.org/abs/1708.04947)): the method, and solutions with small matter fields near vacuum metrics, black holes included. For other backgrounds they say that a case-by-case analysis is needed. Lee: the Fredholm theorem. L. L. de Lima, Usula: Yang–Mills fields near flat connections.
- Kodama and Ishibashi: the master equations. The deformation of the potential and the exclusion of scalar modes with frequency not zero are in our paper on [charged black holes](https://github.com/arhancanli/quantavane-charged-black-hole-stability) (version 3.0); the case without charge is in the paper on [Riemannian Kottler metrics](https://github.com/arhancanli/quantavane-kottler-nondegeneracy), with its own credits.
- The exceptional curve belongs to the thermodynamics of charged black holes at fixed potential: Chamblin, Emparan, Johnson and Myers; Peça and Lemos (1999). For n = 2 it is the pole of the heat capacity in equation (53) of Peça and Lemos ([arXiv:gr-qc/9805004](https://arxiv.org/abs/gr-qc/9805004)).
- Mazzeo (1988), quoted from the paper of de Lima: no L² harmonic one-forms on these manifolds.
- Donos and Kailidis (December 2026) and Kolanowski et al. (2024): the smallest eigenvalues at low temperature, for the same linearised equations in another gauge (Donos and Kailidis) and for the Euclidean fluctuation operator of charged black holes (Kolanowski et al.).

## Limits
Nothing is shown about large changes of the data at infinity, about bounds that are uniform near extremality or near the exceptional curve, about extremal holes, about dynamical stability, about magnetic charge, or about a real electric field on the Riemannian metric.

## Programs
Details are in `programs/README.txt`. The proofs do not depend on them, except that the identities of Lemma 4 are verified by `check_reduction.py` and not printed.

| Program | What it does |
|---|---|
| `check_reduction.py` | from the reduced equations to the two master equations, frequency zero included; gauge changes for l = 1. Exact |
| `check_full_metric.py` | all components of the linearised Einstein–Maxwell equations from the full metric, for solutions of the reduced equations. Exact |
| `check_converse.py` | the converse, for frequency not zero. Exact |
| `check_static.py` | the static case from the full metric for general n (needs numpy). Exact |
| `check_gauge_operator.py` | the quadratic form and the inequality of Section 3 |
| `check_signs.py` | vector equations against printed potentials and exact solutions; the exceptional curve; signs |

## Status
Not peer reviewed, and nobody outside the project has checked it. The proofs have not been formalized in a proof assistant. AI tools were used for assistance in all parts of this work: finding and writing the proofs, the programs, the literature search, the internal checks and the text. The author takes responsibility for the content.

## Licence
Copyright (c) 2026 Arhan Canli (Quantavane). Text: CC BY 4.0 (`LICENSE`). Programs: MIT (`LICENSE-CODE`).
