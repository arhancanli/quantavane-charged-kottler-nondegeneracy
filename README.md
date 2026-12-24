# Non-degeneracy of the charged Riemannian Kottler metrics, and static Einstein–Maxwell black holes with negative cosmological constant

**Arhan Canli** (Quantavane). Preprint, version 2.0, 24 December 2026: `paper/main.pdf`. Not peer reviewed.

A charged Kottler metric is the static black hole with cosmological constant Λ < 0 and an electric field (Reissner–Nordström–anti-de Sitter). With time replaced by a periodic imaginary time it becomes a Riemannian metric on R² × N, g = f dt² + dr²/f + r²γ with f = K + r² − 2M/r^(n−1) + Q²/r^(2n−2) and a closed horizon N of dimension n ≥ 2, Ric γ = (n−1)Kγ, K = 1, 0, −1. The electric field becomes imaginary. The question is whether the linearised Einstein–Maxwell equations, in harmonic and Lorenz gauge, have a solution in L² at this metric. If they have none, solutions with prescribed data at infinity can be constructed near it.

## Results
**Theorem 1.** If N has constant curvature, there is no L² kernel, for every mass and every charge with a non-degenerate horizon, with one exception: K = 1 and

(n+1) r_h² = (n−1)(1 − q),  q = Q²/r_h^(2n−2) < 1.

There the kernel has dimension one. For closed Einstein horizons only modes of tensor type can remain, and there are none, for any charge, under a lower bound on the Lichnerowicz Laplacian of N that is the same as without charge.

**The exception in plain words.** Keep the electric potential fixed and change the size of the hole. If the horizon is a sphere and the potential is below a critical value, there is a smallest temperature; above it there are two holes, a small and a large one, with the same temperature and potential. The exceptional holes are those at the smallest temperature, where the two merge and the specific heat at fixed potential changes sign through infinity. For flat and hyperbolic horizons, and for spheres with a potential at or above the critical value, there is no exception.

**Theorem 2.** Near every other hole whose horizon has constant curvature, or is Einstein with that bound, and for every small change of the metric and of the electric potential at infinity that does not depend on time, there is a stationary charged black hole with these data, unique in a gauge. It is static if the metric at infinity has no time–space components and the vector potential there is zero. The charge need not be small. Examples: flat horizons (black branes) of any temperature T > 0 with a slightly non-uniform potential.

**Theorem 4 (extremal holes, version 2.0).** If the horizon is degenerate and Q ≠ 0, the horizon is a cusp at infinite distance, and imaginary time may have any period. Then there is no L² kernel at all: no exceptional curve is left. The potential at infinity and the condition that the horizon is degenerate determine the hole together.

**Theorem 5 (extremal holes, K = 1 and 0).** We treat K = 1 and K = 0 here. Take a static potential at infinity with a harmonic of eigenvalue k² > 0 (l ≥ 2 on the sphere). Exactly one linear perturbation with this potential is square integrable at the horizon, and it is bounded there if and only if k² ≥ 2(n−1)²K + 2(n−2)(n+1)r_h². If k² is smaller, every such perturbation is unbounded there. For a sphere and n ≥ 3 it is unbounded for l = 2, …, n−1 and every size of the hole; the coefficient is never zero. For n = 2 it is always bounded (l ≥ 2 on the sphere).

**Theorem 6 (dyonic holes, n = 2).** With an electric charge Q_e and a magnetic charge Q_m there is no L² kernel, extremal holes included, with one exception: K = 1 and 3r_h² = 1 − q_e − 3q_m, where q_e = Q_e²/r_h², q_m = Q_m²/r_h². There the temperature is stationary in r_h at fixed electric potential and fixed magnetic charge. Theorem 2 holds near all other dyonic holes that are not extremal, except that we do not claim that a solution is static.

## What is due to others
- Chruściel and Delay ([arXiv:1612.00281](https://arxiv.org/abs/1612.00281)), Chruściel, Delay and Klinger ([arXiv:1701.03718](https://arxiv.org/abs/1701.03718), [arXiv:1708.04947](https://arxiv.org/abs/1708.04947)): the method, and solutions with small matter fields near vacuum metrics, black holes included. For other backgrounds they say that a case-by-case analysis is needed. Lee: the Fredholm theorem. L. L. de Lima, Usula: Yang–Mills fields near flat connections.
- Kodama and Ishibashi: the master equations. The deformation of the potential and the exclusion of scalar modes with frequency not zero are in our paper on [charged black holes](https://github.com/arhancanli/quantavane-charged-black-hole-stability) (version 3.0); the case without charge is in the paper on [Riemannian Kottler metrics](https://github.com/arhancanli/quantavane-kottler-nondegeneracy), with its own credits.
- The exceptional curve belongs to the thermodynamics of charged black holes at fixed potential: Chamblin, Emparan, Johnson and Myers; Peça and Lemos (1999). For n = 2 it is the pole of the heat capacity in equation (53) of Peça and Lemos ([arXiv:gr-qc/9805004](https://arxiv.org/abs/gr-qc/9805004)).
- Extremal holes: Horowitz, Kolanowski and Santos ([arXiv:2210.02473](https://arxiv.org/abs/2210.02473), [arXiv:2211.01385](https://arxiv.org/abs/2211.01385), [arXiv:2510.18947](https://arxiv.org/abs/2510.18947)) found the exponents of static modes at the horizon and that static sources make extremal horizons singular; for flat horizons see also Maeda, Okamura and Koga ([arXiv:1107.3677](https://arxiv.org/abs/1107.3677)) and Hartnoll and Hofman ([arXiv:1201.3917](https://arxiv.org/abs/1201.3917)). What Theorem 5 adds is that the coefficient is never zero.
- Magnetic charge: the curve for Q_e = 0 belongs to the thermodynamics at fixed charge (Chamblin, Emparan, Johnson and Myers). Monteiro and Santos ([arXiv:0812.1767](https://arxiv.org/abs/0812.1767)) studied the negative mode at fixed charge for Λ = 0; Hawking and Ross ([arXiv:hep-th/9504019](https://arxiv.org/abs/hep-th/9504019)) explained how duality exchanges fixed potential and fixed charge; Rosero ([Zenodo, December 2026](https://doi.org/10.5281/zenodo.25305594)) computed small eigenvalues at dyonic holes of low temperature.
- Mazzeo (1988), quoted from the paper of de Lima: no L² harmonic one-forms on these manifolds.
- Donos and Kailidis (December 2026) and Kolanowski et al. (2024): the smallest eigenvalues at low temperature, for the same linearised equations in another gauge (Donos and Kailidis) and for the Euclidean fluctuation operator of charged black holes (Kolanowski et al.).

## Limits
Nothing is shown about large changes of the data at infinity, about bounds that are uniform near extremality or near the exceptional curve, about nonlinear solutions near extremal holes, about extremal holes with Q = 0, about quantum corrections at low temperature (the zero modes of the throat), about dynamical stability, about magnetic charge for n ≥ 3, or about a real electric field on the Riemannian metric. For the extremal metrics it is shown that zero is not an eigenvalue, not that the operator is invertible.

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
| `check_exponents.py` | exponents of static modes at an extremal horizon, from the full metric, K = 1 and 0, general n. Exact |
| `check_extremal.py` | the algebra of Section 9, exact; limits at infinity and signs for samples, floating point |
| `check_dyonic.py` | boundary terms, the relation for l = 1 and the exceptional curve of Section 10, exact; signs for samples, floating point |

No program tests Section 10 from the full metric.

## Changes
Version 2.0 (24 December 2026): Sections 9 and 10 (Theorems 4, 5 and 6), three programs, more references. The numbers of the theorems, lemmas and equations of version 1.0 have not changed; its Section 9 is now Section 11. The results of version 1.0 are unchanged.

## Status
Not peer reviewed, and nobody outside the project has checked it. The proofs have not been formalized in a proof assistant. AI tools were used for assistance in all parts of this work: finding and writing the proofs, the programs, the literature search, the internal checks and the text. The author takes responsibility for the content.

## Licence
Copyright (c) 2026 Arhan Canli (Quantavane). Text: CC BY 4.0 (`LICENSE`). Programs: MIT (`LICENSE-CODE`).
