Programs for "Non-degeneracy of the charged Riemannian Kottler metrics and static Einstein-Maxwell black holes with negative
cosmological constant" (Arhan Canli, Quantavane). Python 3. Only check_static.py needs numpy. Each takes about two seconds or less, check_static.py
a few seconds. The optional argument is a random seed. A program ends with "RESULT ALL CHECKS PASSED" and exit code 0, or with exit code 1.
Every program contains a control: a wrong variant that it has to reject.
Names in the programs and their numbers in the paper: (Mx) is (14), (E1) to (E4) are (15) to (18), (E6) is (19).

check_reduction.py        Section 4 and 6.1: from the reduced equations to the two master equations, for every frequency, frequency 0 and m = 0
                          included; the static case of (E3); the changes under the remaining gauge fields for l = 1. Exact.
check_full_metric.py      independent of the reduced and of the printed equations: the linearised Einstein-Maxwell equations from the full metric
                          and potential in Riemannian signature. The solutions of the reduced equations of scalar, vector and tensor type solve
                          all components (D = 4 with any K; D = 5, 6 with K = 0). Exact.
check_converse.py         the converse for frequency not 0: the reduced equations are linear combinations of the full ones at a point; for l = 1
                          only those that Section 6.1 uses. Exact. Uses check_full_metric.py.
check_static.py           the static case from the full metric for general n and any K; "general" or "l1" as second argument. Exact. Needs numpy.
check_gauge_operator.py   Section 3: the quadratic form of the gauge operator on Killing fields of anti-de Sitter space, exact; the inequality
                          a_T a_eta > 4 k^2 f at 150000 random points and the two polynomials, floating point.
check_signs.py            the vector equations against the potentials printed by Kodama and Ishibashi and against two exact solutions, exact; the
                          Jacobian of (beta, Phi) and its zero, C >= 0, f >= (1-s)^2, floating point.
check_exponents.py        Section 9.4, Proposition 13: the exponents of static modes at an extremal horizon from the full metric AdS2 x N, K = 1 and 0, general n.
                          Exact. Controls: random k^2, and a wrong factor under the root.
check_extremal.py         Section 9: the algebra of Lemmas 10 and 11, Proposition 13 and Theorem 5, exact; in floating point, for samples, lim p v' > 0 at
                          infinity (Theorem 5 (a)), C >= 0 at extremality, and the inequality of Lemma 11.
check_dyonic.py           Section 10: (44), the boundary terms, (45) from formal series in two ways, the exceptional curve, exact; in floating point, for
                          samples, l_S > 0 and l_V > 0, and the limit m -> 0 against the value for l = 1. Control: the opposite sign in (45).
run_and_check.sh          used by the workflow

"Exact" means exact fractions, or exact modulo a prime (2^61-1; 2^29-3 in check_static.py) at random values of all parameters. An identity
that holds for random values modulo the prime is false only with a probability of about degree/p. This is a check, not a proof. The floating
point parts are samples. The identities of Lemma 4 in the paper are verified by check_reduction.py and are not printed there; the other proofs do
not depend on the programs.
