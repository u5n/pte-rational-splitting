# Removing the finite exceptional set in Proposition 2.28 of Misawa, Sawa and Špiranec

Separate computational note, 24 December 2026. Run the commands below from the directory containing this note. We use Ryutaro Misawa, Masanori Sawa and Filip Špiranec, [Rational Designs and Prouhet–Tarry–Escott Problems, arXiv:2611.25516v1](https://arxiv.org/abs/2611.25516v1), 19 November 2026. See [Theorem 2.27 and Proposition 2.28, p. 17](https://arxiv.org/pdf/2611.25516v1#page=17) and [Appendix B.2, pp. 53 ff.](https://arxiv.org/pdf/2611.25516v1#page=53) for the definitions and necessary tests. The contribution here is a rational-root check of the entire exceptional locus for those tests.

**Claim.** For every nonzero rational u other than 1 and −1, the ordered pair in MSS (2.15), even allowing block interchange, is inequivalent over Q to either of the two constructions specified in Proposition 2.28. For comparator (i) the rational parameter must be in the domain of [7, (3.8)] in MSS. For comparator (ii) the parameters of [8, (3.27)–(3.30)] may be arbitrary subject to rationality of all twelve entries of (3.30). This includes every ordering of repeated entries. No assertion about further families is intended.

## Reduction

Multiply every occurrence in both blocks by u⁵. This common nonzero scaling clears all negative powers in (2.14) and gives twelve integer polynomials of degree at most ten. Call the two lists R and T, with the plus occurrence followed by the minus occurrence at each displayed center. The only poles of the given Laurent formulas in the affine u-line are at zero. The two excluded values ±1 are never used as proper parameters. The code also checks equality of the first five power sums as polynomial identities and that the sixth-power difference has no allowed rational root.

For comparator (i) put v_i=6R_i−ΣR_j. The identity 4Σv_i⁴−(Σv_i²)²=0 is necessary by [Appendix B.2](https://arxiv.org/pdf/2611.25516v1#page=53). It is invariant as a vanishing condition under translation, nonzero common scaling and row interchange, since the first four power sums agree. Its left side is a polynomial of degree 40 with no allowed rational root.

For comparator (ii) use the matched-pair condition proved in the same appendix. Each block must admit three disjoint pairs with equal corresponding sums. If x_i,y_i denote their signed within-pair differences, a necessary additional condition is

    Σ_i (x_i+y_i)(x_i−y_i)³ = 0.

Translation preserves all these tests. Common scaling multiplies the last expression by its fourth power, and swapping rows negates it. The necessary condition applies to the rational occurrences themselves and requires no inversion of the comparator's parametrization.

Take all 15 pairs of distinct occurrence indices in each row. Of the 225 differences of sums, exactly three vanish identically. In zero-based order these are the diagonal matches on (0,1), (2,3), (4,5). None of the other 222 has a rational root in the stated domain. Thus this is the only possible matching up to reordering the three pairs. Simultaneously reversing the two differences in one matched pair leaves its summand unchanged. The eight relative sign choices give four polynomials of degree 40 and four of degree 39, using half-differences to drop the common factor 16. None has an allowed rational root. This proves the claim.

## Finite certificate

Run **python -B mss.py** here. All coefficients use Python integers. Strip powers of u and the integer content of each nonzero polynomial. For constant and leading coefficients a and b, a rational zero s/t in lowest terms, t positive, requires s dividing a and t dividing b. The program tries every signed divisor pair with coprime entries, skipping only the excluded values, and evaluates the homogeneous polynomial exactly. The computation has no guessed cutoff for either numerator or denominator.

A second check **python -B mss_interpolate.py** evaluates (2.14) directly at the eleven integers 1 through 11, including the degenerate point only as an interpolation input. The degree bound makes these values unisolvent. It compares all twelve polynomials with the first implementation, recomputes rational linear factors with SymPy, and considers all 64 independent orderings. The transcript is in mss.log. Both use the same published necessary conditions. They do not independently establish the literature's other claims. This note was developed with AI assistance and has no peer-review or formal-verification status.
