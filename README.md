# Divisor sums in compatible residue classes modulo squares

Manuscript, audit and verification code for

> **Divisor sums in compatible residue classes modulo squares**
> Anonymous

Let `τ(k)` be the number of divisors of `k`. A residue class `a mod n²` is called *compatible* if `a ≡ 1 (mod p)` for every prime `p | n`. Let `Δ(t; n², a)` be the deviation of the divisor sum over the class `a` from the average over coprime classes.

The paper proves the following.

- **Theorem 1.1.** The sum over `n ≤ X` of `max_{a compatible} sup_{t ≤ 2Xn²} |Δ(t; n², a)|` is `o(X² log X)`. The worst class and the worst endpoint may be chosen separately for each `n`.
- **Corollary 1.2.** `Σ_{m,n ≤ X} τ(mn² + n + 1) ~ (3/ζ(2)) X² log X`.

The method is that of Grimmelt–Merikoski (arXiv:2508.17979), who treat `mn² + 1`. The new inputs are:
- a sharper bound for correlations of Kloosterman sums modulo `p²` (Lemma 3.2);
- a bilinear estimate in which the residue class varies with the modulus (Proposition 5.2).

Compatibility keeps the exceptional cases of these estimates under control. The result is qualitative: there is no explicit error term.

## Layout

```
manuscript/
  main.tex, sections/*.tex, references.tex   rewritten manuscript
  main.pdf                                   compiled rewrite (21 pp.)
  original/LMJ_Manuscript_original.pdf      the audited draft (18 pp.)
verification/
  dslib.py               shared helpers (divisor sieve, Kloosterman sums, ...)
  check_mean_term.py     Sec. 2: exact reduction (Prop 2.1), constants C and B, (2.2)-(2.5), Prop 2.2
  check_kloosterman.py   Sec. 3: Weil/Estermann, twisted multiplicativity, Lemmas 3.1-3.4, Cor 3.3, Fact F2
  check_counting.py      Lemma 4.1 (gcd averages); counting facts behind Lemma 8.1
  check_voronoi.py       Lemma 6.1: the Voronoi identity, checked numerically with Bessel functions
  check_exponents.py     exponent bookkeeping of Lemma 5.1, Prop 5.2, Cor 5.3, Prop 7.1, Prop 8.2, Cor A.1
                         (exact rational arithmetic); the smoothing geometry of Sec. 9
  check_theorem1.py      the quantity in Thm 1.1, computed exactly for X <= 120; Cor 1.2 ratios
  run_all.py             runs everything, writes logs/ and logs/SUMMARY.txt
AUDIT.md                 audit report
```

## Running the checks

```
cd verification
python3 run_all.py
```

This needs Python 3.9 or later, numpy and scipy (scipy is used only for the Bessel functions in `check_voronoi.py`). It takes about one minute. All 61 checks pass.

## Building the manuscript

```
cd manuscript
latexmk -pdf main.tex
```
