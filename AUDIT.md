# Audit: *Divisor sums in compatible residue classes modulo squares*

Draft audited: `manuscript/original/LMJ_Manuscript_original.pdf` (18 pp., Lithuanian Math. J. submission format).
Rewrite: `manuscript/main.tex` → `manuscript/main.pdf` (21 pp.).

## 1. Summary

**No gap in the logic was found.** Every step of every proof was re-derived by hand, and the conclusions hold:
- the exact reduction;
- the mean term and its constants;
- the prime-square Kloosterman lemma;
- the gcd average;
- the pair and bilinear estimates;
- the Voronoi identity;
- the factorable discrepancy bound;
- the density argument;
- the removal of smoothing.

There is **one incorrect formula** (§3.1 below): the exact evaluation of `Kl₂(A; p²)` in the proof of Lemma 5. It is a notational slip, and the proof is correct once its variables are read the right way. Several other passages were unclear or loosely worded (§3.2–3.8).

**Numerical checks:** 61 checks in six scripts, all passing (§2). They include:
- a direct numerical confirmation of the Voronoi identity to relative precision 10⁻¹²;
- exhaustive tests of the prime-square correlation bounds for small primes.

**The prose was rewritten for readability:**
- every symbol is defined before use;
- heavily overloaded symbols are renamed (§4);
- each cited input is stated as a numbered Fact;
- the role of the compatibility condition is explained where it is used.

## 2. Verification

Run `python3 verification/run_all.py` (numpy and scipy; about one minute). Logs go to `verification/logs/`.

| Script | Result | What is checked |
|---|---|---|
| `check_mean_term.py` | 11/11 | Prop 2.1 exactly in rational arithmetic for M, N ≤ 40. The Möbius formula for coprime divisor sums and its expansion (2.2). The averages (2.3)–(2.5). `ζ'(2)` by Euler–Maclaurin, and `Σ log p/(p²−1) = −ζ'(2)/ζ(2)`. Prop 2.2 for seven (M, N) up to 300 (error/scale ≤ 0.005). The sets `A_n`. |
| `check_kloosterman.py` | 27/27 | Kl₂ is real; twisted multiplicativity; the Estermann–Weil bound and the uniform `2^ω` bound (q < 200). The exact p² formula (Lemma 3.1) for p ≤ 17, and the failure of the draft's printed version. Lemma 3.2 over all parameters for p = 3, 5, 7 and for p = 11 with one parameter sampled (worst constant 2.97; the proof allows 16). Lemma 3.4 for p ≤ 13. Fact F2 for primes up to 61. Cor 3.3. The unit average of Kl₂ used in the Voronoi step. |
| `check_counting.py` | 8/8 | Lemma 4.1 and its pointwise steps for many cube-free q and V ≤ 120. `r₂ ≤ 4τ`, `Σ (a,q) ≤ Yτ(q)`. The structure of `h(n)`, the `O(Y^{1/2})` count of its values, the tail `Σ_{h>H} 1/h ≪ H^{-1/2}`, and a sanity check of the sieve input. |
| `check_voronoi.py` | 2/2 | The Voronoi identity (Lemma 6.1) for ten (q, a) at T = 3000, with both sides computed independently: agreement to 6·10⁻¹³. Swapping the two Kloosterman signs breaks it, which confirms the signs. |
| `check_exponents.py` | 11/11 | All exponent bookkeeping in Lemma 5.1, Prop 5.2, Cor 5.3, Prop 7.1 (prefactor, three terms, final bounds), Prop 8.2 (three terms, positivity of the saving) and Cor A.1, in exact rational arithmetic. The support claim for the smoothing in §9. |
| `check_theorem1.py` | 2/2 | The quantity in Theorem 1.1, computed exactly for X ≤ 120 (see below). |

**Theorem 1.1 numerically.** The sum `Σ_{n≤X} max_{a∈A_n} sup_t |Δ(t; n², a)|`, divided by `X² log X`, behaves as follows:
- it decreases steadily: 0.362 (X = 10), 0.222 (X = 40), 0.159 (X = 100), 0.151 (X = 120);
- the fitted decay exponent is about −0.36;
- the same quantity over *all* primitive classes is only slightly larger (0.176 at X = 120).

This cannot confirm an `o(·)` statement, but it is consistent with the theorem. Over the same range, `S(X,X) / (C X² (3 log X + B))` is 0.994 at X = 120.

## 3. Mathematical review

1. **Incorrect formula in the proof of Lemma 5 (draft p. 5).**
   - The draft writes `Kl₂(A; p²) = Σ_{y mod p, y⁻² = A} e_{p²}(A ȳ + y)`. The condition must be `y² ≡ A (mod p)`.
   - With `y⁻² ≡ A` the phase is not even well defined modulo p², and the formula is numerically false from p = 7 on. It happens to agree for p = 3, 5, where `y⁴ = 1`.
   - The system of equations in the proof is correct if its variables are the inverses `z = ȳ`. With these, `y² ≡ A` becomes `z⁻² = A`, and the linear equation has coefficients `A_i z_i`.
   - The rewrite (Lemma 3.1 and the proof of Lemma 3.2) states the formula correctly, proves it, and makes the change of variable explicit. The conclusion of Lemma 5 is unaffected.
2. **Lemma 5, case analysis.** The draft's sentence "There are no solutions unless H = 0, and otherwise there are O(p) solutions" is ambiguous. The rewrite says which case gives which count. It also notes that x₀ is determined by z₁, which is what makes the count a count of points.
3. **The prime-modulus bounds (draft §5).**
   - The paragraph deriving the two displayed bounds from the Fouvry–Kowalski–Michel theorem says "in the excluded cases the pointwise Weil bound gives O(p)". It does not say which cases are excluded.
   - In particular, the case `A₁ = A₂`, `H ≢ 0` needs the nonzero frequency, not the "odd multiplicity" clause.
   - The rewrite (Fact F2 and the paragraph after it) goes through all cases.
4. **Lemma 8 (pair estimate).**
   - The draft compresses the frequency sum after Poisson summation into one sentence. The rewrite writes out the bound for nonzero frequencies: it expands `(h, rad Q)` and sums.
   - The rewrite also states explicitly that the diagonal shifts use the uniform `2^{ω(Q)}` bound with nonunit arguments, and why the shifted weight is still a smooth weight at scale L.
5. **Average correction (draft (7.4)).** The draft's sketch of the case `t² < T` was hard to follow. The rewrite (Lemma 6.2) gives a complete dyadic argument. It notes that `1/T ≤ t²/T ≤ T`, so the logarithmic factor in (6.1) is harmless.
6. **The kernel `f(x, y)` (draft §7).** The draft prints `Ψ±(LT/D²) e^{x−2y}`; it should be `Ψ±((LT/D²) e^{x−2y})`. The rewrite also handles the factor `t^{−1/2}` as a bounded weight on the modulus, rather than inside the kernel. This is simpler and equivalent.
7. **Proposition 12 → Corollary 10.** The draft does not list the hypotheses needed for the inner application. The rewrite lists them: `r₀` and `s₀w₀` are coprime, and `s₀w₀` is odd and cube-free.
8. **Proposition 4, error terms.** The averages give `O(log² 2N)` in (2.5) (draft: `log³`); the stated `M log³(2MN)` is still valid. The draft's "with a smaller exponent first" step for `E(n)/a(n) ≪ n^ε` is written out in the rewrite.
9. **Theorem 1 and Corollary 2.** No issues; every inequality in §§9–10 was checked, including:
   - the support of `1_{k≤t} − ψ_j(k/X³)`;
   - the Shiu hypotheses at each use;
   - `Xn² + n + 1 ≤ 2Xn²`.

### Points for the author
- **References.**
  - Checked: Grimmelt–Merikoski arXiv:2508.17979 (title, authors, and its use of `mn² + 1`), and FKM in Phil. Trans. R. Soc. A 373 (2015).
  - Not checked: the exact numbering of the cited results inside [GM] (Lemma 2.1, Lemma 2.2 eq. (2.5), Theorem 1.4, Remark 1.2(2), eq. (5.3), Section 4), [FKM, Corollary 3.3], [Kou, Theorem 20.3] and [IK, §4.5].
- **Added reference.** Estermann (Mathematika 8, 1961) was added for the Kloosterman bound at prime powers, because [GM] cites it for this bound.
- **Shiu's bound.** The rewrite states the form with `y/q ≥ x^{ε₀}`, as in the draft. It follows from Shiu's original hypotheses (`x^{α} ≤ y`, `q ≤ y^{1−β}`), but the author may want to cite the exact form used.
- **Sieve constant in Lemma 13.** The claim that the upper-bound sieve constant is absolute for sieving primes up to `X^{1/100}` is standard but only asserted. A one-line reference (e.g. the fundamental lemma or Selberg's upper bound sieve) would help a referee.
- **MSC.** The draft gives 2010 codes; the rewrite uses MSC 2020. The codes are the same.

## 4. Presentation changes

- **Introduction.**
  - It now explains what Δ measures, what "compatible" means in words, and why the order of quantifiers matters.
  - It says exactly where compatibility is used, and gives the trivial bound for comparison.
- **Notation** is collected in §1.5. Cited inputs are Facts F1–F4: Weil–Estermann, Fouvry–Kowalski–Michel, Shiu, and the classical uniform estimate.
- **Overloaded symbols renamed:**

  | Draft | Meanings in draft | Rewrite |
  |---|---|---|
  | `d(k)` | divisor function; also summation variable `d` | `τ(k)` |
  | `A` | Kloosterman argument, decay exponent, divisor-weight exponent | `A` (argument only), `J` (decay), `m` (weight) |
  | `κ` | divisor-loss constant, Voronoi correction `κ_t(ℓ)`, power saving `κ_η` | `κ`, `Kl^av(ℓ; t)`, `ϖ_η` |
  | `B` | constant in the main term; bilinear sum | `B`; `𝓑` |
  | `γ` | Euler's constant; weights `γ_u` | `γ`; `β_u` |
  | `a(n)`, `L(n)` | `φ(n)/n`, prime sum (vs. length `L`, residue `a`) | `ϑ(n)`, `𝓛(n)` |
  | `D(y)` | divisor summatory function (vs. dyadic scale `D`) | `𝒟(y)` |
  | `H(M,N)` | main term (vs. frequency `H`) | `𝓜(M,N)` |
  | `G_η(X)` | good set (vs. `G_q(v,w)`) | `𝒢_η(X)` |
  | `W` | smooth weight; scale `D/(a w₀)` | `W`; `U'` |
  | `a` | residue; `φ(n)/n`; `r₀s₀` | `a`; `ϑ(n)`; `q₀` |
  | `S` | polynomial sum; sum in Lemma 8 | `S(M,N)`; `Σ` |
  | `C_i`, `ω_i`, `y_i` in Lemma 5 | | `Θ_i`, `ρ_i`, `z_i = ȳ_i` |
  | `θ`, `δ_θ` in Cor 15 | (vs. `δ` in proof of Thm 1) | `λ`, `σ_λ` |
  | `a₀, b₀, c₀, d₀` | exponents | written directly as `η³, η², η, 1/100` |

- **Numbering.**
  - Sections now run: polynomial sum (§2), Kloosterman (§3), gcd average (§4), bilinear (§5), Voronoi (§6), factorable (§7), good moduli (§8), proofs (§9).
  - The draft's Lemma 5 / Cor 6 / Lemma 7 / Lemma 8 / Prop 9 / Cor 10 / Prop 12 / Lemma 13 / Prop 14 / Cor 15 are now Lemma 3.2 / Cor 3.3 / Lemma 4.1 / Lemma 5.1 / Prop 5.2 / Cor 5.3 / Prop 7.1 / Lemma 8.1 / Prop 8.2 / Cor A.1.
  - The draft's unnumbered two-factor bound (5.1) is now Lemma 3.4.
- **New Appendix B** summarizes the numerical checks.
- **Declarations:** author contribution, competing interests and funding were added, and the data-availability statement now points to this repository.
