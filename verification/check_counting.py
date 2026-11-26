"""Checks for the counting inputs (Lemma 4.1 and Lemma 8.1 of the rewrite).

  * Lemma 4.1: sum_{V < v,w <= 2V, v != w} G_q(v,w) << tau(q)^2 V^2 log(2V),
    for many cube-free q and V, with and without (v,w) = 1; and the two
    pointwise steps G_q(v,w) <= (F,q)^{1/2} <= ((v^2+w^2,q) + (v^2-w^2,q))/2.
  * r_2(t) <= 4 tau(t) and sum_{a <= Y} (a,q) <= Y tau(q).
  * Section 8: h(n) is the 2-part times the odd powerful part; n/h(n) is odd,
    squarefree and coprime to h(n); the number of possible values h <= Y is
    O(Y^{1/2}); and sum_{h > H} 1/h << H^{-1/2}.
  * The sieve input of Lemma 8.1 at moderate exponents: the proportion of
    n <= X with no prime factor in (X^a, X^b] is comparable with a/b.
"""
import math
import numpy as np
from dslib import (check, finish, factor, ndiv, is_cubefree, primes_upto, tau_fast,
                   is_squarefree)


def G(q, v, w):
    F = v ** 4 - w ** 4
    out = 1.0
    for p, k in factor(q).items():
        if F % p == 0:
            out *= p ** (k / 4)
    return out


ok_pt = True
worst = worst_cop = 0.0
qs = [q for q in range(1, 3000) if is_cubefree(q)][::37] + [3 * 3 * 5 * 5 * 13, 5 * 5 * 13 * 13, 3 * 5 * 7 * 11 * 13,
                                                           17 * 17 * 29, 5 * 5 * 17 * 17 * 29]
for q in qs:
    for V in [1, 3, 10, 40, 120]:
        s = sc = 0.0
        for v in range(V + 1, 2 * V + 1):
            for w in range(V + 1, 2 * V + 1):
                if v == w:
                    continue
                g = G(q, v, w)
                F = v ** 4 - w ** 4
                b1 = math.gcd(F, q) ** 0.5
                b2 = (math.gcd(v * v + w * w, q) + math.gcd(abs(v * v - w * w), q)) / 2
                ok_pt &= g <= b1 + 1e-9 and b1 <= b2 + 1e-9
                s += g
                if math.gcd(v, w) == 1:
                    sc += g
        bound = ndiv(q) ** 2 * V * V * math.log(2 * V)
        worst = max(worst, s / bound)
        worst_cop = max(worst_cop, sc / bound)
check("Lemma 4.1 pointwise: G_q <= (F,q)^{1/2} <= ((v^2+w^2,q)+(v^2-w^2,q))/2", ok_pt)
check("Lemma 4.1: sum G_q(v,w) <= c tau(q)^2 V^2 log 2V", worst < 8,
      f"max ratio {worst:.3f} (with (v,w)=1: {worst_cop:.3f})")

# r_2 and gcd sums
N = 20000
r2 = np.zeros(N + 1, dtype=np.int64)
m = int(math.isqrt(N))
for a in range(-m, m + 1):
    for b in range(-m, m + 1):
        t = a * a + b * b
        if t <= N:
            r2[t] += 1
tau = tau_fast(N)
check("r_2(t) <= 4 tau(t) for 1 <= t <= 20000", bool(np.all(r2[1:] <= 4 * tau[1:])))
ok = all(sum(math.gcd(a, q) for a in range(1, Y + 1)) <= Y * ndiv(q)
         for q in range(1, 300) for Y in [1, 5, 17, 100, 333])
check("sum_{a <= Y} (a,q) <= Y tau(q)", ok)


# ------------------------------------------------------------ h(n), Section 8
def h_of(n):
    out = 1
    for p, e in factor(n).items():
        if p == 2 or e >= 2:
            out *= p ** e
    return out


ok = True
for n in range(1, 50000):
    h = h_of(n)
    k = n // h
    ok &= n % h == 0 and k % 2 == 1 and is_squarefree(k) and math.gcd(k, h) == 1
check("n/h(n) is odd, squarefree and coprime to h(n) (n < 50000)", ok)

Y = 10 ** 6
hv = sorted({h_of(n) for n in range(1, Y + 1)})
cnt = [sum(1 for h in hv if h <= y) / math.sqrt(y) for y in [10 ** 2, 10 ** 3, 10 ** 4, 10 ** 5, 10 ** 6]]
check("number of values h(n) <= Y is O(Y^{1/2})", max(cnt) < 6,
      f"count/sqrt(Y) = {', '.join(f'{c:.2f}' for c in cnt)}")
hv = np.array(hv, dtype=np.float64)
tails = [float(np.sum(1 / hv[hv > H])) * math.sqrt(H) for H in [10, 100, 1000, 10 ** 4]]
check("sum_{h > H} 1/h << H^{-1/2} over the possible values", max(tails) < 10,
      f"tail*sqrt(H) = {', '.join(f'{t:.2f}' for t in tails)}")

# ----------------------------------------------------------- sieve sanity
X = 10 ** 6
pr = primes_upto(X)
rows = []
ok = True
for a, b in [(0.1, 0.3), (0.15, 0.45), (0.2, 0.6), (0.1, 0.5)]:
    P = pr[(pr > X ** a) & (pr <= X ** b)]
    alive = np.ones(X + 1, dtype=bool)
    alive[0] = False
    for p in P:
        alive[p::p] = False
    prop = alive.sum() / X
    rows.append(f"      a={a}, b={b}: proportion {prop:.4f},  a/b = {a / b:.4f}")
    ok &= prop < 3 * a / b
print("\n".join(rows))
check("sieve input: proportion with no prime factor in (X^a, X^b] is << a/b (X = 10^6)", ok)

finish()
