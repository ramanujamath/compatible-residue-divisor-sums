"""Numerical look at Theorem 1.1 and Corollary 1.2.

For each n <= X we compute exactly

    D_n = max_{a in A_n} sup_{0 <= t <= 2 X n^2} |Delta(t; n^2, a)|,

where A_n is the set of classes a mod n^2 with a = 1 mod rad(n).  Between two
consecutive members k_j < k_{j+1} of the progression the progression sum is
constant and the coprime average is nondecreasing, so the supremum on that
stretch is attained at t = k_j or t = k_{j+1} - 1; we evaluate at all these
points, at t = 0 and at the right endpoint.

Theorem 1.1 says sum_{n<=X} D_n = o(X^2 log X).  The trivial bound is
O(X^2 log X), since each D_n is O(X log X) by Shiu's bound.  A numerical
computation cannot prove an o(.) statement; it only shows the size of the
normalized sum, which should be small and decreasing.  We also record the
normalized sum for the worst primitive class (not restricted to A_n), for
comparison, and the ratio in Corollary 1.2.
"""
import math
import numpy as np
from dslib import check, finish, rad, phi, tau_fast

EULER = 0.57721566490153286061
ZETA2 = math.pi ** 2 / 6
C = 1 / ZETA2
B = 2 * EULER - 3 - 2 * (-0.93754825431584375370) / ZETA2

Xs = [10, 20, 40, 60, 80, 100, 120]
Xmax = max(Xs)
tau = tau_fast(2 * Xmax ** 3 + 2).astype(np.float64)


def D_n(n, X, restrict=True):
    q = n * n
    T = 2 * X * q
    k = np.arange(T + 1)
    cop = np.gcd(k, n) == 1
    cop[0] = False
    avg = np.cumsum(np.where(cop, tau[:T + 1], 0.0)) / phi(q)      # avg[t]
    blocks = T // q                                                # T is a multiple of q
    tv = tau[1:T + 1].reshape(blocks, q)                           # k = 1 .. T
    # column c holds k = c+1, c+1+q, ...; residue a = (c+1) mod q
    P = np.cumsum(tv, axis=0)                                      # progression sum at k
    kk = np.arange(1, T + 1).reshape(blocks, q)
    at_k = np.abs(P - avg[kk])                                     # t = k_j
    Pprev = np.vstack([np.zeros((1, q)), P[:-1]])
    before = np.abs(Pprev - avg[kk - 1])                           # t = k_j - 1 (and t = 0)
    end = np.abs(P[-1] - avg[T])                                   # t = T
    col = np.maximum(np.maximum(at_k.max(axis=0), before.max(axis=0)), end)
    res = (np.arange(1, q + 1)) % q
    if restrict:
        mask = (res % rad(n)) == (1 % rad(n))
    else:
        mask = np.gcd(res, n) == 1
    return float(col[mask].max())


rows = []
ratios = []
for X in Xs:
    tot = sum(D_n(n, X, True) for n in range(2, X + 1))   # n = 1 gives 0
    tot_all = sum(D_n(n, X, False) for n in range(2, X + 1))
    S = sum(int(tau[m * n * n + n + 1]) for m in range(1, X + 1) for n in range(1, X + 1))
    r = tot / (X * X * math.log(X))
    ratios.append(r)
    rows.append(f"      X={X:4d}  sum D_n/(X^2 log X) = {r:.4f}   "
                f"(all primitive classes: {tot_all / (X * X * math.log(X)):.4f})   "
                f"S/(3CX^2 log X) = {S / (3 * C * X * X * math.log(X)):.4f}   "
                f"S/(CX^2(3log X + B)) = {S / (C * X * X * (3 * math.log(X) + B)):.4f}")
print("\n".join(rows))
check("Theorem 1.1 (numerical): normalized sum is small and decreasing for X >= 20",
      all(ratios[i + 1] < ratios[i] for i in range(1, len(ratios) - 1)) and ratios[-1] < 0.2,
      f"ratios {', '.join(f'{x:.3f}' for x in ratios)}")
# A rough power fit; for Delta of square-root size one expects about X^{-1/2}.
sl = np.polyfit(np.log(Xs[2:]), np.log(ratios[2:]), 1)[0]
check("decay rate of the normalized sum is roughly a negative power of X",
      sl < -0.2, f"fitted exponent {sl:.3f}")

finish()
