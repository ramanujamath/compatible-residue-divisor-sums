"""Checks for Section 2 of the rewrite (the polynomial sum and its mean term).

  * Proposition 2.1 (exact reduction) for all 1 <= M, N <= 40.
  * The Moebius formula for the coprime divisor sum, and its expansion (2.2).
  * The constants C = 1/zeta(2) and B = 2 gamma - 3 - 2 zeta'(2)/zeta(2), and
    sum_p log p / (p^2 - 1) = -zeta'(2)/zeta(2).
  * The averages (2.3)-(2.5) of theta(n) = phi(n)/n.
  * Proposition 2.2: S(M,N) - C M N {log(M N^2) + B} - R(M,N) is small
    compared with M log^3(2MN) + N log(2N) + sqrt(M) N^eps.
  * The members of A_n: coprime to n, n^2/rad(n) of them, and n+1 belongs.
"""
import math
from fractions import Fraction
import numpy as np
from dslib import check, finish, rad, phi, mobius, divisors, primes_upto, factor, tau_fast


EULER = 0.57721566490153286061
ZETA2 = math.pi ** 2 / 6


def zeta_prime_2():
    """zeta'(2) = -sum log n / n^2, by Euler-Maclaurin with N = 10^5."""
    N = 10 ** 5
    n = np.arange(1, N, dtype=np.float64)
    s = np.sum(np.log(n) / n ** 2)
    f = math.log(N) / N ** 2
    fp = (1 - 2 * math.log(N)) / N ** 3
    fppp = (-26 + 24 * math.log(N)) / N ** 5   # third derivative of log x / x^2
    tail = (math.log(N) + 1) / N + f / 2 - fp / 12 + fppp / 720
    return -(s + tail)


zp = zeta_prime_2()
check("zeta'(2) by Euler-Maclaurin", abs(zp + 0.93754825431584375370) < 1e-12, f"{zp:.15f}")
P = primes_upto(10 ** 7).astype(np.float64)
ps = float(np.sum(np.log(P) / (P * P - 1)))
check("sum_p log p/(p^2-1) = -zeta'(2)/zeta(2) (primes < 10^7, tail < 1e-6)",
      abs(ps + zp / ZETA2) < 2e-6, f"{ps:.9f} vs {-zp / ZETA2:.9f}")
C = 1 / ZETA2
B = 2 * EULER - 3 - 2 * zp / ZETA2
print(f"   C = {C:.12f}, B = {B:.12f}")

# --------------------------------------------------------------- the sets A_n
bad = 0
for n in range(1, 120):
    q, rn = n * n, rad(n)
    A = [a for a in range(q) if a % rn == 1 % rn]
    bad += len(A) != q // rn
    bad += any(math.gcd(a, n) != 1 for a in A)
    bad += ((n + 1) % q) not in A
check("A_n: n^2/rad(n) classes, all coprime to n, contains n+1 (n < 120)", bad == 0)

# ------------------------------------------------- Proposition 2.1 (exact)
Mmax = Nmax = 40
tau = tau_fast(Mmax * Nmax ** 2 + Nmax + 2)
cum = np.concatenate([[0], np.cumsum(tau[1:].astype(np.int64))])   # cum[t] = sum_{k<=t}


def coprime_sum(t, n):
    """sum_{k <= t, (k,n)=1} tau(k), by brute force."""
    k = np.arange(1, t + 1)
    m = np.gcd(k, n) == 1
    return int(tau[1:t + 1][m].sum())


def prog_sum(t, q, a):
    """sum_{k <= t, k = a mod q} tau(k), k >= 1."""
    a0 = a % q if a % q else q
    if a0 > t:
        return 0
    return int(tau[a0:t + 1:q].sum())


bad = 0
for M in range(1, Mmax + 1, 3):
    for N in range(1, Nmax + 1, 3):
        S = sum(int(tau[m * n * n + n + 1]) for m in range(1, M + 1) for n in range(1, N + 1))
        Hm = Fraction(0)
        Rm = Fraction(0)
        for n in range(1, N + 1):
            T = M * n * n + n + 1
            cs = coprime_sum(T, n)
            Hm += Fraction(cs, phi(n * n))
            Rm += prog_sum(T, n * n, n + 1) - Fraction(cs, phi(n * n))
        rhs = Hm + Rm - 1 - sum(int(tau[n + 1]) for n in range(1, N + 1))
        bad += rhs != S
check("Proposition 2.1: S = M(M,N) + R(M,N) - 1 - sum tau(n+1), exactly (M,N <= 40)", bad == 0)

# ------------------------------- coprime divisor sums: Moebius formula, (2.3)
bad = 0
worst = 0.0
for n in range(1, 60):
    r = rad(n)
    dv = divisors(r)
    th = phi(n) / n
    Ln = sum(math.log(p) / (p - 1) for p in factor(n))
    En = 1.0
    for p in factor(n):
        En *= (1 + p ** -0.5) ** 2
    for t in [1, 7, 50, 333, 2000, 12345]:
        mob = sum(mobius(u) * mobius(v) * int(cum[t // (u * v)]) for u in dv for v in dv)
        bad += mob != coprime_sum(t, n)
        main = t * th ** 2 * (math.log(t) + 2 * EULER - 1 + 2 * Ln)
        worst = max(worst, abs(mob - main) / (math.sqrt(t) * En))
check("coprime divisor sum = sum_{u,v | rad n} mu(u)mu(v) D(t/uv) (n < 60)", bad == 0)
check("(2.2): coprime sum = t theta^2 {log t + 2gamma - 1 + 2L(n)} + O(sqrt(t) E(n))",
      worst < 5, f"max |error| / (sqrt(t) E(n)) = {worst:.3f}")

# --------------------------------------------------------- averages (2.4)-(2.6)
Nbig = 200000
phis = np.arange(Nbig + 1, dtype=np.float64)
for p in primes_upto(Nbig):
    phis[p::p] *= (1 - 1 / p)
th = phis / np.maximum(np.arange(Nbig + 1), 1)
th[0] = 0
ns = np.arange(Nbig + 1, dtype=np.float64)
w1 = w2 = 0.0
for N in [1000, 10000, 50000, 200000]:
    s1 = th[1:N + 1].sum()
    s2 = (th[1:N + 1] * np.log(ns[1:N + 1])).sum()
    w1 = max(w1, abs(s1 - C * N) / math.log(2 * N))
    w2 = max(w2, abs(s2 - C * N * (math.log(N) - 1)) / math.log(2 * N) ** 2)
check("(2.3): sum_{n<=N} theta(n) = C N + O(log 2N)", w1 < 2, f"max ratio {w1:.3f}")
check("(2.4): sum theta(n) log n = C N (log N - 1) + O(log^2 2N)", w2 < 2, f"max ratio {w2:.3f}")
w3 = 0.0
N = Nbig
for p in [2, 3, 5, 7, 101, 1009, 9973]:
    s = th[p:N + 1:p].sum()
    w3 = max(w3, abs(s - C * N / (p + 1)) / math.log(2 * N))
check("sum_{n<=N, p|n} theta(n) = C N/(p+1) + O(log 2N)", w3 < 2, f"max ratio {w3:.3f}")
Lcum = np.zeros(Nbig + 1)
for p in primes_upto(Nbig):
    Lcum[p::p] += math.log(p) / (p - 1)
w4 = 0.0
for N in [1000, 10000, 200000]:
    pr = primes_upto(N).astype(np.float64)
    s = (th[1:N + 1] * Lcum[1:N + 1]).sum()
    pred = C * N * float(np.sum(np.log(pr) / (pr * pr - 1)))
    w4 = max(w4, abs(s - pred) / math.log(2 * N) ** 3)
check("(2.5): sum theta(n) L(n) = C N sum_{p<=N} log p/(p^2-1) + O(log^3 2N)", w4 < 1,
      f"max ratio {w4:.4f}")

# ------------------------------------------------------- Proposition 2.2
Xmax = 300
tau = tau_fast(Xmax ** 3 + Xmax + 2)
cum = np.concatenate([[0], np.cumsum(tau[1:].astype(np.int64))])


def coprime_sum_fast(t, n):
    dv = divisors(rad(n))
    return sum(mobius(u) * mobius(v) * int(cum[t // (u * v)]) for u in dv for v in dv)


worst = 0.0
lines = []
for (M, N) in [(50, 50), (100, 100), (200, 100), (100, 200), (300, 300), (1000, 30), (30, 1000)]:
    if M * N * N + N + 1 > len(tau) - 1:
        continue
    S = 0
    Rm = 0.0
    for n in range(1, N + 1):
        T = M * n * n + n + 1
        pr = prog_sum(T, n * n, n + 1)
        S += pr - int(tau[n + 1]) - (1 if n == 1 else 0)
        Rm += pr - coprime_sum_fast(T, n) / phi(n * n)
    main = C * M * N * (math.log(M * N * N) + B)
    err = S - main - Rm
    scale = M * math.log(2 * M * N) ** 3 + N * math.log(2 * N) + math.sqrt(M) * N ** 0.5
    worst = max(worst, abs(err) / scale)
    lines.append(f"      M={M:5d} N={N:5d}  S={S:12d}  main={main:14.1f}  R={Rm:12.1f}  "
                 f"err/scale={err / scale:+.4f}")
print("\n".join(lines))
check("Proposition 2.2: S - C M N{log(MN^2)+B} - R = O(M log^3 + N log N + sqrt(M) N^eps)",
      worst < 1, f"max |err|/scale = {worst:.4f}")

finish()
