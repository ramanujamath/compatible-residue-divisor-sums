"""Shared helpers for the verification scripts.

Only the Python standard library and numpy are used here; check_voronoi.py
additionally uses scipy for Bessel functions and quadrature.
"""
import math
import sys
import numpy as np

# ---------------------------------------------------------------- reporting
_results = []


def check(name, ok, detail=""):
    """Record and print one PASS/FAIL line."""
    ok = bool(ok)
    _results.append((name, ok))
    tag = "PASS" if ok else "FAIL"
    print(f"[{tag}] {name}" + (f"  -- {detail}" if detail else ""), flush=True)
    return ok


def finish():
    n = len(_results)
    k = sum(ok for _, ok in _results)
    print(f"\n{k}/{n} checks passed", flush=True)
    sys.exit(0 if k == n else 1)


# ---------------------------------------------------------- arithmetic basics
def tau_sieve(n):
    """tau[k] = number of divisors of k, for 0 <= k <= n (tau[0] = 0)."""
    t = np.zeros(n + 1, dtype=np.int32)
    for d in range(1, n + 1):
        t[d::d] += 1
    return t


def tau_fast(n):
    """tau[k] for k <= n, by counting divisor pairs d <= sqrt(k)."""
    t = np.zeros(n + 1, dtype=np.int32)
    r = int(math.isqrt(n))
    for d in range(1, r + 1):
        t[d * d::d] += 2
    sq = np.arange(1, r + 1) ** 2
    t[sq] -= 1
    return t


def factor(n):
    f = {}
    p = 2
    while p * p <= n:
        while n % p == 0:
            f[p] = f.get(p, 0) + 1
            n //= p
        p += 1 if p == 2 else 2
    if n > 1:
        f[n] = f.get(n, 0) + 1
    return f


def rad(n):
    r = 1
    for p in factor(n):
        r *= p
    return r


def phi(n):
    r = n
    for p in factor(n):
        r = r // p * (p - 1)
    return r


def mobius(n):
    f = factor(n)
    if any(e > 1 for e in f.values()):
        return 0
    return -1 if len(f) % 2 else 1


def ndiv(n):
    r = 1
    for e in factor(n).values():
        r *= e + 1
    return r


def omega(n):
    return len(factor(n))


def divisors(n):
    ds = [1]
    for p, e in factor(n).items():
        ds = [d * p**k for d in ds for k in range(e + 1)]
    return sorted(ds)


def primes_upto(n):
    s = np.ones(n + 1, dtype=bool)
    s[:2] = False
    for p in range(2, int(n**0.5) + 1):
        if s[p]:
            s[p * p::p] = False
    return np.nonzero(s)[0]


def is_squarefree(n):
    return all(e == 1 for e in factor(n).values())


def is_cubefree(n):
    return all(e <= 2 for e in factor(n).values())


# ----------------------------------------------------------- Kloosterman sums
def kl2_table(q):
    """Array K with K[A] = Kl_2(A; q) = q^{-1/2} sum_{z mod q, (z,q)=1} e_q(A zbar + z),
    for all residues A mod q.  Real by the symmetry z -> -z."""
    if q == 1:
        return np.ones(1)
    z = np.array([x for x in range(1, q) if math.gcd(x, q) == 1], dtype=np.int64)
    zb = np.array([pow(int(x), -1, q) for x in z], dtype=np.int64)
    A = np.arange(q, dtype=np.int64)
    ph = (np.outer(A, zb) + z[None, :]) % q
    return np.exp(2j * np.pi * ph / q).sum(axis=1) / math.sqrt(q)


def kl2(A, q):
    if q == 1:
        return 1.0 + 0j
    s = 0j
    for z in range(1, q):
        if math.gcd(z, q) == 1:
            s += np.exp(2j * np.pi * ((A * pow(z, -1, q) + z) % q) / q)
    return s / math.sqrt(q)
