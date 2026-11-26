"""Checks for the Kloosterman-sum inputs (Sections 3, 5 and 7 of the rewrite).

  * Kl_2 is real, satisfies the twisted multiplicativity rule, the
    Estermann-Weil bound |Kl_2(A;q)| <= tau(q) (A,q)^{1/2}, and the uniform bound
    |Kl_2(A;Q)| <= 2^{omega(Q)} for odd cube-free Q, including nonunit A.
  * The exact prime-square formula (Lemma 3.1 of the rewrite), and the fact
    that the draft's printed version (condition y^{-2} = A) is wrong for p >= 7.
  * Lemma 3.2 (four-factor prime-square correlation) and Lemma 3.4 (the
    two-factor bound), exhaustively for p = 3, 5, 7, 11, via FFT in the frequency H.
  * The prime-modulus correlation bounds quoted from Fouvry-Kowalski-Michel,
    exhaustively for several primes p <= 61.
  * Corollary 3.3 (the slope difference modulo p).
  * The average of Kl_2(a l; t) over units a equals mu(t) c_t(l) / (sqrt t phi(t)).
"""
import math
import itertools
import numpy as np
from dslib import (check, finish, kl2_table, factor, ndiv, omega, phi, mobius,
                   is_cubefree)

# --------------------------------------------------------------- basic facts
mx_im = 0.0
tm_bad = 0
weil_ratio = 0.0
unif_bad = 0
for q in range(1, 200):
    K = kl2_table(q)
    mx_im = max(mx_im, float(np.max(np.abs(K.imag))))
    for A in range(q):
        g = math.gcd(A, q)
        weil_ratio = max(weil_ratio, abs(K[A]) / (ndiv(q) * math.sqrt(g)))
    if q % 2 == 1 and is_cubefree(q):
        if np.max(np.abs(K)) > 2 ** omega(q) + 1e-9:
            unif_bad += 1
check("Kl_2(A;q) is real (q < 200, all A)", mx_im < 1e-9, f"max |Im| = {mx_im:.1e}")
check("Estermann-Weil bound |Kl_2(A;q)| <= tau(q)(A,q)^{1/2} (q < 200, all A)",
      weil_ratio <= 1 + 1e-9, f"max ratio {weil_ratio:.4f}")
check("uniform bound |Kl_2(A;Q)| <= 2^omega(Q), odd cube-free Q < 200, all A",
      unif_bad == 0)

for a, b in [(3, 4), (5, 7), (9, 8), (4, 25), (7, 11), (12, 25), (9, 49), (8, 15)]:
    Kab, Ka, Kb = kl2_table(a * b), kl2_table(a), kl2_table(b)
    ib, ia = pow(b, -1, a), pow(a, -1, b)
    for A in range(a * b):
        lhs = Kab[A]
        rhs = Ka[(ib * ib * A) % a] * Kb[(ia * ia * A) % b]
        if abs(lhs - rhs) > 1e-8:
            tm_bad += 1
check("twisted multiplicativity Kl(A;ab) = Kl(bbar^2 A;a) Kl(abar^2 A;b)", tm_bad == 0)

# ------------------------------------------------- exact prime-square formula
bad_correct, bad_draft = 0, 0
vanish_bad = 0
for p in [3, 5, 7, 11, 13, 17]:
    q = p * p
    K = kl2_table(q)
    for A in range(q):
        if A % p == 0:
            vanish_bad += abs(K[A]) > 1e-9
            continue
        f1 = sum(np.exp(2j * np.pi * ((A * pow(y, -1, q) + y) % q) / q)
                 for y in range(1, p) if (y * y - A) % p == 0)
        f2 = sum(np.exp(2j * np.pi * ((A * pow(y, -1, q) + y) % q) / q)
                 for y in range(1, p) if (pow(y, -2, p) - A) % p == 0)
        bad_correct += abs(K[A] - f1) > 1e-9
        bad_draft += abs(K[A] - f2) > 1e-9
check("Kl_2(A;p^2) = sum_{y mod p, y^2 = A (mod p)} e_{p^2}(A ybar + y), p <= 17",
      bad_correct == 0)
check("the draft's printed condition y^{-2} = A fails (as it should) for some p",
      bad_draft > 0, f"{bad_draft} mismatches; correct only for p = 3, 5 where y^4 = 1")
check("Kl_2(A;p^2) = 0 when p | A", vanish_bad == 0)


# ------------------------------------------- four-factor prime-square bound
# Shifting x by b1 multiplies the sum by a unimodular factor, so b1 = 0 is no loss.
for p in [3, 5, 7, 11]:
    q = p * p
    K = kl2_table(q)
    units = [A for A in range(1, q) if A % p]
    units_A1 = units[::7] if p == 11 else units   # subsample A1 at p = 11 for speed
    worst = 0.0
    x = np.arange(q)
    H = np.arange(q)
    for A1 in units_A1:
        for A2 in units:
            F = np.empty((q, q), dtype=complex)
            KA1, KA2 = K[(A1 * x) % q], K[(A2 * x) % q]
            for b2 in range(q):
                F[b2] = KA1 * KA2 * K[(A1 * (x + b2)) % q] * K[(A2 * (x + b2)) % q]
            S = np.abs(np.fft.ifft(F, axis=1) * q)
            gA = np.where((H % p == 0) & ((A1 - A2) % p == 0), p, 1)
            for b2 in range(q):
                gb = np.where((H % p == 0) & (b2 % p == 0), p, 1)
                worst = max(worst, float((S[b2] / (p * (gA + gb))).max()))
    check(f"Lemma 3.2 (four Kl_2 mod p^2) for p = {p}"
          + (" (A1 subsampled)" if p == 11 else " (exhaustive)"),
          worst <= 16 + 1e-9, f"max |sum| / (p{{...}}) = {worst:.3f} (proof gives <= 16)")

for p in [3, 5, 7, 11, 13]:
    q = p * p
    K = kl2_table(q)
    x = np.arange(q)
    H = np.arange(q)
    worst = 0.0
    for A in [a for a in range(1, q) if a % p]:
        F = np.array([K[(A * x) % q] * K[(A * (x + b2)) % q] for b2 in range(q)])
        S = np.abs(np.fft.ifft(F, axis=1) * q)
        for b2 in range(q):
            gb = np.where((H % p == 0) & (b2 % p == 0), p, 1)
            worst = max(worst, float((S[b2] / (p * gb)).max()))
    check(f"Lemma 3.4 (two Kl_2 mod p^2) for p = {p} (exhaustive)",
          worst <= 4 + 1e-9, f"max ratio {worst:.3f} (proof gives <= 4)")

# ------------------------------------------------ prime-modulus FKM bounds
for p in [3, 5, 7, 11, 13, 17, 29, 41, 61]:
    K = kl2_table(p)
    x = np.arange(p)
    H = np.arange(p)
    w2 = w4 = 0.0
    for A1 in range(1, p):
        KA1 = K[(A1 * x) % p]
        F2 = np.array([KA1 * K[(A1 * (x + b)) % p] for b in range(p)])
        S2 = np.abs(np.fft.ifft(F2, axis=1) * p)
        for b in range(p):
            gb = np.where((H == 0) & (b == 0), p, 1)
            w2 = max(w2, float((S2[b] / np.sqrt(p * gb)).max()))
        for A2 in range(1, p):
            KA2 = K[(A2 * x) % p]
            F4 = np.array([KA1 * KA2 * K[(A1 * (x + b)) % p] * K[(A2 * (x + b)) % p]
                           for b in range(p)])
            S4 = np.abs(np.fft.ifft(F4, axis=1) * p)
            gA = np.where((H == 0) & (A1 == A2), p, 1)
            for b in range(p):
                gb = np.where((H == 0) & (b == 0), p, 1)
                w4 = max(w4, float((S4[b] / (math.sqrt(p) * (np.sqrt(gA) + np.sqrt(gb)))).max()))
    check(f"prime-modulus correlation bounds (Fact F2) for p = {p}",
          w2 < 8 and w4 < 16, f"max ratios: two-factor {w2:.3f}, four-factor {w4:.3f}")

# ---------------------------------------------------------- Corollary 3.3
bad = 0
for p in [3, 5, 7, 11, 13]:
    q = p * p
    for g, u1, u2 in itertools.product(range(1, q, 3), range(1, p * 3), range(1, p * 3)):
        if (g * u1 * u2) % p == 0:
            continue
        for al1, al2 in [(1, 1), (1 + p, 1 + 2 * p), (1 + 3 * p, 1)]:
            A1 = g * al1 * pow(u1 * u1, -1, q) % q
            A2 = g * al2 * pow(u2 * u2, -1, q) % q
            lhs = (A1 - A2) % p
            rhs = g * (u2 * u2 - u1 * u1) * pow(u1 * u1 * u2 * u2, -1, p) % p
            bad += lhs != rhs
            bad += ((A1 - A2) % p == 0) != ((u1 * u1 - u2 * u2) % p == 0)
check("Corollary 3.3: A1 - A2 = g(u2^2 - u1^2)/(u1 u2)^2 mod p, same zero set", bad == 0)

# ------------------------------------------- average over units (Voronoi)
bad = 0
for t in range(1, 80):
    K = kl2_table(t)
    U = [a for a in range(t) if math.gcd(a, t) == 1] if t > 1 else [0]
    for l in range(0, 3 * t + 1):
        avg = sum(K[(a * l) % t] for a in U) / len(U)
        neg = sum(K[(-a * l) % t] for a in U) / len(U)
        c = sum(np.exp(2j * np.pi * h * l / t) for h in range(t) if math.gcd(h, t) == 1) if t > 1 else 1
        pred = mobius(t) * c / (math.sqrt(t) * phi(t))
        bad += abs(avg - pred) > 1e-9 or abs(neg - pred) > 1e-9
check("average of Kl_2(+-a l; t) over units a is mu(t)c_t(l)/(sqrt(t)phi(t)), t < 80", bad == 0)

finish()
