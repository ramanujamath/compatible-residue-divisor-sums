"""Numerical check of the Voronoi identity ((7.2) in the draft, Lemma 6.1 / (6.2) in the rewrite).

For a smooth weight psi supported in (0, infinity),

  Delta_psi(T; q, a) = (T/q) sum_{t | q} t^{-1/2} sum_{l >= 1} tau(l) *
        [ {Kl_2(a l; t) - Kl^av_t(l)} Psi_+(l T / t^2)
        + {Kl_2(-a l; t) - Kl^av_t(l)} Psi_-(l T / t^2) ],

with Psi_+(z) = -2 pi int psi(x) Y_0(4 pi sqrt(xz)) dx,
     Psi_-(z) =  4    int psi(x) K_0(4 pi sqrt(xz)) dx,
     Kl^av_t(l) = mu(t) c_t(l) / (sqrt(t) phi(t)).

We take psi(x) = exp(-40 (x - 3/2)^2) cut off outside [0.4, 2.6]; on the cut
region psi < 1e-20, so to working precision it is a smooth compactly supported
weight.  Both sides are computed independently; this tests the signs of the
two Bessel branches and the coprime-average correction.  The check also
confirms that the opposite assignment of the two Kloosterman signs fails.
"""
import math
import numpy as np
from scipy.special import y0, k0
from dslib import check, finish, tau_fast, kl2_table, divisors, phi, mobius

LO, HI = 0.4, 2.6
xg, wg = np.polynomial.legendre.leggauss(4000)
xg = (HI - LO) / 2 * xg + (HI + LO) / 2
wg = wg * (HI - LO) / 2


def psi(x):
    return np.exp(-40.0 * (x - 1.5) ** 2) * ((x > LO) & (x < HI))


PSI = psi(xg) * wg


def Psi_pm(z):
    z = np.atleast_1d(z)[:, None]
    arg = 4 * np.pi * np.sqrt(xg[None, :] * z)
    return (-2 * np.pi * (y0(arg) * PSI).sum(axis=1), 4 * (k0(arg) * PSI).sum(axis=1))


T = 3000.0
tau = tau_fast(int(HI * T) + 10)


def lhs(q, a):
    k = np.arange(1, int(HI * T) + 5)
    w = tau[k] * psi(k / T)
    prog = w[(k - a) % q == 0].sum()
    cop = w[np.gcd(k, q) == 1].sum() / phi(q)
    return prog - cop


def rhs(q, a, swap=False):
    tot = 0.0
    for t in divisors(q):
        if t == 1:
            continue
        K = kl2_table(t).real
        lmax = int(800 * t * t / T) + 50
        l = np.arange(1, lmax + 1)
        Pp, Pm = Psi_pm(l * T / t ** 2)
        ram = np.array([sum(math.cos(2 * math.pi * h * li / t)
                            for h in range(t) if math.gcd(h, t) == 1) for li in l])
        av = mobius(t) * ram / (math.sqrt(t) * phi(t))
        sp, sm = (1, -1) if not swap else (-1, 1)
        Kp = K[(sp * a * l) % t]
        Km = K[(sm * a * l) % t]
        tot += t ** -0.5 * np.sum(tau[l] * ((Kp - av) * Pp + (Km - av) * Pm))
    return T / q * tot


worst = 0.0
worst_swap = 0.0
lines = []
for q, a in [(4, 1), (4, 3), (9, 4), (9, 7), (12, 7), (25, 6), (25, 11), (18, 7), (49, 8), (36, 7)]:
    L = lhs(q, a)
    R = rhs(q, a)
    Rs = rhs(q, a, swap=True)
    worst = max(worst, abs(L - R) / max(1.0, abs(L)))
    worst_swap = max(worst_swap, abs(L - Rs) / max(1.0, abs(L)))
    lines.append(f"      q={q:3d} a={a:3d}  Delta_psi = {L:+.8f}   Voronoi side = {R:+.8f}")
print("\n".join(lines))
check("Voronoi identity for Delta_psi(T; q, a), T = 3000, ten (q, a)", worst < 1e-6,
      f"max relative difference {worst:.2e}")
check("swapping the signs of the two Kloosterman arguments breaks the identity",
      worst_swap > 1e-3, f"max relative difference {worst_swap:.2e}")

finish()
