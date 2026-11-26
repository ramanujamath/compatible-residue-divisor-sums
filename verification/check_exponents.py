"""Exact checks of the exponent bookkeeping (rational arithmetic).

Every power-of-parameter computation in Lemma 5.1, Proposition 5.2,
Corollary 5.3, Proposition 7.1, Proposition 8.2 and Corollary A.1 of the
rewrite is redone here with monomials whose exponents are Fractions.  A
"monomial" is a dict {variable: exponent}.  Each derived expression is
compared with the expression printed in the paper, and each final
inequality is reduced to a product of factors that are <= 1 under the stated
constraints.  Also checked: the geometry of the smoothing in Section 9.
"""
from fractions import Fraction as Fr
import random
from dslib import check, finish


def mono(**kw):
    return {k: Fr(v) for k, v in kw.items() if Fr(v) != 0}


def mul(*ms):
    out = {}
    for m in ms:
        for k, v in m.items():
            out[k] = out.get(k, Fr(0)) + v
    return {k: v for k, v in out.items() if v != 0}


def pw(m, e):
    return {k: v * Fr(e) for k, v in m.items() if v * Fr(e) != 0}


def inv(m):
    return pw(m, -1)


def eq(a, b):
    return mul(a, inv(b)) == {}


# ----------------------------------------------------- Lemma 5.1 (pair bound)
# |Sigma|^2 << (cL/K^2) * (K^2 Q^{1/2} + K^2 L F Q^{-1/2} + K L),  and L/K << r.
pre = mono(c=1, L=1, K=-2)
t1 = mul(pre, mono(K=2, Q=Fr(1, 2)))
t2 = mul(pre, mono(K=2, L=1, F=1, Q=Fr(-1, 2)))
t3 = mul(pre, mono(K=1, L=1))
ok = (eq(t1, mono(c=1, L=1, Q=Fr(1, 2))) and
      eq(t2, mul(mono(c=1, L=1, Q=Fr(1, 2)), mono(L=1, F=1, Q=-1))) and
      eq(mul(t3, inv(mono(c=1, L=1)), mono(K=1, L=-1)), {}))   # t3 = cL * (L/K), L/K << r
check("Lemma 5.1: |Sigma|^2 << cL {Q^{1/2}(1 + LF/Q) + L/K}, then L/K << r", ok)

# ------------------------------------------------- Proposition 5.2 (bilinear)
# off-diagonal pair: (cL)^{1/2}{Q^{1/4} + L^{1/2} G Q^{-1/4} + r^{1/2}}, divided by sqrt c,
# with Q = s u0^2 v^2 w^2, v, w ~ U^{1/2}/u0, so Q ~ s U^2 / u0^2 ... check Q^{1/4} <= s^{1/4} U^{1/2}
Q = mono(s=1, u0=2, v=2, w=2)
vw = mono(U=Fr(1, 2), u0=-1)          # size of v and of w
Qsz = mul(mono(s=1, u0=2), pw(vw, 2), pw(vw, 2))
ok1 = eq(pw(Qsz, Fr(1, 4)), mono(s=Fr(1, 4), U=Fr(1, 2), u0=Fr(-1, 2)))  # <= s^{1/4}U^{1/2}
# sum over the O(U) pairs of L^{1/2}(Q^{1/4} + r^{1/2}):
ok2 = eq(mul(mono(U=1), mono(L=Fr(1, 2), s=Fr(1, 4), U=Fr(1, 2))), mono(L=Fr(1, 2), s=Fr(1, 4), U=Fr(3, 2)))
# exceptional part: L * sum_{v,w} G / Q^{1/4}; Lemma 4.1 gives sum G << (U/u0^2) (times logs);
exc = mul(mono(U=1, u0=-2), inv(pw(Qsz, Fr(1, 4))))
ok3 = eq(exc, mono(s=Fr(-1, 4), U=Fr(1, 2), u0=Fr(-3, 2)))
# square root of Q_c: L U^{1/2} + L^{1/2}(s^{1/4}U^{3/2} + r^{1/2}U) -> L^{1/2}U^{1/4} + L^{1/4}(...)
ok4 = (eq(pw(mono(L=1, U=Fr(1, 2)), Fr(1, 2)), mono(L=Fr(1, 2), U=Fr(1, 4))) and
       eq(pw(mono(L=Fr(1, 2), s=Fr(1, 4), U=Fr(3, 2)), Fr(1, 2)), mono(L=Fr(1, 4), s=Fr(1, 8), U=Fr(3, 4))) and
       eq(pw(mono(L=Fr(1, 2), r=Fr(1, 2), U=1), Fr(1, 2)), mono(L=Fr(1, 4), r=Fr(1, 4), U=Fr(1, 2))))
check("Proposition 5.2: Q^{1/4} << s^{1/4}U^{1/2}u0^{-1/2}; pair sums; u0-series exponent -3/2; square roots",
      ok1 and ok2 and ok3 and ok4)
# Corollary 5.3: Lambda_r << L^{1/2} times (6.1)
ok = (eq(mul(mono(L=Fr(1, 2)), mono(L=Fr(1, 4), s=Fr(1, 8), U=Fr(3, 4))), mono(L=Fr(3, 4), s=Fr(1, 8), U=Fr(3, 4)))
      and eq(mul(mono(L=Fr(1, 2)), mono(L=Fr(1, 2), U=Fr(1, 4))), mono(L=1, U=Fr(1, 4))))
check("Corollary 5.3: multiplying (5.2) by Lambda_r << L^{1/2}", ok)

# ----------------------------------------------- Proposition 7.1 (factorable)
# prefactor (1/sqrt U) (T/(rsU)) D^{-1/2} * #v,   #v ~ (U q0/(D w0))^{1/2}
pref = mul(mono(U=Fr(-1, 2)), mono(T=1, r=-1, s=-1, U=-1), mono(D=Fr(-1, 2)),
           pw(mono(U=1, q0=1, D=-1, w0=-1), Fr(1, 2)))
ok0 = eq(pref, mul(mono(T=1, r=-1, s=-1, U=-1, D=-1), pw(mono(q0=1, w0=-1), Fr(1, 2))))
Up = mono(D=1, q0=-1, w0=-1)                      # new scale U' = D/(q0 w0)
Lsub = lambda b: pw(mono(D=2, T=-1), b)           # L^beta summed -> (D^2/T)^beta
T1 = mul(pref, Lsub(Fr(3, 4)), mono(s0=Fr(1, 8), w0=Fr(1, 8)), pw(Up, Fr(3, 4)))
T2 = mul(pref, Lsub(Fr(3, 4)), mono(r0=Fr(1, 4)), pw(Up, Fr(1, 2)))
T3 = mul(pref, Lsub(1), pw(Up, Fr(1, 4)))
pT1 = mul(mono(T=Fr(1, 4), r=-1, s=-1, U=-1), mono(D=Fr(5, 4), q0=Fr(-1, 4), s0=Fr(1, 8), w0=Fr(-9, 8)))
pT2 = mul(mono(T=Fr(1, 4), r=-1, s=-1, U=-1), mono(D=1, r0=Fr(1, 4), w0=-1))
pT3 = mul(mono(r=-1, s=-1, U=-1), mono(D=Fr(5, 4), q0=Fr(1, 4), w0=Fr(-3, 4)))
check("Proposition 7.1: common prefactor (T/(rsUD))(q0/w0)^{1/2}", ok0)
check("Proposition 7.1: the three terms equal the printed monomials",
      eq(T1, pT1) and eq(T2, pT2) and eq(T3, pT3))
# final bounds, using q0 = r0 s0, D/q0 <= U, D <= rsU, s0 <= s, r0 <= r, w0 <= U q0 / D
# T1 / (T^{1/4} s^{1/8} U^{1/4}) = (D/(rsU)) (D/(q0 U))^{1/4} (s0/s)^{1/8} w0^{-9/8}
r1 = mul(T1, inv(mono(T=Fr(1, 4), s=Fr(1, 8), U=Fr(1, 4))))
f1 = mul(mono(D=1, r=-1, s=-1, U=-1), pw(mono(D=1, q0=-1, U=-1), Fr(1, 4)),
         pw(mono(s0=1, s=-1), Fr(1, 8)), mono(w0=Fr(-9, 8)))
# T2 / (T^{1/4} r^{1/4}) = (D/(rsU)) (r0/r)^{1/4} / w0
r2 = mul(T2, inv(mono(T=Fr(1, 4), r=Fr(1, 4))))
f2 = mul(mono(D=1, r=-1, s=-1, U=-1), pw(mono(r0=1, r=-1), Fr(1, 4)), mono(w0=-1))
# T3 summed over w0 <= U q0/D: sum w0^{-3/4} << (U q0/D)^{1/4}; result / ((rs)^{1/2} U^{1/4})
T3s = mul(mono(r=-1, s=-1, U=-1), mono(D=Fr(5, 4), q0=Fr(1, 4)), pw(mono(U=1, q0=1, D=-1), Fr(1, 4)))
r3 = mul(T3s, inv(mono(r=Fr(1, 2), s=Fr(1, 2), U=Fr(1, 4))))
f3 = mul(mono(D=1, r=-1, s=-1, U=-1), pw(mono(q0=1, r=-1, s=-1), Fr(1, 2)))
check("Proposition 7.1: each term / target is a product of factors <= 1",
      eq(r1, f1) and eq(r2, f2) and eq(r3, f3))

# ---------------------------------------------------- Proposition 8.2
# T = X^3, r = h^2 p2^2, s = k^2, U ~ p1^2, k <= X/(h p1 p2)
def at(mn, sub):
    out = {}
    for k, v in mn.items():
        for kk, vv in sub.get(k, {k: Fr(1)}).items():
            out[kk] = out.get(kk, Fr(0)) + v * vv
    return {k: v for k, v in out.items() if v != 0}


sub = {"T": mono(X=3), "r": mono(h=2, p2=2), "s": mono(k=2), "U": mono(p1=2)}
kmax = {"k": mono(X=1, h=-1, p1=-1, p2=-1)}
A1 = at(at(mono(T=Fr(1, 4), s=Fr(1, 8), U=Fr(1, 4)), sub), kmax)
A2 = at(mono(T=Fr(1, 4), r=Fr(1, 4)), sub)
A3 = at(at(mono(r=Fr(1, 2), s=Fr(1, 2), U=Fr(1, 4)), sub), kmax)
ok = (eq(A1, mono(X=1, h=Fr(-1, 4), p2=Fr(-1, 4), p1=Fr(1, 4))) and
      eq(A2, mono(X=Fr(3, 4), h=Fr(1, 2), p2=Fr(1, 2))) and
      eq(A3, mono(X=1, p1=Fr(-1, 2))))
check("Proposition 8.2: the three terms become X h^{-1/4}(p1/p2)^{1/4}, X^{3/4}(h p2)^{1/2}, X p1^{-1/2}", ok)


def gap(eta):
    a0, b0, c0, d0 = eta ** 3, eta ** 2, eta, Fr(1, 100)
    e1 = 1 - (c0 - b0) / 4             # p1 <= X^{b0}, p2 > X^{c0}, h >= 1
    e2 = Fr(3, 4) + (b0 + d0) / 2      # h <= X^{b0}, p2 <= X^{d0}
    e3 = 1 - a0 / 2                    # p1 > X^{a0}
    g = min((c0 - b0) / 4, Fr(1, 4) - (b0 + d0) / 2, a0 / 2)
    return g, max(e1, e2, e3)


ok = True
for eta in [Fr(1, 10 ** 6), Fr(1, 10 ** 4), Fr(1, 2000), Fr(999, 10 ** 6)]:
    g, e = gap(eta)
    ok &= g > 0 and e == 1 - g and eta ** 2 < eta   # intervals disjoint
check("Proposition 8.2: saving g_eta > 0 and max exponent = 1 - g_eta for 0 < eta < 1/1000", ok)

# -------------------------------------------------- Corollary A.1
ok = True
for th in [Fr(101, 100), Fr(3, 2), Fr(2), Fr(5), Fr(20)]:
    gaps = [th + 1 - 2, th + 1 - (th + 5) / 3,          # (A.2) terms
            th + 1 - th, th + 1 - 1, th + 1 - th / 2]   # M log^3, N log N, sqrt(M) N^eps
    sig = min(Fr(1, 2), (th - 1) / 3)
    ok &= all(g > sig for g in gaps)
check("Corollary A.1: sigma_lambda = min{1/2,(lambda-1)/3} is below every gap", ok)

# -------------------------------------------- Section 9: smoothing geometry
random.seed(1)
ok = True
for _ in range(20000):
    rho = random.uniform(1e-4, 0.01)
    lo = 4 * rho
    ncell = int((2 - lo) / rho) + 1
    j = random.randrange(ncell)
    zj = lo + j * rho
    z = random.uniform(zj, min(zj + rho, 2.0)) if zj < 2 else 2.0
    # psi_j = 0 below rho and above zj + rho, = 1 on [2 rho, zj - rho]
    ok &= zj - rho >= 2 * rho and zj + rho < 3
    for _ in range(5):
        x = random.uniform(0, 3)
        ind = 1.0 if x <= z else 0.0
        if 2 * rho <= x <= zj - rho:
            ps = 1.0
        elif x < rho or x > zj + rho:
            ps = 0.0
        else:
            continue  # transition region: value in [0,1], difference allowed
        if ind != ps:
            ok &= (0 < x <= 2 * rho) or (z - 2 * rho <= x <= z + 2 * rho)
    ok &= (zj - rho) >= z - 2 * rho and (zj + rho) <= z + 2 * rho
check("Section 9: 1_{k<=t} - psi_j(k/X^3) is supported in (0, 2rho X^3] u [t - 2rho X^3, t + 2rho X^3]", ok)

ok = all(n + 1 <= 2 * n * n <= X * n * n for X in range(2, 60) for n in range(1, 200))
check("Corollary 1.2: X n^2 + n + 1 <= 2 X n^2 for X >= 2, n >= 1", ok)

finish()
