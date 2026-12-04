#!/usr/bin/env python3
"""WP-180 mirror: lsqvce.kernel.stat tCrit, delta0 (Student t) and fCrit.

Three checks, each a port of the MATLAB route against an independent oracle.

1. tCrit for nu >= 1e4: the Cornish-Fisher expansion of the Student-t
   quantile in the normal critical value z (Abramowitz & Stegun 26.7.5, four
   terms) against 60-digit mpmath roots of I_x(nu/2, 1/2) = alpha,
   x = nu/(nu + t^2). The beta form it replaces was 1.5e-2 off at nu = 3e7
   (review of 7.5.0, N-009); the expansion's worst error is printed per nu.

2. delta0(alpha, beta, nu): the non-centrality at which the two-sided t test
   with k = tCrit(alpha, nu) has power 1 - beta. Power = P(|Z + d| > k S),
   S^2 = chi2_nu / nu, integrated over y = log S^2 with the self-normalised
   density exp((nu/2)(y - expm1(y))) on the limits of stat.tPower. Oracle:
   Monte Carlo with 2e6 draws of (Z, S); the power at the returned delta0 is
   printed in standard errors from 0.8. The normal value is printed beside
   it: the gap is the MDB the normal delta0 understated (N-011).

3. fCrit(alpha, d1, d2) = (d2/d1) (1 - y)/y, y = I^-1(alpha; d2/2, d1/2),
   and fInv(p) with 1 - xb from the 'upper' inverse, against the closed form
   of F(1,1) (a squared Cauchy): x = cot(pi alpha / 2)^2 (N-014).

Run:  python3 dev/validation/wp180_tcrit_mirror.py
Created 2026-12-04 (CET, UTC+01:00) with assistance from Claude (Anthropic),
model Claude Opus 5.5 -- WP-180.
"""
import mpmath as mp
import numpy as np
from scipy import integrate, special, stats

mp.mp.dps = 60


def t_exact(alpha, nu):
    nu = mp.mpf(nu)
    a = mp.mpf(alpha)
    f = lambda t: mp.betainc(nu / 2, mp.mpf(1) / 2, 0, nu / (nu + t * t),
                             regularized=True) - a
    return mp.findroot(f, mp.mpf(-special.ndtri(alpha / 2)),
                       tol=mp.mpf(10) ** -40)


def t_cf(alpha, nu):
    z = -special.ndtri(alpha / 2)
    g1 = (z**3 + z) / 4
    g2 = (5 * z**5 + 16 * z**3 + 3 * z) / 96
    g3 = (3 * z**7 + 19 * z**5 + 17 * z**3 - 15 * z) / 384
    g4 = (79 * z**9 + 776 * z**7 + 1482 * z**5 - 1920 * z**3 - 945 * z) / 92160
    return z + (g1 + (g2 + (g3 + g4 / nu) / nu) / nu) / nu


def t_power(d, k, nu):
    g = lambda y: np.exp((nu / 2) * (y - np.expm1(y)))
    h = lambda y: g(y) * (special.ndtr(d - k * np.exp(y / 2))
                          + special.ndtr(-k * np.exp(y / 2) - d))
    a = np.sqrt(276 / nu)
    lo = -1.7 * a if 1.7 * a <= 1 else -(1 + 138 / nu)
    hi = a
    quad = lambda f: (integrate.quad(f, lo, 0, epsabs=0, epsrel=1e-10, limit=200)[0]
                      + integrate.quad(f, 0, hi, epsabs=0, epsrel=1e-10, limit=200)[0])
    return quad(h) / quad(g)


def bisect(pow_fn, want):
    lo, hi = 0.0, 1.0
    while pow_fn(hi) < want and hi < 1e6:
        hi *= 2
    for _ in range(200):
        mid = (lo + hi) / 2
        if pow_fn(mid) < want:
            lo = mid
        else:
            hi = mid
        if hi - lo < 1e-12:
            break
    return (lo + hi) / 2


def main():
    print("1. tCrit, Cornish-Fisher vs mpmath (worst rel. error over alpha "
          "in 0.5 .. 1e-30)")
    alphas = [0.5, 0.05, 1e-3, 1e-6, 1e-10, 1e-17, 1e-30]
    for nu in [1e4, 1e5, 1e6, 1e7, 3e7, 1e9, 1e12]:
        worst = max(float(abs(t_cf(a, nu) / t_exact(a, nu) - 1)) for a in alphas)
        print(f"   nu {nu:8.0e}  worst {worst:.1e}")

    print("2. delta0 under Student t (beta 0.2): integral vs Monte Carlo")
    rng = np.random.default_rng(1)
    n = 2_000_000
    for nu, alpha in [(10, 1e-3 / 30), (1, 1e-3), (3, 0.05), (100, 1e-3),
                      (1e4, 1e-3), (1e6, 1e-6)]:
        k = stats.t.isf(alpha / 2, nu)
        d0 = bisect(lambda d: t_power(d, k, nu), 0.8)
        kz = stats.norm.isf(alpha / 2)
        dn = bisect(lambda d: special.ndtr(d - kz) + special.ndtr(-kz - d), 0.8)
        z = rng.standard_normal(n)
        s = np.sqrt(rng.chisquare(nu, n) / nu)
        pmc = np.mean(np.abs((z + d0) / s) > k)
        print(f"   nu {nu:8g} alpha {alpha:.2g}: delta0 {d0:.6f} (normal "
              f"{dn:.6f}); MC power {pmc:.5f}, "
              f"{(pmc - 0.8) / np.sqrt(0.16 / n):+.1f} se")

    print("3. fCrit / fInv on F(1,1) = Cauchy^2 (rel. error)")
    for a in [1e-3, 1e-5, 1e-7, 1e-9, 1e-12, 1e-15]:
        y = special.betaincinv(0.5, 0.5, a)
        yc = 1 - y if y <= 0.5 else special.betainccinv(0.5, 0.5, a)
        x = yc / y
        ref = float(mp.cot(mp.pi * mp.mpf(a) / 2) ** 2)
        print(f"   fCrit({a:.0e}, 1, 1) rel {abs(x / ref - 1):.1e}")
    for p in [0.1, 0.5, 0.9, 1 - 2**-30]:
        xb = special.betaincinv(0.5, 0.5, p)
        xc = 1 - xb if xb <= 0.5 else special.betainccinv(0.5, 0.5, p)
        ref = float(mp.tan(mp.pi * mp.mpf(p) / 2) ** 2)
        print(f"   fInv({p:.10g}, 1, 1) rel {abs((xb / xc) / ref - 1):.1e}")


if __name__ == "__main__":
    main()
