"""Part B of debug/lit_scan/2026-11-18_zhou_matuzas_checks_memo.md.

Matuzas, arXiv:2610.00036: I(alpha) = int e^{-sum alpha_i r_i} / (r1 r2 r3 r4 r12 r23 r34 r41).
(a) his equal-exponent closed form (4.6) against his one-dimensional form (2.8) and Table 1;
(b) (2.8) at (1,2,3,5) and (1,1,2,2) against Table 1;
(c) an independent route at equal exponents: the Legendre-contracted radial form (re-derived here:
    four P_l around the cycle give (4 pi)^4 / (2l+1)^3, product of r_<^l / r_>^{l+1} = q^{2l+1} /
    (r1 r2 r3 r4)), in ordered-sector variables, Gauss-Legendre in float64.
"""
from __future__ import annotations

import json
from pathlib import Path

import mpmath as mp
import numpy as np

mp.mp.dps = 40
ROOT = Path(__file__).resolve().parent.parent
TABLE1 = {(1, 1, 1, 1): "3159.6089925136516379115604290610",
          (1, 2, 3, 5): "78.310453509899369858518853095014",
          (1, 1, 2, 2): "716.43823041968417808646698360606"}


def closed_equal(lam=1):
    return (4 * mp.pi)**4 / mp.mpf(lam)**4 * (mp.polylog(3, mp.mpf(1) / 4) / 2 - 7 * mp.zeta(3) / 24
                                             + mp.pi**2 * mp.log(2) / 12 - 2 * mp.log(2)**3 / 3)


def one_dim(al):
    a1, a2, a3, a4 = [mp.mpf(a) for a in al]
    S = a1 + a2 + a3 + a4
    P = a1 * a2 * a3 * a4
    r = a1 * a3 / (a2 * a4)
    cyc = [(a1, a2), (a2, a3), (a3, a4), (a4, a1)]

    def g(x):
        FA = (a1 + (S - a1) * x) * (a3 + (S - a3) * x) / (x * (S - a2 + a2 * x) * (S - a4 + a4 * x))
        FB = (a2 + (S - a2) * x) * (a4 + (S - a4) * x) / (x * (S - a1 + a1 * x) * (S - a3 + a3 * x))
        Xi = mp.mpf(1)
        for a in (a1, a2, a3, a4):
            Xi *= (S - a + a * x)
        for (p, q) in cyc:
            Xi /= (p + q + (S - p - q) * x)
        return mp.log(FA) / (1 - x / r) + mp.log(FB) / (1 - r * x) + mp.log(Xi)

    f = lambda x: (g(x) + mp.log(x)) * (mp.log(1 + x) - mp.log(1 - x)) / (2 * x)
    pts = sorted({mp.mpf(0), mp.mpf(1)} | ({r} if 0 < r < 1 else set()) | ({1 / r} if 0 < 1 / r < 1 else set()))
    if r == 1:                      # removable 0/0 at x = 1 only; the endpoint is not sampled
        pts = [mp.mpf(0), mp.mpf(1) / 2, mp.mpf(1)]
    return (4 * mp.pi)**4 / P * mp.quad(f, pts)


def sector_equal(N=120, L=4000):
    """3 (4 pi)^4 int_[0,1]^3 v w^2 / D^4 [16 f(u v w) + 8 f(u v^2 w)], D = 1 + w(1 + v + u v),
    f(q) = Li3(q) - Li3(-q) = 2 sum_{l} q^(2l+1) / (2l+1)^3  (Matuzas Eq. 2.4 at equal exponents;
    the sector count 16/8 is re-derived: m = 2 when the two largest radii are opposite on C4)."""
    xg, wg = np.polynomial.legendre.leggauss(N)
    xg = 0.5 * (xg + 1)
    wg = 0.5 * wg
    U, V, W = np.meshgrid(xg, xg, xg, indexing="ij")
    WT = wg[:, None, None] * wg[None, :, None] * wg[None, None, :]
    D = 1 + W * (1 + V + U * V)

    def f(q):
        acc = np.zeros_like(q)
        q2 = q * q
        term = q.copy()
        for l in range(L):
            acc += term / (2 * l + 1)**3
            term *= q2
        return 2 * acc
    integrand = V * W**2 / D**4 * (16 * f(U * V * W) + 8 * f(U * V**2 * W))
    return 3 * (4 * np.pi)**4 * float(np.sum(WT * integrand))


out = {}
ce = closed_equal()
out["closed_equal_(4.6)"] = mp.nstr(ce, 35)
print("(4.6)  ", mp.nstr(ce, 35), " vs Table 1 rel", mp.nstr(abs(ce / mp.mpf(TABLE1[(1, 1, 1, 1)]) - 1), 5))
for al, ref in TABLE1.items():
    v = one_dim(al)
    out["one_dim_(2.8)_%s" % (al,)] = mp.nstr(v, 35)
    print("(2.8)", al, mp.nstr(v, 35), "rel vs Table 1", mp.nstr(abs(v / mp.mpf(ref) - 1), 5))
for N in (60, 120):
    s = sector_equal(N=N, L=1500)
    out["sector_equal_N%d" % N] = s
    print("independent sector route N", N, s, "rel vs (4.6)", float(abs(s / ce - 1)))
(ROOT / "debug" / "data" / "lit_scan_matuzas_check.json").write_text(json.dumps(out, indent=1))
