"""Per-key minimal operators of the four-centre matched-slice coefficients (records FX / FXK), mod one prime.

Backs Paper 63 sec:four_centre's per-key reading (record FXK, docs/predictions/2026-11-17_fxk_per_key_recurrence.md)
through tests/test_paper63_fxk_per_key.py.  PROMOTED 2026-11-27 so that test no longer imports from debug/.  Verbatim
logic, type hints added; the sources (all left in place in debug/):

    debug/na_modguess.py      X, T, Basis, nullity, min_degree_bisect   (mod-p operator guessing, record NA)
    debug/na_modanalyze.py    T_powers, standard_form                   (null vector -> standard form)
    debug/intclass_lib.py     zp, content_reduce, trim, d_power_compose, right_rem, gcrd
    debug/fx_run.py           landau, _verify, minimal_windowed, and the run constants PRIMES, RMAX, MARGIN, EXTRA
    debug/fxk_run.py          fingerprint, per_key, SEQ_SHA

The only change of behaviour is that ``landau`` reads the case geometry from geovac.four_centre_slice.exact.params
(the promoted copy of debug/fx_exact.params, identical for the scored cases M1 and M2r) instead of through fx_run's
import chain.  The four mod-p helper groups are byte-identical in tests/paper59_intclass_support/; that copy serves the
Paper 59 guards and is not imported here.
"""
from __future__ import annotations

import hashlib
import time
from math import comb
from typing import Any, Callable, Dict, List, Optional, Sequence, Tuple

import flint

from geovac.four_centre_slice import exact as FX

PRIMES = (1073741441, 1073741381)
RMAX, MARGIN, EXTRA = 32, 30, 2
# sha256 of FX's saved scored sequences (as frozen in debug/fxk_run.py when record FXK was scored)
SEQ_SHA = {('M1', 1073741441): 'edcf845b3186660750e59e595724967ddb97e6903906ecbedf8d9d2ec4cbc3e1',
           ('M1', 1073741381): 'faf2f135acc4f6b7166af44a24734360d36f39dd0448cb0fa58743b8acc0526e',
           ('M2r', 1073741441): '55b8dfdf882c2a06ff765eb395d95244491f5129063172fa56fe31caa00e8576',
           ('M2r', 1073741381): 'e6374838388e38404cdcf9af7a90a19237a4d50de39d418b06e7f557239d489c'}

Op = List[Any]          # operator: list c[0..R] of flint.nmod_poly, L = sum_k c_k(x) (d/dx)^k


# ---------------------------------------------------------------------------------------------- na_modguess
def X(s: Sequence[Any], p: int) -> List[Any]:
    out = []
    for l in range(len(s) - 1):
        v = flint.nmod(l, p) / flint.nmod(2 * l - 1, p) * s[l - 1] if l >= 1 else flint.nmod(0, p)
        out.append(v + flint.nmod(l + 1, p) / flint.nmod(2 * l + 3, p) * s[l + 1])
    return out


def T(s: Sequence[Any], p: int) -> List[Any]:
    out = []
    for l in range(len(s) - 1):
        v = flint.nmod((l - 1) * l, p) / flint.nmod(2 * l - 1, p) * s[l - 1] if l >= 1 else flint.nmod(0, p)
        out.append(flint.nmod((l + 1) * (l + 2), p) / flint.nmod(2 * l + 3, p) * s[l + 1] - v)
    return out


class Basis:
    """Cache of x^j T^i s, extended on demand."""

    def __init__(self, s: Sequence[Any], p: int) -> None:
        self.p = p
        self.t = [list(s)]
        self.cols: Dict[Tuple[int, int], List[Any]] = {}

    def col(self, i: int, j: int) -> List[Any]:
        if (i, j) in self.cols:
            return self.cols[(i, j)]
        while len(self.t) <= i:
            self.t.append(T(self.t[-1], self.p))
        c = self.t[i] if j == 0 else X(self.col(i, j - 1), self.p)
        self.cols[(i, j)] = c
        return c


def nullity(B: Basis, R: int, Q: int, margin: int) -> tuple:
    keys = [(i, j) for i in range(R + 1) for j in range(Q + 1)]
    cols = [B.col(i, j) for i, j in keys]
    nrow = min(len(c) for c in cols)
    if nrow < len(keys) + margin:
        return None, keys, None
    M = flint.nmod_mat(nrow, len(keys), [cols[k][l] for l in range(nrow) for k in range(len(keys))], B.p)
    N, nul = M.nullspace()
    return nul, keys, (N, nrow)


def min_degree_bisect(B: Basis, R: int, margin: int, nmax: int) -> tuple:
    """Smallest Q with nullity >= 1 at order R by bisection (nullity is non-decreasing in Q: the ansatz space grows),
    Q up to the largest the rows allow (nmax = number of coefficients); returns (Q0, nullity at Q0) or (None, Qtop)."""
    Qtop = 0
    while (R + 1) * (Qtop + 2) + margin <= nmax - R - (Qtop + 1):
        Qtop += 1
    nul, _, _ = nullity(B, R, Qtop, margin)
    if not nul:
        return None, Qtop
    lo, hi = -1, Qtop                     # nullity(lo) = 0 (or lo = -1), nullity(hi) >= 1
    while hi - lo > 1:
        mid = (lo + hi) // 2
        n, _, _ = nullity(B, R, mid, margin)
        if n:
            hi = mid
        else:
            lo = mid
    n, _, _ = nullity(B, R, hi, margin)
    return hi, n


# ---------------------------------------------------------------------------------------------- na_modanalyze
def T_powers(R: int, p: int) -> List[Dict[int, Any]]:
    one_minus_x2 = flint.nmod_poly([1, 0, -1], p)
    ops = [{0: flint.nmod_poly([1], p)}]
    for _ in range(R):
        prev, new = ops[-1], {}
        for k, b in prev.items():
            new[k] = new.get(k, flint.nmod_poly([], p)) + one_minus_x2 * b.derivative()
            new[k + 1] = new.get(k + 1, flint.nmod_poly([], p)) + one_minus_x2 * b
        ops.append(new)
    return ops


def standard_form(keys: Sequence[Tuple[int, int]], v: Sequence[Any], p: int) -> Op:
    R = max(i for i, _ in keys)
    ops = T_powers(R, p)
    c = [flint.nmod_poly([], p) for _ in range(R + 1)]
    for (i, j), a in zip(keys, v):
        xj = flint.nmod_poly([0] * j + [int(a)], p)
        for k, b in ops[i].items():
            c[k] += xj * b
    return c


# ---------------------------------------------------------------------------------------------- intclass_lib
def zp(p: int) -> Any:
    return flint.nmod_poly([], p)


def content_reduce(c: Op) -> Op:
    g = None
    for ck in c:
        if ck.degree() >= 0:
            g = ck if g is None else g.gcd(ck)
            if g.degree() == 0:
                break
    if g is None or g.degree() <= 0:
        lc = c[-1].leading_coefficient()
        return [ck * (1 / lc) for ck in c]
    out = [divmod(ck, g)[0] for ck in c]
    lc = out[-1].leading_coefficient()
    return [ck * (1 / lc) for ck in out]


def trim(c: Op) -> Op:
    c = list(c)
    while len(c) > 1 and c[-1].degree() < 0:
        c.pop()
    return c


def d_power_compose(c: Op, m: int, p: int) -> Op:
    """d^m o L = sum_k sum_i binom(m,i) c_k^(i) d^(k+m-i)"""
    R = len(c) - 1
    out = [zp(p) for _ in range(R + m + 1)]
    for k, ck in enumerate(c):
        d = ck
        for i in range(m + 1):
            out[k + m - i] += d * (comb(m, i) % p)
            d = d.derivative()
    return out


def right_rem(L1: Op, L2: Op, p: int) -> Op:
    """pseudo-remainder of L1 by L2 (left multiples only), order < ord L2"""
    L1 = trim(L1)
    b = len(L2) - 1
    while len(L1) - 1 >= b and not (len(L1) == 1 and L1[0].degree() < 0):
        a = len(L1) - 1
        T_ = d_power_compose(L2, a - b, p)
        l1, lt = L1[-1], T_[-1]
        g = l1.gcd(lt)
        f1, ft = divmod(lt, g)[0], divmod(l1, g)[0]
        L1 = trim([f1 * x - ft * y for x, y in zip(L1, T_)])
        if len(L1) == 1 and L1[0].degree() < 0:
            return L1
        L1 = content_reduce(L1)
    return L1


def gcrd(L1: Op, L2: Op, p: int) -> Op:
    A, B = trim(L1), trim(L2)
    if len(A) < len(B):
        A, B = B, A
    while not (len(B) == 1 and B[0].degree() < 0):
        Rm = right_rem(A, B, p)
        A, B = B, Rm
        if len(A) == 1:                  # order 0: gcrd trivial
            break
    return content_reduce(A)


# ---------------------------------------------------------------------------------------------- fx_run
def landau(case: str) -> Dict[str, Any]:
    """Landau contacts xZ, xW of a case's geometry and which one dominates."""
    p = FX.params(case)
    D1, a, b = p['D1'], p['a'], p['b']
    xZ, xW = (D1 ** 2 + a ** 2) / (2 * D1 * a), (D1 ** 2 + b ** 2) / (2 * D1 * b)
    rZ, rW = min(D1, a) / max(D1, a), min(D1, b) / max(D1, b)
    return dict(xZ=xZ, xW=xW, dom='Z' if rZ > rW else ('W' if rW > rZ else 'tie'))


def _verify(Bf: Basis, keys: Sequence[Tuple[int, int]], vec: Sequence[Any], p: int) -> Tuple[bool, int]:
    cols = [Bf.col(i, j) for i, j in keys]
    nrow = min(len(c) for c in cols)
    zero = flint.nmod(0, p)
    for l in range(nrow):
        s = zero
        for a, c in zip(vec, cols):
            s += a * c[l]
        if int(s):
            return False, nrow
    return True, nrow


def minimal_windowed(seq: Sequence[int], p: int, Lg: int, Rmax: int = RMAX, margin: int = MARGIN,
                     extra: int = EXTRA) -> Dict[str, Any]:
    """NA's bisection on the window L <= Lg; annihilators at R0..R0+extra verified on every row of the full sequence;
    minimal operator = gcrd (intclass_lib.minimal_operator's construction, with a guess window and verification)."""
    nm = [flint.nmod(int(v) % p, p) for v in seq]
    Bg, Bf = Basis(nm[:Lg + 1], p), Basis(nm, p)
    trade, R0 = {}, None
    for R in range(1, Rmax + 1):
        Q0, info = min_degree_bisect(Bg, R, margin, Lg + 1)
        trade[R] = (Q0, info)
        if Q0 is not None:
            R0 = R
            break
    if R0 is None:
        return dict(found=False, trade=trade)
    ops, found, ver = [], [], []
    for R in range(R0, R0 + extra + 1):
        Q0, nul = min_degree_bisect(Bg, R, margin, Lg + 1)
        if Q0 is None:
            continue
        nv, keys, (N, nrow_g) = nullity(Bg, R, Q0, margin)
        found.append((R, Q0, nv))
        for col in range(nv):
            vec = [N[i, col] for i in range(len(keys))]
            ok, nrow_f = _verify(Bf, keys, vec, p)
            ver.append(dict(R=R, ok=ok, rows_guess=nrow_g, rows_checked=nrow_f, held_out=nrow_f - nrow_g))
            ops.append(standard_form(keys, vec, p))
    g = ops[0]
    for o in ops[1:]:
        g = gcrd(g, o, p)
    g = content_reduce(g)
    return dict(found=True, search=(R0, trade[R0][0], trade[R0][1]), annihilators=found, verify=ver,
                verified=all(v['ok'] for v in ver), min_held_out=min(v['held_out'] for v in ver),
                c=g, order=len(g) - 1, degree=max(x.degree() for x in g), trade=trade)


# ---------------------------------------------------------------------------------------------- fxk_run
def fingerprint(c: Op) -> str:
    """16-hex sha1 of the content-reduced monic operator's integer coefficients."""
    c = content_reduce(c)
    h = hashlib.sha1()
    for ck in c:
        h.update(str([int(a) for a in ck.coeffs()]).encode())
        h.update(b'|')
    return h.hexdigest()[:16]


def per_key(seqs: Dict[str, Sequence[int]], p: int, Lg: int, Rmax: int = RMAX,
            log: Optional[Callable[..., Any]] = print) -> Tuple[Dict[str, dict], Dict[str, Op]]:
    """Minimal operator of every in-scope key on the window L <= Lg, verified on all rows of the sequence."""
    recs, ops = {}, {}
    for k in sorted(seqs):
        s = seqs[k]
        if not any(int(v) % p for v in s[2:]):
            recs[k] = dict(in_scope=False)
            continue
        t = time.time()
        r = minimal_windowed([int(v) % p for v in s], p, Lg, Rmax)
        rec = dict(in_scope=True, found=r['found'])
        if r['found']:
            rec.update(search=list(r['search'][:2]), order=r['order'], degree=r['degree'], verified=r['verified'],
                       min_held_out=r['min_held_out'], fp=fingerprint(r['c']))
            ops[k] = content_reduce(r['c'])
        else:
            rec['Qtop'] = {Rr: v[1] for Rr, v in r['trade'].items()}     # no operator of order R and degree <= Qtop
        rec['seconds'] = round(time.time() - t, 1)
        recs[k] = rec
        log(p, k[:70], {x: rec.get(x) for x in ('found', 'order', 'degree', 'search', 'verified', 'seconds')})
    return recs, ops
