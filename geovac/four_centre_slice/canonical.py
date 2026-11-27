"""Canonical basis for the depth-2 named bases of the reducer (product-rule identity sets I_F), record FX.
API: natural_factors(case), canonical(res, Fnat, K), depth2_keys(res).

Promoted verbatim from ``debug/fx_indep.py`` (type hints added; no computation changed) for the guard
``tests/test_paper63_four_centre_matched.py`` (Paper 63 sec:four_centre; record
docs/predictions/2026-11-17_four_centre_recurrence.md).  The debug script stays as the sprint record.
"""
from __future__ import annotations

from typing import Any

from fractions import Fraction as Fr

from geovac.four_centre_slice import _field as NE
from geovac.four_centre_slice import reducer as X
from geovac.four_centre_slice import exact as FX

P_AUX = 1073741441



# ---------------------------------------------------------------------------------------------- natural factors
def natural_factors(case: Any, Ls: Any = range(2, 7)) -> Any:
    """{panel: set of factors (c, d)} put on the panel by the engine (rho2 E1 factor + psi E1 factors), and whether
    the set is the same for every L in Ls."""
    K = NE.Field(P_AUX)
    eng = FX.Engine(case, K)
    Lm = max(Ls)
    it, kt = NE.bessel_tables(K, Lm + 2)
    Qs = list(eng._Q_steps(Lm)) if eng.matched else None
    per = {}
    for L in Ls:
        for panel in eng.panels:
            fs = set()
            fts = eng.f_terms_matched(L, Qs[L], panel) if eng.matched else eng.f_terms_equal(L, panel, it, kt)
            for t in fts:
                fs.update(t[6])
            pts, _, _ = eng.psi(L, panel, it, kt)
            for t in pts:
                fs.update(t[3])
            per.setdefault(panel, []).append(frozenset(fs))
    stable = all(len(set(v)) == 1 for v in per.values())
    return {panel: set().union(*v) for panel, v in per.items()}, stable


# ---------------------------------------------------------------------------------------------- identity sets
def _valid(F: Any, A: Any, B: Any) -> Any:
    for c, d in F:
        if c == 0:
            return False
        q = Fr(-d) / c
        if A < q and (B is None or q < B):
            return False
        if q == A and A != 0:
            return False
        if B is not None and q == B:
            return False
        if B is None and c <= 0:
            return False
    return True


def identity_set(lam: Any, E: Any, p: Any, A: Any, B: Any, Fnat: Any = None) -> Any:
    """Members {f: ((lam_f, E_f, p_f), m_f)} of the product-rule set containing B(lam, E, p, [A, B]), with F, or None
    (lam = 0, a non-natural factor when Fnat is given, or the identity invalid on the panel)."""
    lam, p = Fr(lam), Fr(p)
    if lam == 0:
        return None
    f1 = (-lam, lam * p)
    F = [tuple(Fr(v) for v in f) for f in E] + [f1]
    if Fnat is not None and any(f not in Fnat for f in F):
        return None
    if not _valid(F, A, B):
        return None
    mem = {}
    for f in set(F):
        rest = list(F)
        rest.remove(f)
        mem[f] = ((-f[0], tuple(sorted(rest)), Fr(-f[1]) / f[0]), F.count(f))
    return F, mem


def _bnd(R: Any, K: Any, F: Any, A: Any, B: Any, ck: Any) -> Any:
    """{CK: coeff} of [prod_F E1(x_f)]_A^B (finite part at A = 0), ck multiplied in."""
    red = X.Reducer(R, A, B)
    one = R.poly([K(1)])
    red._boundary(Fr(0), tuple(sorted(F)), ck, one, None, red.B, 1)
    red._boundary(Fr(0), tuple(sorted(F)), ck, one, None, red.A, -1)
    return red.out


def _srt(atoms: Any) -> Any:
    return tuple(sorted(atoms, key=repr))


def canonical(res: Any, Fnat: Any, K: Any, stats: Any = None) -> Any:
    """Rewrite {CK: q} (fx_exact output) to the canonical basis.  Fnat: {(A, B): natural factor set}."""
    R = X.Ring(K)
    out = {}
    for (e0, atoms), v in res.items():
        Bs = [a for a in atoms if a[0] == 'B']
        if not Bs:
            X.add(out, (e0, atoms), v)
            continue
        assert len(Bs) == 1, atoms
        b = Bs[0]
        i = atoms.index(b)
        rest = atoms[:i] + atoms[i + 1:]
        _, lam, E, p, A, Bend = b
        s = identity_set(lam, E, p, A, Bend, Fnat.get((A, Bend)))
        me = (lam, E, p)
        if s is None:
            X.add(out, (e0, atoms), v)
            continue
        F, mem = s
        tgt_f = max(mem, key=lambda f: repr(mem[f][0]))
        if mem[tgt_f][0] != me:
            X.add(out, (e0, atoms), v)
            continue
        if stats is not None:
            stats['eliminated'] = stats.get('eliminated', 0) + 1
        mt, dt = K(mem[tgt_f][1]), tgt_f[1]
        for f, (key, m) in mem.items():
            if f == tgt_f:
                continue
            nb = ('B', key[0], key[1], key[2], A, Bend)
            X.add(out, (e0 + dt - f[1], _srt(rest + (nb,))), -v * K(m) / mt)
        for k, w in _bnd(R, K, F, A, Bend, (e0 + dt, rest)).items():
            X.add(out, k, -v * w / mt)
    return X.canon({k: v for k, v in out.items() if X.nz(v)}, K)


def depth2_keys(res: Any) -> Any:
    return [k for k in res if any(a[0] == 'B' for a in k[1])]
