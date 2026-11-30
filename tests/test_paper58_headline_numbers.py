"""Pin the two OWED headline numbers Paper 58 leans on.

The 2026-08-15 full /qa certifying run found Paper 58's two most-quotable numbers
were backed only by exploratory ``debug/`` drivers (matrix-logged OWED), not by a
pytest assertion -- which is exactly how a single-digit corruption could reach the
paper text and survive the whole suite (the run's two number-seeds did precisely
that). These two ``@slow`` tests close that gap:

  (AA|BB) decided census  195/195 nonzero, 0 Gaunt-zero, 0 accidental
                          (Z_A=3, Z_B=1, n_max=2, R=3; cf. debug/step2_decided_census.py)
  H2 native FCI energy    -1.106556606091 Ha
                          (R=1.4, 1s-per-centre; geovac/native_h2_molecule.py,
                          promoted 2026-11-27 from debug/step1_native_molecule.py)

Both legs are geovac-only (stable regardless of debug/ pruning).

The third OWED headline number -- the NaH Table II well minimum (R_eq = 3.736 a0,
D_e = 1.071 eV) -- is pinned in
test_paper58_nah_ladder.py::test_paper58_nah_well_minimum_reproduces, where the
NaH scan machinery already lives.
"""

from __future__ import annotations

import sys
from fractions import Fraction
from itertools import product
from pathlib import Path

import pytest

sp = pytest.importorskip("sympy")

REPO = Path(__file__).resolve().parents[1]

from geovac.two_center_eri import (  # noqa: E402
    R_s, aabb_closed_form, multipole_decomposition,
)


# ---------------------------------------------------- (AA|BB) DECIDED census: 195
# geovac-only replication of debug/step2_decided_census.py on Paper 58's own
# config, pinning the DECIDED (not merely counted) headline: 195 permitted, all
# 195 proven genuinely nonzero by Lindemann separation, 0 missed symmetry zeros,
# 0 accidental zeros.

_ZA, _ZB, _RCEN = Fraction(3), Fraction(1), sp.Integer(3)
_ORBS = [(1, 0, 0), (2, 0, 0), (2, 1, -1), (2, 1, 0), (2, 1, 1)]


def _side_permitted(a, b, Mv):
    l1, l2 = a[1], b[1]
    return any((l1 + l2 + L) % 2 == 0 and abs(Mv) <= L
               for L in range(abs(l1 - l2), l1 + l2 + 1))


def _gaunt_all_zero(a, b, c, d):
    tA = multipole_decomposition(_ZA, *a, _ZA, *b)
    tB = multipole_decomposition(_ZB, *c, _ZB, *d)
    for _LA, MA, gA, _r, _bb in tA:
        for _LB, MB, gB, _r2, _b2 in tB:
            if MA + MB == 0 and sp.simplify(gA * gB) != 0:
                return False
    return True


def _decide_zero(expr, Rval):
    """Lindemann decision: group by exponential rate, require every A_j(R) = 0."""
    groups: dict = {}
    for term in sp.Add.make_args(sp.expand(expr)):
        rate, coeff = sp.Integer(0), sp.Integer(1)
        for f in sp.Mul.make_args(term):
            if isinstance(f, sp.exp):
                arg = sp.expand(f.args[0])
                d = -sp.diff(arg, R_s)
                rate += d
                coeff *= sp.exp(sp.expand(arg + d * R_s))
            else:
                coeff *= f
        key = sp.nsimplify(rate)
        groups[key] = groups.get(key, 0) + coeff
    return all(sp.simplify(c.subs(R_s, Rval)) == 0 for c in groups.values())


@pytest.mark.slow
def test_paper58_aabb_decided_census_is_195_of_195():
    permitted = []
    for p, q, r, s in product(range(len(_ORBS)), repeat=4):
        a, b, c, d = _ORBS[p], _ORBS[q], _ORBS[r], _ORBS[s]
        MA, MB = b[2] - a[2], d[2] - c[2]
        if MA + MB != 0:
            continue
        if _side_permitted(a, b, MA) and _side_permitted(c, d, MB):
            permitted.append((a, b, c, d))
    assert len(permitted) == 195, "permitted count drifted from Paper 58's 195"

    n_nonzero = n_gaunt = n_accidental = 0
    for a, b, c, d in permitted:
        if _gaunt_all_zero(a, b, c, d):
            n_gaunt += 1
            continue
        e = aabb_closed_form(_ZA, a, b, _ZB, c, d)
        if _decide_zero(e, _RCEN):
            n_accidental += 1
        else:
            n_nonzero += 1
    assert (n_nonzero, n_gaunt, n_accidental) == (195, 0, 0)


def test_paper58_census_deciders_are_alive():
    """Positive control for the census above -- WITHOUT this, that guard
    cannot fail for the reason it exists.

    The wrong answer this rejects: a `_decide_zero` that never decides a
    zero.  Hard-wire it to `return False` and the census still reports
    (195, 0, 0) and still passes -- fire-tested 2026-09-07, the plant DID
    NOT FIRE.  "195 proven genuinely nonzero" means the decider looked;
    the tuple alone cannot distinguish looking from being asleep.

    Both directions are pinned on a REAL census expression, so the
    exponential-rate grouping and the substitution are both exercised --
    a decider reduced to `expr == 0` fails the (R-3) case.
    """
    a = _ORBS[0]
    e = aabb_closed_form(_ZA, a, a, _ZB, a, a)
    assert not _decide_zero(e, _RCEN), "genuine (1s1s|1s1s) declared zero"
    assert _decide_zero(e - e, _RCEN), "identical cancellation not decided"
    assert _decide_zero(sp.expand(e * (R_s - _RCEN)), _RCEN), \
        "pointwise root at R=3 not decided (grouping or subs is dead)"
    assert not _decide_zero(sp.expand(e * (R_s - _RCEN - 1)), _RCEN), \
        "decider fires on a nonzero expression"

    # The other decider, negative direction only -- see the note below.
    assert not _gaunt_all_zero(a, a, a, a)


@pytest.mark.slow
def test_paper58_zero_gaunt_zeros_is_forced_not_measured():
    """The headline's `0 Gaunt-zero` is a property of the BASIS, not a find.

    No quartet of `_ORBS` is Gaunt-forbidden -- 0 of 625 -- so
    `_gaunt_all_zero` cannot return True anywhere in the census and the 0
    is forced.  This is why the control above pins that decider in the
    negative direction only: on this configuration there is no positive
    case to pin it against.  Recorded so the 0 is not read as evidence
    that a search was run and came back empty.
    """
    n_forbidden = 0
    for p, q, r, s in product(range(len(_ORBS)), repeat=4):
        a, b, c, d = _ORBS[p], _ORBS[q], _ORBS[r], _ORBS[s]
        if (b[2] - a[2]) + (d[2] - c[2]) != 0:
            continue
        if _gaunt_all_zero(a, b, c, d):
            n_forbidden += 1
    assert n_forbidden == 0


# ---------------------------------------------- native H2 end-to-end FCI energy
@pytest.mark.slow
def test_paper58_native_h2_fci_energy():
    """Paper 58 Sec. II compose check: H2 at R=1.4, 1s-per-centre, native S+h+g
    -> FCI + V_NN = -1.106556606091 Ha (the value the Gaussian-fit path converges
    onto).

    This is a SECOND route to a number whose permanent backing is
    tests/test_paper58_qfd.py::test_h2_certified_energy_and_tau_termination,
    which pins the same energy from geovac/qfd_assemble.py to 38 digits.
    It used to import debug/step1_native_molecule (via a debug/ sys.path
    insertion, C22, 2026-09-07); that driver and its N3b/Topos-3 helpers
    were promoted verbatim into geovac/native_h2_molecule.py on 2026-11-27,
    the standing repair, so the route no longer vanishes if debug/ is pruned.
    """
    from geovac import native_h2_molecule as step1
    S, h = step1.build_S_h()
    g = step1.build_g(verbose=False)
    energy = step1.solve(S, h, g)
    assert energy == pytest.approx(-1.106556606091, abs=1e-9)


@pytest.mark.slow
def test_paper58_gaussian_fit_converges_onto_native_h2():
    """Paper 58 sec:census compose check, the Gaussian side: "Evaluating the
    identical basis through Gaussian-fitted integrals converges monotonically
    onto that value as the fit deepens (2.7e-3, 3.0e-4, 4.5e-5, 8.0e-6, 1.9e-6
    Ha at 4, 6, 8, 10, 12 primitives) ... The residual sits in h, not in g:
    the electron-repulsion tensors agree to 1.9e-8 and the overlaps to 1.5e-8
    at ten primitives, while the one-electron terms lag".

    Two engines: the native closed forms (geovac.native_h2_molecule) and the
    McMurchie-Davidson engine on least-squares Gaussian fits of the 1s Slater
    shape (geovac.noci_engine).  Wrong answers rejected: a ladder that is not
    monotone or approaches from below; printed gaps that are not these; a
    residual that sits in g or S instead of h; a lag carried by the kinetic
    energy alone (the nuclear attraction lags by about twice as much).
    """
    import math
    import numpy as np
    from geovac import native_h2_molecule as native
    from geovac import noci_engine as E

    NATIVE = -1.106556606091
    R = 1.4
    cA, cB = np.array([0.0, 0.0, 0.0]), np.array([0.0, 0.0, R])

    def gaussian_set(n_gauss):
        a, dco, _q = E.fit_sto_shape(0, 1, n_gauss=n_gauss)
        sh = {"1s": (a, dco)}
        orbs = [E.sto_shape_basis(c, "1s", 1.0, sh, (0, 0, 0)) for c in (cA, cB)]
        return E.integral_set_md(orbs, [(cA, 1.0), (cB, 1.0)]), orbs

    printed = {4: 2.7e-3, 6: 3.0e-4, 8: 4.5e-5, 10: 8.0e-6, 12: 1.9e-6}
    gaps = []
    for n_gauss, want in printed.items():
        (s, h, g), _orbs = gaussian_set(n_gauss)
        ht, gt = E.transform_integrals(E.lowdin_orbitals(s), h, g)
        gap = float(E.fci_ground(ht, gt, 2)) + 1.0 / R - NATIVE
        assert gap == pytest.approx(want, rel=0.02), (n_gauss, gap, want)
        gaps.append(gap)
    assert all(b < a for a, b in zip(gaps, gaps[1:])) and gaps[-1] > 0, gaps

    S0, h0 = native.build_S_h()
    g0 = native.build_g(verbose=False)
    (s, h, g), orbs = gaussian_set(10)
    S0, h0 = np.array(S0, float), np.array(h0, float)
    d_s = float(np.abs(s - S0).max())
    d_h = float(np.abs(h - h0).max())
    d_g = float(np.abs(g - np.array(g0, float)).max())
    assert d_s == pytest.approx(1.5e-8, rel=0.05), d_s
    assert d_g == pytest.approx(1.9e-8, rel=0.05), d_g
    assert d_h > 100 * max(d_s, d_g), (d_h, d_s, d_g)

    # which one-electron term lags: analytic 1s kinetic integrals (zeta = 1),
    # T_aa = 1/2 and T_ab = -S_ab/2 + (1 + R) e^{-R}; V = h - T on each side.
    t_ab = -S0[0, 1] / 2.0 + (1.0 + R) * math.exp(-R)
    t_exact = np.array([[0.5, t_ab], [t_ab, 0.5]])
    t_gauss = np.array([[E.kinetic_md(p, q) for q in orbs] for p in orbs])
    d_t = float(np.abs(t_gauss - t_exact).max())
    d_v = float(np.abs((h - t_gauss) - (h0 - t_exact)).max())
    assert d_t > 100 * max(d_s, d_g) and d_v > 100 * max(d_s, d_g), (d_t, d_v)
    assert d_v / d_t == pytest.approx(2.0, abs=0.3), (d_t, d_v)
