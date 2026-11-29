"""Paper 58 headline 3 (abstract; Sec. census "decided census"): the (AA|BB) block DECIDED.

Claim: on the census configuration (Z_A = 3, Z_B = 1, n_max = 2, R = 3) the counting rules permit
195 (AA|BB) entries, and every one of them is genuinely nonzero: 0 accidental zeros and 0
symmetry (Gaunt) zeros the counting missed.  So the counted density is the true density on
that block.

Route: the closed-form (AA|BB) integrals of geovac.two_center_eri, which are exponential-only
with rational rates, so each entry is DECIDED (not thresholded) by Lindemann-Weierstrass
separation: group by exponential rate and ask whether every coefficient vanishes at R = 3.
The permitted set is recomputed here from the counting rule (m-conservation across the pair,
per-side Gaunt feasibility).  Nothing is read back from the exploratory driver
debug/step2_decided_census.py, which this test replaces as the backing.

The sampled tests in tests/test_two_center_eri_aabb.py (4 entries at the census point, 4 at
one off-census point) stay; this file is the whole block at the census point.

Scope: "decided nonzero" is a statement about the closed forms aabb_closed_form returns.  Their
agreement with independent routes is checked on a sample in tests/test_two_center_eri_aabb.py,
not here, so a closed form that is wrong but nonzero would pass this test.  Each entry also needs
a positive numerical witness (some rate group nonzero at 60 digits), so a zero that sympy cannot
simplify cannot be counted as nonzero.

Wrong answers this rejects: a permitted count other than 195 (a mis-stated counting rule);
any accidental zero; a Gaunt zero the counting missed; a decision that waves entries through
(the decider is exercised on a known zero below).  Cost ~2 min; @pytest.mark.slow.
"""
from __future__ import annotations

from fractions import Fraction
from itertools import product

import pytest

sp = pytest.importorskip("sympy")

from geovac.two_center_eri import R_s, aabb_closed_form, multipole_decomposition  # noqa: E402

Z_A, Z_B, R_CEN = Fraction(3), Fraction(1), sp.Integer(3)
ORBS = [(1, 0, 0), (2, 0, 0), (2, 1, -1), (2, 1, 0), (2, 1, 1)]


def _side_permitted(a, b, mv):
    l1, l2 = a[1], b[1]
    return any((l1 + l2 + L) % 2 == 0 and abs(mv) <= L for L in range(abs(l1 - l2), l1 + l2 + 1))


def _permitted():
    out = []
    for a, b, c, d in product(ORBS, repeat=4):
        ma, mb = b[2] - a[2], d[2] - c[2]
        if ma + mb == 0 and _side_permitted(a, b, ma) and _side_permitted(c, d, mb):
            out.append((a, b, c, d))
    return out


def _gaunt_all_zero(a, b, c, d):
    tA = multipole_decomposition(Z_A, *a, Z_A, *b)
    tB = multipole_decomposition(Z_B, *c, Z_B, *d)
    return not any(MA + MB == 0 and sp.simplify(gA * gB) != 0
                   for LA, MA, gA, _r, _bb in tA for LB, MB, gB, _r2, _b2 in tB)


def _max_group_magnitude(expr, rval, dps=60):
    """Largest |coefficient| over the rate groups, evaluated numerically: a positive witness of
    nonvanishing, so 'decided nonzero' does not rest on sp.simplify failing to prove a zero."""
    groups: dict = {}
    for term in sp.Add.make_args(sp.expand(expr)):
        rate, coeff = sp.Integer(0), sp.Integer(1)
        for f in sp.Mul.make_args(term):
            if isinstance(f, sp.exp):
                arg = sp.expand(f.args[0])
                dd = -sp.diff(arg, R_s)
                rate += dd
                coeff *= sp.exp(sp.expand(arg + dd * R_s))
            else:
                coeff *= f
        k = sp.nsimplify(rate)
        groups[k] = groups.get(k, 0) + coeff
    return max(abs(sp.N(c.subs(R_s, rval), dps)) for c in groups.values())


def _decided_zero(expr, rval):
    groups: dict = {}
    for term in sp.Add.make_args(sp.expand(expr)):
        rate, coeff = sp.Integer(0), sp.Integer(1)
        for f in sp.Mul.make_args(term):
            if isinstance(f, sp.exp):
                arg = sp.expand(f.args[0])
                dd = -sp.diff(arg, R_s)
                rate += dd
                coeff *= sp.exp(sp.expand(arg + dd * R_s))
            else:
                coeff *= f
        k = sp.nsimplify(rate)
        groups[k] = groups.get(k, 0) + coeff
    return all(sp.simplify(c.subs(R_s, rval)) == 0 for c in groups.values())


def test_decider_detects_a_zero():
    """The decider must return True on an expression that is zero but not syntactically so."""
    e = (R_s + 1) * sp.exp(-2 * R_s) - R_s * sp.exp(-2 * R_s) - sp.exp(-2 * R_s)
    assert _decided_zero(e, R_CEN)
    assert not _decided_zero(sp.exp(-2 * R_s) - sp.exp(-3 * R_s), R_CEN)


@pytest.mark.slow
def test_paper58_aabb_block_all_195_decided_nonzero():
    permitted = _permitted()
    assert len(permitted) == 195
    assert len(set(permitted)) == 195
    gaunt, accidental, weak = [], [], []
    for a, b, c, d in permitted:
        if _gaunt_all_zero(a, b, c, d):
            gaunt.append((a, b, c, d))
            continue
        e = aabb_closed_form(Z_A, a, b, Z_B, c, d)
        if _decided_zero(e, R_CEN):
            accidental.append((a, b, c, d))
        elif _max_group_magnitude(e, R_CEN) < 1e-40:   # positive witness, not just "simplify failed"
            weak.append((a, b, c, d))
    assert not gaunt, f"Gaunt zeros the counting missed: {gaunt[:5]}"
    assert not accidental, f"accidental zeros: {accidental[:5]}"
    assert not weak, f"no rate group numerically nonzero at 60 digits: {weak[:5]}"
