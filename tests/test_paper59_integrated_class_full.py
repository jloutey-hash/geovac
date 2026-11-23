"""Paper 59, sec:scope, "The integrated value as a function of the bond angle" (record IC,
docs/predictions/2026-11-01_integrated_class.md, GO, with its Caps erratum and 2026-11-02 addendum): the widened
regression guard.  Written 2026-11-22 as a separate step (CLAUDE.md Sec. 9, guard-writing rule), after /qa paper_59
FULL #5 found that tests/test_paper59_integrated_class.py checks one component, one geometry, one prime, on a
stored sequence.  That file is left as it is; this one recomputes.

Claim guarded (paper): for each of the 31 constant components of (XY|XZ) the bond-angle operator is built from
exact Legendre coefficients mod a prime and first-order right factors are peeled; at both geometries six
components stop, after none or two such steps, at a piece of order 6 with no first-order right factor; the search
is complete there because every exponent at every singular factor is an integer and none lies outside F_p (the
erratum condition: a miss needs a factor of degree >= 2 with a non-integer exponent class, or exponents outside
F_p).

Instrument: verbatim copies in tests/paper59_intclass_support/ (sha256 after CRLF -> LF checked below).  The
(XY|XZ) coefficient engine is ao_exact.py, git blob 60432979 -- the blob the record names -- copied 2026-11-22;
it imports na_exact.py, which is the record's blob 4841b06f.  Nothing is imported from debug/, nothing is read
from debug/data, and no stored sequence is used: every component sequence is recomputed here.

Primes: NOT used by any record (IC's two, IN's two) or by the other Paper 59 class guards.  Both are = 1 mod 4 and
make zH^2 - zX^2 a square at both geometries (W1: -3/4, W2: 11/25), so every exponential rate the record found
in (XY|XZ) splits: 0, +-zH, +-sqrt(zH^2 - zX^2) and sqrt(zH^2 - zX^2) +- i zX (the last read off the record's
second-prime residuals, whose six irrational rates have sum of squares and products matching these).  At IC's
first prime -3 is a non-residue (25 W1 components flagged) and at both IC primes 11 is (25 W2 components
flagged).  The six scored components' residual rates are 0 and +-zH only, rational, so they split at every prime;
the split condition is asserted for the primes, and lam_unsplit == 0 is asserted per residual.

What is recomputed:
  * fast (unmarked): both geometries, the two ln components each (W1: (-231/50, ln 3/10), (-231/50, ln 5/2);
    W2: (-114/25, ln 1/5), (-114/25, ln 11/5)), at L = L_FAST on PRIME_FAST.  L_FAST is the smallest L tried
    that reproduces the record's operator-search table for these components exactly (R0 and (Q0, nullity) at
    R0..R0+3, as at L = 2000).  Measured 2026-11-22 on PRIME_FAST (one ln component per geometry, the other
    is checked by the test): L = 170 reproduces it; at L = 160 the order-6 operator is not found (R0 = 7), at
    L = 150 only order 8, at L <= 140 nothing.  The four E1 components cannot be in the fast tier: their table
    needs L >= 350 (at L = 280..345 the order-8 operator is not found and R0 = 9; at L <= 250 nothing is found),
    and the coefficient engine costs ~100-110 s to L = 360 for one geometry (~270 s to L = 600).
  * slow (@pytest.mark.slow): both geometries, all six components, at L = 600 on PRIME_SLOW.
  * cheap count, fast: the engine's split has exactly 31 constants at each geometry (the paper's "31 constant
    components").  NOT asserted: that exactly six of the 31 stop at order 6.  The other 25 have minimal
    operators of order 10-20 and degree up to 78 (record IC), which need L near 2000 and ~1.5 h per prime per
    geometry; this guard checks the six named components, not the complement.
Per component: operator_sets (the record's two operator sets A and B) -> pullback to w = |Y - Z| -> order-one
peel: component_verdict STUCK; both sets STUCK after the record's number of peeled steps (0 for ln, 2 for E1),
clean (no flag), residual order 6 (RESIDUAL_ORDER), reading 'other'; the erratum check (record IN's copy) passes
on both sets; independently of that check, every indicial exponent at every F_p-irreducible factor of the
residual's leading coefficient is an integer in F_p (nothing unaccounted), at least one factor of degree >= 2 is
examined (not vacuous); for the ln components every genuine (non-apparent) singular factor has degree one and
there are five (the addendum); the rates at infinity are exactly 0 (multiplicity 4) and +-zH, all in F_p.
STUCK excludes TRIANGULAR on its own: the bottom of a composition series of order-one factors is an order-one
right factor.
Controls: rho^L/(L+1) (a logarithm) through the same operator_sets -> pullback -> peel path is TRIANGULAR; the
central-binomial series P1 (an elliptic-type period, record IC's controls geometry) is STUCK at residual order 2
(through set A and through the record's controls route minimal_operator; set B is a left multiple there);
the erratum's planted conjugate-root control 4(c - w^2) y'' - 4 w y' + y is TRIANGULAR when c is a square mod p
and STUCK with the erratum check FAILING when c is not; the Euler operator w^2 y'' + w y' - c y (exponents outside
F_p) is STUCK with the check FAILING; the Legendre K-type operator (degree-2 factor, integer exponents) is STUCK
with the check PASSING (so the check is not fail-always).
Scope (record IC's caps): function-level class in the angle at fixed rational lengths and exponents, 1s functions,
two geometries, one prime per tier; Qbar-independence of the 31 constants and minimality of the operators assumed,
as in the record; the value at one geometry is not decided.
"""
from __future__ import annotations

import hashlib
import importlib.util
import sys
from fractions import Fraction
from functools import lru_cache
from pathlib import Path
from types import ModuleType
from typing import Any, Dict, List, Tuple

import flint
import pytest
from sympy import isprime, legendre_symbol

HERE = Path(__file__).parent
SUP = HERE / 'paper59_intclass_support'
# sha256 after CRLF -> LF (tests/paper59_intclass_support/README.md).
FROZEN = {'intclass_lib.py': '2a142e5b5667b432c7de4be885f5b6767daf3d209c86261076dc6ae5e4f641d4',
          'intclass_score.py': 'aaf700e482f53c0a204939c08e6e12c9786d544e48c77e176503f21e5add91ca',
          'na_modguess.py': '84691c87a4a280b6823438af574c0fff6af9bf3f7ba7b76d93f2bbe866847d7d',
          'na_modanalyze.py': 'de92dc3acdcc7082001e32b50ef44db8c3bd75d990f615603b5f97f6ea178005',
          'na_exact.py': '85fc39f18bfe9231f47925436b72258dca7afddc6f9619257d9fafc708004afb',
          'intclass_in_check.py': '50fb31871454014a1f2dee653985c778a8e276afbe478a66eecb6e2212fbf4c4',
          'ao_exact.py': '0ddd729801b2b207e9a63b72dfecc1f1cb4d9811cd200706a7ac44b80b334177'}

RECORD_PRIMES = {1073741789, 1073741833, 1073741717, 1073741689}      # IC's two, IN's two
OTHER_GUARD_PRIMES = {1073741857, 1073741909}                         # tests/test_paper59_na_class.py
PRIME_FAST, L_FAST = 1073742037, 170
PRIME_SLOW, L_SLOW = 1073742169, 600
RESIDUAL_ORDER = 6
NCONST = 31


def _load() -> Tuple[ModuleType, ModuleType, ModuleType, ModuleType]:
    sys.path.insert(0, str(SUP))
    # ao_exact does `from na_exact import ...` by bare name; another test may already have bound debug/na_exact.py
    # under that name (tests/test_paper63_four_centre_matched.py puts debug/ on sys.path).  Drop any copy that is not
    # the frozen one, so the engine binds the support copy; test_engine_uses_the_frozen_na_exact checks the result.
    stale = sys.modules.get('na_exact')
    if stale is not None and Path(stale.__file__).resolve().parent != SUP.resolve():
        del sys.modules['na_exact']
    try:
        mods = []
        for name in ('intclass_in_check', 'ao_exact'):
            spec = importlib.util.spec_from_file_location(f'p59icf_{name}', SUP / f'{name}.py')
            m = importlib.util.module_from_spec(spec)
            spec.loader.exec_module(m)
            mods.append(m)
    finally:
        sys.path.remove(str(SUP))
    C, X = mods
    return C, C.I, C.S, X


C, I, S, X = _load()

# The record's scored table (record IC disposition; identical on both IC primes and both cases):
# component key -> (R0, {R: (Q0, nullity)} for R0..R0+3, peeled steps).
LN_TABLE = (6, {6: (16, 1), 7: (12, 2), 8: (10, 1), 9: (10, 4)}, 0)
E1_TABLE = (8, {8: (30, 1), 9: (21, 2), 10: (18, 3), 11: (16, 2)}, 2)
EXPECT: Dict[str, Dict[str, Tuple[int, Dict[int, Tuple[int, int]], int]]] = {
    'W1': {"(Fraction(-231, 50), (('ln', Fraction(3, 10)),))": LN_TABLE,
           "(Fraction(-231, 50), (('ln', Fraction(5, 2)),))": LN_TABLE,
           "(Fraction(-22, 25), (('E1', Fraction(17, 4)),))": E1_TABLE,
           "(Fraction(-231, 50), (('E1', Fraction(3, 4)),))": E1_TABLE,
           "(Fraction(-231, 50), (('E1', Fraction(51, 100)),))": E1_TABLE,
           "(Fraction(22, 25), (('E1', Fraction(25, 4)),))": E1_TABLE},
    'W2': {"(Fraction(-114, 25), (('ln', Fraction(1, 5)),))": LN_TABLE,
           "(Fraction(-114, 25), (('ln', Fraction(11, 5)),))": LN_TABLE,
           "(Fraction(-114, 25), (('E1', Fraction(-11, 25)),))": E1_TABLE,
           "(Fraction(-114, 25), (('E1', Fraction(-8, 25)),))": E1_TABLE,
           "(Fraction(-18, 25), (('E1', Fraction(88, 25)),))": E1_TABLE,
           "(Fraction(18, 25), (('E1', Fraction(121, 25)),))": E1_TABLE}}
# The record's geometries (D1, D2, zX, zH), restated so the instrument's table is checked, not trusted.
GEOM = {'W1': ('1.7', '2.5', '1.4', '1.1'), 'W2': ('1.6', '2.2', '1.0', '1.2')}


def test_support_copies_are_the_frozen_instrument() -> None:
    """Wrong answer rejected: an instrument or engine edited after the record was scored."""
    for name, h in FROZEN.items():
        assert hashlib.sha256((SUP / name).read_bytes().replace(b'\r\n', b'\n')).hexdigest() == h, name


def test_engine_uses_the_frozen_na_exact() -> None:
    """Wrong answer rejected: the engine bound to some other na_exact than the frozen support copy (e.g. an edited
    debug/na_exact.py picked up through another test's sys.path), while the hash test still passes."""
    assert Path(sys.modules[X.Field.__module__].__file__).resolve().parent == SUP.resolve()


def test_instrument_geometries_are_the_records() -> None:
    """Wrong answer rejected: a swapped or edited geometry (the guard would test another integral)."""
    assert S.CASES == GEOM


def _is_square_mod(q: Fraction, p: int) -> bool:
    return legendre_symbol(q.numerator * q.denominator % p, p) == 1


@pytest.mark.parametrize('p', [PRIME_FAST, PRIME_SLOW])
def test_prime_class(p: int) -> None:
    """Wrong answers rejected: a prime already used by a record or another class guard (not an independent run);
    p = 3 mod 4 (i not in F_p: the rates sqrt(zH^2 - zX^2) +- i zX and the P6-type control do not split); a prime
    where zH^2 - zX^2 is a non-residue at either geometry (IC's first prime at W1, both IC primes at W2: 25
    components flagged there)."""
    assert isprime(p) and p % 4 == 1 and p not in RECORD_PRIMES | OTHER_GUARD_PRIMES
    for case, (_, _, zX, zH) in GEOM.items():
        assert _is_square_mod(Fraction(zH) ** 2 - Fraction(zX) ** 2, p), case


@lru_cache(maxsize=None)
def coefficients(case: str, p: int, L: int) -> Dict[str, List[int]]:
    D1s, D2s, zX, zH = S.CASES[case]
    Qs = X.coefficients(D1s, D2s, zX, zH, L, X.Field(p))
    keys = sorted(set(k for q in Qs for k in q), key=repr)
    return {repr(k): [int(q.get(k, flint.nmod(0, p))) for q in Qs] for k in keys}


def check_component(case: str, key: str, seq: List[int], p: int) -> None:
    D1s, D2s, _, zHs = S.CASES[case]
    D1, D2, zH = Fraction(D1s), Fraction(D2s), Fraction(zHs)
    R0, found, steps = EXPECT[case][key]
    ops = S.operator_sets(seq, p, 24)
    assert ops is not None, (case, key, 'no operator')
    assert ops['R0'] == R0 and ops['found'] == found, (case, key, ops['R0'], ops['found'])
    rA = C.analyse_full(ops['A'], D1, D2, p)
    rB = C.analyse_full(ops['B'], D1, D2, p)
    assert S.component_verdict(rA, rB) == 'STUCK', (case, key)
    for tag, r in (('A', rA), ('B', rB)):
        assert r['verdict'] == 'STUCK' and r['steps'] == steps, (case, key, tag, r['verdict'], r['steps'])
        res = r['residual']
        assert res['clean'] and res['flags'] == [], (case, key, tag, res['flags'])
        assert res['order'] == RESIDUAL_ORDER and res['type'] == 'other', (case, key, tag, res['order'], res['type'])
        assert r['erratum']['passed'] is True and r['erratum']['bad'] == [], (case, key, tag, r['erratum'])
    # independent of erratum_check: the search's blind spot is empty, and the check had something to look at
    a0 = I.to_fp((D1 ** 2 + D2 ** 2) / (2 * D1 * D2), p)
    a2 = I.to_fp(Fraction(-1) / (2 * D1 * D2), p)
    zp = I.to_fp(zH, p)
    for tag in ('A', 'B'):
        pk = I.peel(I.pullback_quadratic(ops[tag], a0, a2, p), p, verbose=False)
        assert pk['verdict'] == 'STUCK' and len(pk['residual']) - 1 == RESIDUAL_ORDER, (case, key, tag)
        pts = I.finite_points(pk['residual'], p)
        assert pts, (case, key, tag, 'no finite singular factor')
        for pt in pts:
            assert pt['unaccounted'] == 0 and pt['croots'], (case, key, tag, pt['fdeg'])
            assert all(k == 'int' for (k, v), m in pt['croots']), (case, key, tag, pt['croots'])
        assert max(pt['fdeg'] for pt in pts) >= 2, (case, key, tag, 'no factor of degree >= 2')
        if "'ln'" in key:
            genuine = [pt['fdeg'] for pt in pts if not pt['apparent_type']]
            assert genuine == [1] * 5, (case, key, tag, genuine)
        inf = pk['residual_diag']['inf']
        assert inf['rank_le_1'] and inf['lam_unsplit'] == 0, (case, key, tag, inf)
        assert sorted(inf['lam_roots']) == sorted([(0, 4), (zp, 1), ((-zp) % p, 1)]), (case, key, tag, inf)


def check_case(case: str, p: int, L: int, only_ln: bool) -> None:
    comps = coefficients(case, p, L)
    assert len(comps) == NCONST, (case, len(comps))
    keys = [k for k in EXPECT[case] if "'ln'" in k or not only_ln]
    assert set(keys) <= set(comps), (case, sorted(set(keys) - set(comps)))
    for key in keys:
        seq = comps[key]
        check_component(case, key, seq, p)


@pytest.mark.parametrize('case', ['W1', 'W2'])
def test_ln_components_stuck_at_order_six_fast(case: str) -> None:
    """Wrong answers rejected: a component that peels (TRIANGULAR) or peels a step the record did not; a flagged
    (unclean) STUCK; sets A and B disagreeing; a residual order other than 6; an operator-search table different
    from the record's (a different object); an erratum check that fails or finds anything; a non-integer or
    out-of-F_p exponent at any factor; a vacuous check (no factor of degree >= 2); a genuine singular factor of
    degree >= 2 in an ln component, or other than five genuine factors; rates at infinity other than 0 (x4),
    +-zH; a split with other than 31 constants, or without the record's named components."""
    check_case(case, PRIME_FAST, L_FAST, only_ln=True)


@pytest.mark.slow
@pytest.mark.parametrize('case', ['W1', 'W2'])
def test_six_components_stuck_at_order_six(case: str) -> None:
    """As the fast test, for all six of the record's components (the four E1 ones after two peeled steps), at
    L = 600 on a second new prime."""
    check_case(case, PRIME_SLOW, L_SLOW, only_ln=False)


def _pipeline(seq: List[int], D1: Fraction, D2: Fraction, p: int) -> Tuple[Dict[str, Any], Dict[str, Any]]:
    ops = S.operator_sets(seq, p, 24)
    assert ops is not None
    return C.analyse_full(ops['A'], D1, D2, p), C.analyse_full(ops['B'], D1, D2, p)


def test_pipeline_controls() -> None:
    """rho^L/(L+1) (a logarithm, triangular) at W1's geometry -> TRIANGULAR; the central-binomial series P1 (an
    elliptic-type period) at record IC's controls geometry (9/5, 13/5) -> STUCK at residual order 2.  Wrong answers
    rejected: a pipeline that calls everything STUCK, or everything TRIANGULAR."""
    p = PRIME_FAST
    D1, D2 = (Fraction(v) for v in S.CASES['W1'][:2])
    rho = D1 / D2
    rA, rB = _pipeline([I.to_fp(rho ** L / (L + 1), p) for L in range(300)], D1, D2, p)
    assert rA['verdict'] == 'TRIANGULAR' and S.component_verdict(rA, rB) == 'TRIANGULAR'
    D1, D2 = Fraction(9, 5), Fraction(13, 5)
    rho = D1 / D2
    seq, cb = [], Fraction(1)
    for L in range(300):
        seq.append(I.to_fp(rho ** L * cb, p))
        cb = cb * Fraction((2 * L + 1) * (2 * L + 2), (L + 1) ** 2 * 4)
    # Record IC ran its controls through minimal_operator (intclass_controls.py); through operator_sets, set B of
    # P1 is a left multiple (residual order 3, the Caps' spurious-multiplier case), so set A and the record's route
    # are checked, and B only for STUCK (a multiplier can add factors, never remove the elliptic one).
    rA, rB = _pipeline(seq, D1, D2, p)
    assert rA['verdict'] == 'STUCK' and rB['verdict'] == 'STUCK', (rA['verdict'], rB['verdict'])
    assert rA['residual']['order'] == 2 and rA['residual']['type'] == 'fuchsian-elliptic-type', rA['residual']
    m = I.minimal_operator(seq, p, 16, 30)
    assert m is not None
    r = C.analyse_full(m['c'], D1, D2, p)
    assert r['verdict'] == 'STUCK' and r['residual']['order'] == 2 and r['residual']['clean'], r.get('residual')


def _nmod(lst: List[List[int]], p: int) -> List[Any]:
    return [flint.nmod_poly([x % p for x in c], p) for c in lst]


def _peel_check(op: List[Any], p: int) -> Tuple[str, Any]:
    r = I.peel(op, p, verbose=False)
    return r['verdict'], (C.erratum_check(r['residual'], p)['passed'] if r['verdict'] == 'STUCK' else None)


def test_erratum_controls() -> None:
    """Record IC's planted conjugate-root control and record IN's erratum-check controls, at PRIME_FAST.  Wrong
    answers rejected: a search that misses the square-c peel; an erratum check that passes the non-square
    conjugate-root STUCK (the miss the erratum is about) or the Euler STUCK (exponents outside F_p); an erratum
    check that fails everything (Legendre K, a degree-2 factor with integer exponents, must pass)."""
    p = PRIME_FAST
    cn = next(c for c in range(2, 200) if legendre_symbol(c, p) == -1)
    cs = next(c for c in range(2, 200) if legendre_symbol(c, p) == 1 and int(c ** 0.5) ** 2 != c)
    cheb = lambda c: _nmod([[1], [0, -4], [4 * c, 0, -4]], p)          # 4(c - w^2) y'' - 4 w y' + y
    assert _peel_check(cheb(cn), p) == ('STUCK', False), cn
    assert _peel_check(cheb(cs), p)[0] == 'TRIANGULAR', cs
    euler = _nmod([[-cn], [0, 1], [0, 0, 1]], p)                        # w^2 y'' + w y' - c y
    assert _peel_check(euler, p) == ('STUCK', False)
    q4 = (-pow(4, p - 2, p)) % p
    legendre_k = _nmod([[q4], [0, -2], [cn, 0, -1]], p)                 # (c - w^2) y'' - 2 w y' - y/4
    assert _peel_check(legendre_k, p) == ('STUCK', True)


# Wall times (2026-11-22, one thread): fast tier 8 tests ~47 s (each ln test ~23 s, of which the coefficient engine
# to L = 170 is most); slow tier 2 tests ~610 s (W1 316 s, W2 292 s; the engine to L = 600 is ~270 s each).
# Fire-test record (python debug/qa/fire_test.py tests/test_paper59_integrated_class_full.py [--plant-in <file>]
# --plant "O=>N" -k <sel>), 2026-11-22, written and run as a separate step after the test passed:
#   (1) this file: seq = comps[key] => the logarithm rho^L/(L+1) (a triangular control) in place of every
#       component                                                           -k "fast and W1"       FIRED
#   (2) this file: RESIDUAL_ORDER = 6 => 5                                  -k "fast and W1"       FIRED
#   (3) this file: PRIME_FAST => 1073742053 (= 1 mod 4, -3 a non-residue: W1's rates sqrt(-3)/2... do not split)
#                                                                           -k prime_class         FIRED
#       the same plant under -k "fast and W1" stays GREEN, correctly: the six residuals' rates at infinity are 0,
#       +-zH, rational, so they split at every prime (this run covered the two ln components; for the four E1
#       components the record shows them clean STUCK at IC's first prime, where -3 is a non-residue, so their two
#       peeled steps do not depend on the split either); the split condition matters for the other 25 components,
#       which this guard does not recompute (record IC: they are the ones flagged at IC's first prime).
#   Separate guard review (2026-11-22): eight further plants, all FIRED; findings fixed by the PM: the bare-name
#       na_exact import is now forced to the frozen copy and checked (test_engine_uses_the_frozen_na_exact).
#   (4) ao_exact.py copy: one-character edit (a space before a colon)      -k frozen              FIRED
#   (4') ao_exact.py copy: pT = {n + L: ...} => {n + L + 1: ...} (a wrong term in the engine)
#                                                                           -k "fast and W1"       FIRED
#   (5) intclass_in_check.py copy: erratum check always passes (passed=not bad => passed=True)
#                                                                           -k erratum_controls    FIRED
#   (5') same, always fails (=> passed=False)                               -k "fast and W1"       FIRED
#   (5") same, clause (a) dropped (if nonint or pt['unaccounted'] > 0 => if nonint)
#                                                                           -k erratum_controls    FIRED
#   (6) intclass_lib.py copy: if sol is None: => if True: (peel never peels) -k pipeline_controls  FIRED
# Every plant was restored by fire_test.py; the hash test is green afterwards.
