"""Calling a geovac function must not change mpmath's global precision.

Companion to tests/test_mpmath_no_import_leak.py (which guards import time).
These functions used to run ``mpmath.mp.dps = prec`` as a bare statement, so
calling one silently changed the precision of unrelated code afterwards (and
the return value, an mpf, kept its high precision while every later
``str``/``mpmathify`` re-rounded it).  They now scope the precision with
``with mp.workdps(...)``.

Wrong answer rejected: ``mp.dps``/``mp.prec`` differ after the call.  Each case
sets a sentinel precision (23, unlike any default or ``prec`` used here), calls,
and requires it restored; the value must also carry the requested precision
(a mere no-op wrapper would not do that).
"""
from __future__ import annotations

import io

import mpmath
import pytest

SENTINEL = 23


@pytest.fixture(autouse=True)
def _restore():
    old = mpmath.mp.dps
    yield
    mpmath.mp.dps = old


def _cases():
    from geovac import central_fejer_compact_temporal as ct
    from geovac import central_fejer_su2 as cs
    from geovac import r25_l3_lipschitz_bound as r25
    from geovac.prolate_allelectron import eri_core_grid_diagnostic as eg
    from geovac.prolate_allelectron import pure_product_core_eri as pp
    # gate() imports the Route C LiH stack, whose import-time dps=60 is a
    # documented import leak (test_mpmath_no_import_leak.KNOWN_IMPORT_LEAKS);
    # import it here so only the function's own behaviour is measured.
    from geovac.prolate_allelectron import mixed_eri, analytic_fci  # noqa: F401
    return {
        'gamma_rate_circle': lambda: ct.gamma_rate_circle(2, 6.0, 30),
        'gamma_rate': lambda: cs.gamma_rate(2, prec=30),
        'T_n_via_sum_rule': lambda: cs.T_n_via_sum_rule(5, prec=40),
        'gamma_n_via_sum_rule': lambda: cs.gamma_n_via_sum_rule(5, prec=40),
        'doubling_estimator': lambda: cs.doubling_estimator(3, prec=40),
        'lipschitz_norm_inf_y3': lambda: r25.lipschitz_norm_inf_y3(2, 1, 0, prec=20),
        'lipschitz_norm_inf_test_function': lambda: r25.lipschitz_norm_inf_test_function(
            r25.default_test_panel(2)[0], prec=20),
        'eri_core_grid_diagnostic.run': lambda: eg.run(12, 10.0, io.StringIO()),
        'pure_product_core_eri.gate': lambda: pp.gate(),
        'pure_product_core_eri.run_cc': lambda: pp.run_cc(sizes=(4,), Rs=(3.0,)),
    }


CASE_NAMES = ['gamma_rate_circle', 'gamma_rate', 'T_n_via_sum_rule',
              'gamma_n_via_sum_rule', 'doubling_estimator',
              'lipschitz_norm_inf_y3', 'lipschitz_norm_inf_test_function',
              'eri_core_grid_diagnostic.run', 'pure_product_core_eri.gate',
              'pure_product_core_eri.run_cc']


@pytest.mark.parametrize('name', CASE_NAMES)
def test_function_restores_mpmath_precision(name, capsys):
    call = _cases()[name]
    mpmath.mp.dps = SENTINEL
    prec_before = mpmath.mp.prec
    call()
    assert mpmath.mp.dps == SENTINEL, f'{name} leaked mp.dps -> {mpmath.mp.dps}'
    assert mpmath.mp.prec == prec_before, f'{name} leaked mp.prec'


def test_requested_precision_is_actually_used():
    """A scoped result still carries the requested precision (not a no-op)."""
    from geovac import central_fejer_su2 as cs
    mpmath.mp.dps = 15
    hi = cs.T_n_via_sum_rule(5, prec=60)
    lo = cs.T_n_via_sum_rule(5, prec=15)
    assert mpmath.mp.dps == 15
    assert hi._mpf_ != lo._mpf_
    with mpmath.workdps(60):
        assert abs(hi - lo) > mpmath.mpf(10) ** -30  # hi has digits lo lacks
