"""Paper 59 sec:reduction: N(D) carries a D ln D term at D = 0 [MEASURED].

Claim (paper, after the subordination identity): "N(D) is non-analytic in D at D = 0: it carries a D ln D term".

Object: L(D) = sqrt(c1) N(D) = int_1^inf e^{-Dx} dx / sqrt((x^2-1)(rho x^2 + 1 - rho))  (eq:laplace), with
L(0) = K(1-rho) in the parameter convention (the paper's D = 0 value).

Route (independent of the paper's operator and exponents): direct quadrature of eq:laplace at small D. If
L(D) = K(1-rho) + a D ln D + b D + O(D^2 ln D), then g(D) = (L(D) - K(1-rho))/D satisfies
g(D1) - g(D2) = a ln(D1/D2) + O(D ln D). The large-x tail of the integrand, 1/(sqrt(rho) x^2), predicts a = 1/sqrt(rho);
the test measures the slope at two pairs of D and asserts it is that value, nonzero.

Wrong answers this rejects: an analytic N at D = 0 (slope 0); a wrong coefficient (e.g. sqrt(rho) or 1); the wrong
D = 0 value (K(rho) in place of K(1-rho), which makes g blow up like 1/D).
"""
from __future__ import annotations

import mpmath as mp
import pytest

RHOS = ('0.2', '0.63')
DS = ('1e-4', '1e-6', '1e-8')


def _L(D: mp.mpf, rho: mp.mpf) -> mp.mpf:
    f = lambda x: mp.exp(-D * x) / mp.sqrt((x * x - 1) * (rho * x * x + 1 - rho))
    pts = [mp.mpf(1), mp.mpf(2), mp.mpf(10)] + [mp.mpf(10) ** k for k in range(2, 12)] + [mp.inf]
    return mp.quad(f, pts)


def _g(D: mp.mpf, rho: mp.mpf) -> mp.mpf:
    return (_L(D, rho) - mp.ellipk(1 - rho)) / D


@pytest.mark.parametrize('rho_s', RHOS)
def test_N_carries_D_log_D_with_coefficient_one_over_sqrt_rho(rho_s: str) -> None:
    with mp.workdps(30):
        rho = mp.mpf(rho_s)
        a_pred = 1 / mp.sqrt(rho)
        g = [_g(mp.mpf(d), rho) for d in DS]
        slopes = [(g[i] - g[i + 1]) / mp.log(mp.mpf(DS[i]) / mp.mpf(DS[i + 1])) for i in range(2)]
        for s in slopes:
            assert abs(s / a_pred - 1) < 1e-2, (rho_s, mp.nstr(s, 8), mp.nstr(a_pred, 8))
        # the slope converges toward the predicted coefficient as D -> 0
        assert abs(slopes[1] - a_pred) < abs(slopes[0] - a_pred) + mp.mpf('1e-12')


def test_D0_value_is_K_of_one_minus_rho() -> None:
    with mp.workdps(30):
        rho = mp.mpf('0.2')
        f = lambda x: 1 / mp.sqrt((x * x - 1) * (rho * x * x + 1 - rho))
        L0 = mp.quad(f, [1, 2, 10, 100, mp.inf])
        assert abs(L0 - mp.ellipk(1 - rho)) < mp.mpf('1e-15')   # quadrature of the x = 1 square-root endpoint: ~1e-17
        assert abs(L0 - mp.ellipk(rho)) > mp.mpf('0.1')   # the other convention is far off


# FIRE-TEST PLANTS (python debug/qa/fire_test.py tests/test_paper59_dlnd.py --plant "OLD=>NEW" -k <sel>)
#   coefficient sqrt(rho) in place of 1/sqrt(rho)     a_pred = 1 / mp.sqrt(rho)=>a_pred = mp.sqrt(rho)
#   wrong D = 0 value                                  mp.ellipk(1 - rho)) / D=>mp.ellipk(rho)) / D
