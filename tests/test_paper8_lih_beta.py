"""Paper 8 thm:lih_beta: molecular Sturmian weights for LiH (R = 3.015 bohr, k = p0 = 3.168).
Paper 8 was archived 2026-12-02 (merged into Paper 60). This claim is carried in Paper 60's many-electron LiH paragraph (sec:manyelectron).

The table had no backing test until 2026-11-27, when record docs/predictions/2026-11-26_avery_lih_L1.md found
it computed on an unconverged grid (printed 1sigma 1.033 = the prolate solver's 4800-point, xi_max = 30 value)
and it was corrected to the converged values: 1sigma 1.020, 2sigma 1.941, 1pi 1.972.

Two routes: the sigma weights from the finite two-centre Coulomb-Sturmian basis (geovac.avery_molecular_
sturmian, ZA = 3, ZB = 1, N_b = 5), independent of the prolate separation and converged to 1e-5; the 1pi weight
from the prolate solver with a Richardson step over two grids (its radial-grid error is first order, measured in
the L1 record).  Rejects the old printed values (1.033, 1.950, 1.976) at the table's printed precision.
"""
import pytest

from geovac.avery_molecular_sturmian import MolecularSturmianH2
from geovac.molecular_sturmian import compute_molecular_sturmian_betas

R, K = 3.015, 3.168
TABLE = {"1sigma": 1.020, "2sigma": 1.941, "1pi": 1.972}
OLD = {"1sigma": 1.033, "2sigma": 1.950, "1pi": 1.976}


def test_h2plus_energy_by_the_coulomb_sturmian_route():
    """thm:lih_beta's H2+ check (E = -1.1026 Ha at R = 2 bohr; exact -1.10263): the isoenergetic condition
    beta_1sigma(k) = 1 solved in the finite two-centre Coulomb-Sturmian basis (N_b = 5), not the prolate solver that
    produced the printed value. Measured -1.1026288 (N_b 4/5/6: -1.1026136/-1.1026288/-1.1026327). Rejects the old
    printed -1.096 and any value off the exact one by more than 3e-5."""
    from scipy.optimize import brentq
    m = MolecularSturmianH2(2.0, 5, ZA=1.0, ZB=1.0)
    k = brentq(lambda k: m.beta_of(0, k) - 1.0, 1.0, 2.0, xtol=1e-12)
    e = -k * k / 2
    assert abs(e - (-1.1026342)) < 3e-5, e
    assert abs(e - (-1.1026)) < 5e-5, e


@pytest.fixture(scope="module")
def sigma_weights():
    m = MolecularSturmianH2(R, 5, ZA=3.0, ZB=1.0)
    return [m.beta_of(j, K) for j in range(3)]


def test_sigma_weights_match_table(sigma_weights):
    b1, b2, _ = sigma_weights
    assert abs(b1 - TABLE["1sigma"]) < 5e-4, b1   # measured 1.019754
    assert abs(b2 - TABLE["2sigma"]) < 5e-4, b2   # measured 1.941378


def test_old_printed_sigma_values_rejected(sigma_weights):
    b1, b2, _ = sigma_weights
    assert abs(b1 - OLD["1sigma"]) > 5e-3
    assert abs(b2 - OLD["2sigma"]) > 5e-3


def test_third_n2_sigma_below_and_n3_above(sigma_weights):
    """The table omits the third n = 2 orbital (3sigma, 1.990); the n = 3 claim is beta > 2.3."""
    assert abs(sigma_weights[2] - 1.990) < 5e-4, sigma_weights[2]
    m = MolecularSturmianH2(R, 5, ZA=3.0, ZB=1.0)
    assert m.beta_of(3, K) > 2.3   # lowest n = 3 orbital, measured 2.30926


@pytest.mark.slow
def test_pi_weight_richardson():
    vals = []
    for ng in (2400, 4800):
        ex = compute_molecular_sturmian_betas(3.0, 1.0, R, K, nmax=2, n_grid_radial=ng,
                                              xi_min_offset=1e-7, xi_max=20.0)
        vals.append(min(e for n, mm, a, b, e in ex if mm == 1))
    pi = 2 * vals[1] - vals[0]
    assert abs(pi - TABLE["1pi"]) < 1.5e-3, (vals, pi)   # converged 1.97175 (L1 follow-up, 19200-point pair)
    assert abs(pi - OLD["1pi"]) > 3e-3
