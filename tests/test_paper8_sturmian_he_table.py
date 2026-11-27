"""Paper 8 tab:sturmian_he (Multi-Electron Sturmian CI): He ground-state energies by standard FCI (optimised Z_eff),
Coulomb Sturmian CI (optimised common k) and generalized Sturmian CI (self-consistent), n_max = 2 and 3.

Corrected 2026-11-26: the Slater R^k behind the earlier values (geovac/sturmian_solver.py) counted the diagonal grid
point twice on a 500-point grid, 3-31 % high; found by tests/test_weave_second_routes.py. Written as a separate
guard step; protocol in debug/paper8_sturmian_he_table.py (no original driver survives).

Wrong answers rejected:
(1) the pre-fix integrals: the n_max = 2 standard FCI energy must not be the pre-fix -2.8092 (or the printed
    -2.8078); it must equal -2.8569 to 2e-4;
(2) an independent route: at fixed Z_eff = Z = 2 the standard FCI must agree with geovac/lattice_index's FCI with
    exact Slater integrals to 5e-4 (pre-fix it was 34 mHa off);
(3) the ranking the paper reports: at n_max = 2 generalized < Coulomb Sturmian < standard; at n_max = 3 (slow)
    Coulomb Sturmian < generalized < standard.
"""
import warnings

import numpy as np
import pytest

import geovac.sturmian_solver as ss

TABLE = {2: dict(standard=-2.8569, coulomb_sturmian=-2.8754, generalized=-2.8831),
         3: dict(standard=-2.8598, coulomb_sturmian=-2.8992, generalized=-2.8903)}


def _rows(n_max):
    std = ss.StandardFCI(Z=2, n_electrons=2, max_n=n_max).optimize_zeff()["energy"]
    cs = ss.SturmianCI(Z=2, n_electrons=2, max_n=n_max).optimize_k()["energy"]
    gs = ss.GeneralizedSturmianCI(Z=2, n_electrons=2, max_n=n_max).solve(E_trial=-2.85)["energy"]
    return dict(standard=float(std), coulomb_sturmian=float(cs), generalized=float(gs))


def test_fixed_zeff_matches_lattice_index_exact_slater():
    from geovac.lattice_index import LatticeIndex
    e_ss = ss.StandardFCI(Z=2, n_electrons=2, max_n=2).solve(Z_eff=2.0)["energy"]
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        li = LatticeIndex(n_electrons=2, max_n=2, nuclear_charge=2, vee_method="slater_full", h1_method="exact")
        r = li.compute_ground_state()
    e_li = float(np.ravel(r[0] if isinstance(r, tuple) else r)[0])
    assert abs(e_ss - e_li) < 5e-4, (e_ss, e_li)


def test_table_n_max_2():
    got = _rows(2)
    for k, v in TABLE[2].items():
        assert abs(got[k] - v) < 2e-4, (k, got[k], v)
    assert abs(got["standard"] - (-2.8092)) > 0.03 and abs(got["standard"] - (-2.8078)) > 0.03
    assert got["generalized"] < got["coulomb_sturmian"] < got["standard"]


@pytest.mark.slow
def test_table_n_max_3():
    got = _rows(3)
    for k, v in TABLE[3].items():
        assert abs(got[k] - v) < 2e-4, (k, got[k], v)
    assert got["coulomb_sturmian"] < got["generalized"] < got["standard"]
