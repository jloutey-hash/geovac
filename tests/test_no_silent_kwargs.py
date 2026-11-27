"""No accepted-but-silently-ignored keyword arguments (audit 2026-11-27).

Each function below once accepted a keyword argument and dropped it on the
floor, so a caller asking for a non-default value got the default physics
with no signal.  (The motivating case, rho_collapse_cache dropping Z_A_func,
is guarded separately by tests/test_z_eff_injection.py.)  For every repaired
function a non-default value must now either CHANGE the result (honoured) or
RAISE / WARN (rejected).

What wrong answer each test rejects: the silent drop itself -- the result
with the kwarg set is identical to the result without it, and nothing is
raised or warned.
"""
from __future__ import annotations

import warnings

import numpy as np
import pytest

# A hand-set PK barrier in the {'C_core','beta_core','atom'} format of
# AbInitioPK.pk_dict.  Values are arbitrary (the tests compare with vs
# without, not against a reference).
PK = [{'C_core': 6.0, 'beta_core': 7.0, 'atom': 'A'}]


# ---------------------------------------------------------------------------
# composed_qubit legacy builders: pk_in_hamiltonian (no-op 2026-06-05..11-27)
# ---------------------------------------------------------------------------

@pytest.mark.parametrize('name', ['build_composed_lih', 'build_composed_beh2',
                                  'build_composed_h2o'])
def test_legacy_builder_honours_pk_in_hamiltonian(name):
    from geovac import composed_qubit as cq
    build = getattr(cq, name)
    with warnings.catch_warnings():
        warnings.simplefilter('ignore', DeprecationWarning)
        on = build(verbose=False, pk_in_hamiltonian=True)
        off = build(verbose=False, pk_in_hamiltonian=False)
        nopk = build(verbose=False, include_pk=False)
    # Honoured: PK leaves h1 ...
    assert not np.array_equal(on['h1'], off['h1'])
    # ... and exactly the PK matrix leaves it.
    assert np.abs(off['h1_pk']).max() > 1e-3
    np.testing.assert_allclose(on['h1'] - off['h1'], off['h1_pk'],
                               rtol=0, atol=1e-14)
    np.testing.assert_array_equal(off['h1'], nopk['h1'])
    assert off['pk_in_hamiltonian'] is False
    # The qubit operator follows h1 (the 'elec' benchmark rows differ).
    lam = lambda r: sum(abs(c) for k, c in r['qubit_op'].terms.items() if k)
    assert abs(lam(on) - lam(off)) > 1e-3


# ---------------------------------------------------------------------------
# level4_multichannel: pk_potentials on branches without a PK term
# ---------------------------------------------------------------------------

_L4 = dict(R=1.5, Z_A=2.0, Z_B=1.0, l_max=0, n_alpha=30, n_Re=80,
           verbose=False)


@pytest.mark.parametrize('extra', [dict(n_coupled=2),
                                   dict(n_coupled=-1, radial_method='fd')])
def test_level4_rejects_pk_where_unsupported(extra):
    from geovac.level4_multichannel import solve_level4_h2_multichannel
    with pytest.raises(NotImplementedError, match='pk_potentials'):
        solve_level4_h2_multichannel(pk_potentials=PK, **_L4, **extra)


def test_level4_adiabatic_honours_pk():
    from geovac.level4_multichannel import solve_level4_h2_multichannel
    e0 = solve_level4_h2_multichannel(**_L4)['E_elec']
    e1 = solve_level4_h2_multichannel(pk_potentials=PK, **_L4)['E_elec']
    assert e1 - e0 > 1e-4  # a repulsive barrier raises the energy


def test_coupled_channel_spectral_passes_pk_to_reference_solves(monkeypatch):
    import geovac.level4_multichannel as l4
    seen = []
    orig = l4.solve_angular_multichannel

    def spy(*a, **k):
        seen.append(k.get('pk_potentials'))
        return orig(*a, **k)

    monkeypatch.setattr(l4, 'solve_angular_multichannel', spy)
    R_e = np.linspace(0.5, 6.0, 8)
    l4.solve_coupled_channel_radial_spectral(
        1.5, R_e, l_max=0, n_alpha=20, n_coupled=1, Z_A=2.0, Z_B=1.0,
        pk_potentials=PK, n_basis=6,
    )
    assert seen and all(p is PK for p in seen), seen


# ---------------------------------------------------------------------------
# inter_fiber_coupling: numerical density / overlap were PK-blind
# ---------------------------------------------------------------------------

@pytest.fixture(scope='module')
def l4_with_pk():
    from geovac.level4_multichannel import solve_level4_h2_multichannel
    kw = dict(_L4)
    kw['l_max'] = 1
    return solve_level4_h2_multichannel(pk_potentials=PK, **kw)


def test_overlap_diagnostic_honours_pk(l4_with_pk):
    from geovac.inter_fiber_coupling import compute_overlap_diagnostic
    kw = dict(R=1.5, Z_A=2.0, Z_B=1.0, l_max=1, n_alpha=30,
              level4_result=l4_with_pk, n_sample_Re=5)
    s_pk = compute_overlap_diagnostic(pk_potentials=PK, **kw)['S_avg']
    s_no = compute_overlap_diagnostic(pk_potentials=None, **kw)['S_avg']
    assert abs(s_pk - s_no) > 1e-4


def test_origin_density_honours_pk(l4_with_pk):
    from geovac.inter_fiber_coupling import extract_origin_density
    args = (l4_with_pk, 1.5, 2.0, 1.0, 1, 30)
    _, p_pk = extract_origin_density(*args, pk_potentials=PK, n_sample_Re=5)
    _, p_no = extract_origin_density(*args, pk_potentials=None, n_sample_Re=5)
    assert np.abs(p_pk - p_no).max() > 1e-6


# ---------------------------------------------------------------------------
# Rejected kwargs: raise or warn instead of a silent drop
# ---------------------------------------------------------------------------

def test_cusp_factor_solve_rejects_pk():
    from geovac.cusp_factor import CuspFactorSolver
    s = CuspFactorSolver(l_max=0, n_basis=3, n_quad=20)
    with pytest.raises(NotImplementedError):
        s.solve(0.5, 1.5, pk_potentials=PK)
    with pytest.raises(NotImplementedError):
        s.solve(0.5, 1.5, core_potentials=PK)


def test_4e_s4_honours_s4_projection():
    from geovac.n_electron_solver import solve_angular_4e_multichannel
    kw = dict(n_grid=5, l_max=1, symmetry='s4')
    on, _ = solve_angular_4e_multichannel(0.3, 0.4, 2.0, s4_projection=True, **kw)
    off, _ = solve_angular_4e_multichannel(0.3, 0.4, 2.0, s4_projection=False, **kw)
    assert abs(on[0] - off[0]) > 1e-8


def test_4e_parity_rejects_unknown_parity():
    from geovac.n_electron_solver import solve_angular_4e_parity
    with pytest.raises(ValueError, match='parity'):
        solve_angular_4e_parity(0.3, 0.4, 2.0, n_grid=4, parity='even_12_34')


def test_downfold_rejects_core_shift():
    from geovac.downfolding import build_downfolded_hamiltonian
    rng = np.random.default_rng(1)
    args = (np.eye(2), np.eye(3), rng.normal(size=(2,) * 4),
            rng.normal(size=(3,) * 4), rng.normal(size=(2, 3, 2, 3)), 2)
    with pytest.raises(NotImplementedError, match='E_core_shift'):
        build_downfolded_hamiltonian(*args, E_core_shift=-7.28)


def test_wilson_character_expansion_rejects_R_max():
    from geovac import su2_wilson_gauge as sw
    with pytest.raises(NotImplementedError, match='R_max'):
        sw.partition_function_character_expansion([], 1.0, R_max=6)
    with pytest.raises(NotImplementedError, match='R_max'):
        sw.expectation_wilson_loop([], [], 1.0, R_max=6)


def test_cusp_h2_pes_warns_on_V_NN():
    from geovac.cusp_correction import cusp_correction_h2_pes
    R = np.array([1.0, 1.4, 2.0, 9.0])
    E = np.array([-1.1, -1.17, -1.13, -1.0])
    with pytest.warns(UserWarning, match='V_NN'):
        cusp_correction_h2_pes(R, E, l_max=1, V_NN=1.0 / R)
