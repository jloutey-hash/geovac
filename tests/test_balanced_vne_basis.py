"""Regression guard: balanced-coupled cross-centre V_ne basis, geometry generators.

Backs three fixes (2026-11-27) in geovac/shibuya_wulfman.py and
geovac/balanced_coupled.py:

1. The direction path of the cross-centre V_ne / screened V_ne / PK barrier is
   returned in REAL spherical harmonics, while the ERIs are in the complex-m
   basis.  ``real_sh_matrix_to_complex`` (V_c = U^T V_r U*) converts it, and
   the rotation phase is exp(+i m phi).
   Physical invariant: a one-centre 2e problem (Z=2) with a point charge at
   fixed distance has a ground-state energy that cannot depend on the
   DIRECTION of the point charge.  Frozen reference energies below come from
   a direction scan with spread < 5e-15; the unconverted (bug) path is off by
   0.6-1.8 mHa and direction-dependent.
2. ``_c3v_pyramid``: H-X-H angle must be the intended one (93.30 / 91.80 deg
   for PH3 / AsH3; the half-angle rule gave 78.06 / 76.91).
3. build_balanced_hamiltonian honours the R passed in for AsH3, H2Se, H2O.
"""
from __future__ import annotations

import numpy as np
import pytest

import geovac.balanced_coupled as bc
import geovac.shibuya_wulfman as sw
from geovac.composed_qubit import _build_eri_block, _compute_rk_integrals_block

Z, ZB, R_PT = 2.0, 1.0, 1.8

# Frozen direction-independent energies (one-centre He-like, point charge 1
# at R=1.8), measured 2026-11-27 over the five directions below.
E_REF = {2: -3.946311289658, 3: -3.962169841052}

_DIRS = {
    "+z": (0.0, 0.0, 1.0),
    "-z": (0.0, 0.0, -1.0),
    "th1_ph0": (np.sin(1.0), 0.0, np.cos(1.0)),
    "th1_ph0.7": (np.sin(1.0) * np.cos(0.7), np.sin(1.0) * np.sin(0.7), np.cos(1.0)),
    "th2.2_ph-2.4": (np.sin(2.2) * np.cos(-2.4), np.sin(2.2) * np.sin(-2.4), np.cos(2.2)),
}


def _states(nmax):
    return [(n, l, m) for n in range(1, nmax + 1) for l in range(n)
            for m in range(-l, l + 1)]


_CACHE: dict = {}


def _eri_c(nmax):
    if nmax not in _CACHE:
        st = _states(nmax)
        M = len(st)
        rk = _compute_rk_integrals_block(Z, st)
        eri = np.zeros((M,) * 4)
        for k, v in _build_eri_block(Z, st, rk).items():
            eri[k] = v
        _CACHE[nmax] = (st, eri)
    return _CACHE[nmax]


def _vc_production(nmax, d):
    """Exactly the balanced_coupled chain: direction V_ne -> complex basis."""
    st, _ = _eri_c(nmax)
    Vr = sw.compute_cross_center_vne(Z, st, ZB, R_PT, L_max=2 * (nmax - 1), direction=d)
    return bc.real_sh_matrix_to_complex(Vr, st)


def _singlet_energy(h1, eri, M):
    I = np.eye(M)
    H = np.kron(h1, I) + np.kron(I, h1) + eri.reshape(M * M, M * M).astype(complex)
    P = np.zeros((M * M, M * (M + 1) // 2))
    c = 0
    for a in range(M):
        for b in range(a, M):
            P[a * M + b, c] += 1
            P[b * M + a, c] += 1
            P[:, c] /= np.linalg.norm(P[:, c])
            c += 1
    return np.linalg.eigvalsh(P.T @ (0.5 * (H + H.conj().T)) @ P)[0]


def _energies(nmax):
    st, eri = _eri_c(nmax)
    h0 = np.diag([-Z ** 2 / (2 * n ** 2) for (n, l, m) in st]).astype(complex)
    M = len(st)
    return [_singlet_energy(h0 + _vc_production(nmax, d), eri, M) for d in _DIRS.values()]


# --------------------------------------------------------------- (a) invariance
@pytest.mark.parametrize("nmax", [2, 3])
def test_vne_direction_invariant_energy(nmax):
    es = np.array(_energies(nmax))
    assert es.max() - es.min() < 1e-10, es
    np.testing.assert_allclose(es, E_REF[nmax], atol=1e-9)


# ------------------------------------------------- (a2) nucleus DIRECTION
def test_vne_p_block_points_at_the_nucleus():
    """The energy test is blind to a mirrored nucleus (y -> -y), so pin the
    direction: in real harmonics (p_y, p_z, p_x) the 2p block of V must be
    a*I + b*n n^T with n the intended direction, (a, b) read off the +z build."""
    st, _ = _eri_c(2)
    idx = [k for k, (n, l, m) in enumerate(st) if n == 2 and l == 1]

    def block(d):
        Vr = sw.compute_cross_center_vne(Z, st, ZB, R_PT, L_max=2, direction=d)
        B = Vr[np.ix_(idx, idx)]          # order m=-1,0,1 = y, z, x
        return B[np.ix_([2, 0, 1], [2, 0, 1])]   # -> x, y, z

    Bz = block(_DIRS["+z"])
    a, b = Bz[0, 0], Bz[2, 2] - Bz[0, 0]
    assert abs(b) > 1e-3
    for key in ("th1_ph0", "th1_ph0.7", "th2.2_ph-2.4"):
        n = np.array(_DIRS[key])
        np.testing.assert_allclose(block(_DIRS[key]), a * np.eye(3) + b * np.outer(n, n),
                                   atol=1e-9, err_msg=key)


# ------------------------------------------------------------- (b) conversion
def test_conversion_hermitian_and_m_diagonal_identity():
    st, _ = _eri_c(3)
    for d in list(_DIRS.values()):
        Vc = _vc_production(3, d)
        assert np.abs(Vc - Vc.conj().T).max() < 1e-12
    # off-plane direction must really be complex (guards a no-op conversion)
    assert np.abs(_vc_production(3, _DIRS["th1_ph0.7"]).imag).max() > 1e-3
    # m-diagonal, V(m)=V(-m) input comes back unchanged
    Vz = sw.compute_cross_center_vne(Z, st, ZB, R_PT, L_max=4, direction=_DIRS["+z"])
    np.testing.assert_allclose(bc.real_sh_matrix_to_complex(Vz, st), Vz, atol=1e-13)


def test_conversion_is_utu_conj():
    """Explicit form V_c = U^T V_r U* on a random Hermitian matrix."""
    st = _states(3)
    rng = np.random.default_rng(0)
    A = rng.normal(size=(len(st), len(st)))
    A = A + A.T
    U = np.zeros((len(st), len(st)), complex)
    i = 0
    while i < len(st):
        d = 2 * st[i][1] + 1
        U[i:i + d, i:i + d] = sw._real_from_complex_sh_unitary(st[i][1])
        i += d
    np.testing.assert_allclose(sw.real_sh_matrix_to_complex(A, st), U.T @ A @ U.conj(),
                               atol=1e-13)


# ---------------------------------------------------------------- (c) angles
def _hxh_angles(nuc):
    X = np.array(nuc[0]['position'])
    Hs = [np.array(n['position']) - X for n in nuc[1:]]
    out = []
    for i in range(len(Hs)):
        for j in range(i + 1, len(Hs)):
            c = Hs[i] @ Hs[j] / (np.linalg.norm(Hs[i]) * np.linalg.norm(Hs[j]))
            out.append(np.degrees(np.arccos(c)))
    return out


_TET = np.degrees(np.arccos(-1.0 / 3.0))


@pytest.mark.parametrize("name,gen,args,want", [
    ("PH3", bc._get_nuclei_for_ph3, (), 93.3),
    ("AsH3", bc._get_nuclei_for_ash3, (), 91.8),
    ("H2O", bc._get_nuclei_for_h2o, (), 104.5),
    ("H2S", bc._get_nuclei_for_h2s, (), 92.1),
    ("H2Se", bc._get_nuclei_for_h2se, (), 90.6),
    ("SiH4", bc._get_nuclei_for_sih4, (2.8,), _TET),
    ("GeH4", bc._get_nuclei_for_geh4, (2.9,), _TET),
])
def test_hxh_angle(name, gen, args, want):
    ang = _hxh_angles(gen(*args))
    np.testing.assert_allclose(ang, want, atol=1e-6, err_msg=name)


def test_pyramid_bond_length_and_three_equal_bonds():
    nuc = bc._get_nuclei_for_ph3(2.683, 93.3)
    for n in nuc[1:]:
        assert abs(np.linalg.norm(n['position']) - 2.683) < 1e-12


# ----------------------------------------------------------- (d) R honoured
class _Stop(Exception):
    pass


@pytest.mark.parametrize("fac,Rtest,nH", [
    ("ash3_spec", 3.3, 3), ("h2se_spec", 3.1, 2), ("h2o_spec", 2.2, 2),
])
def test_builder_honours_passed_R(monkeypatch, fac, Rtest, nH):
    import geovac.molecular_spec as ms
    spec = getattr(ms, fac)(max_n=1)
    seen = {}

    def spy(spec_, nuclei):
        seen['nuc'] = nuclei
        raise _Stop

    monkeypatch.setattr(bc, '_get_sub_block_positions', spy)
    with pytest.raises(_Stop):
        bc.build_balanced_hamiltonian(spec, R=Rtest)
    nuc = seen['nuc']
    assert len(nuc) == nH + 1
    for n in nuc[1:]:
        assert abs(np.linalg.norm(np.array(n['position']) - np.array(nuc[0]['position']))
                   - Rtest) < 1e-12


# ----------------------------------------- (e) the builder itself converts
def test_builder_routes_vne_through_conversion(monkeypatch):
    import geovac.molecular_spec as ms
    calls = []
    orig = bc.real_sh_matrix_to_complex

    def spy(m, st):
        calls.append(1)
        return orig(m, st)

    monkeypatch.setattr(bc, 'real_sh_matrix_to_complex', spy)
    bc.build_balanced_hamiltonian(ms.ph3_spec(max_n=1), R=2.683)
    assert calls, "builder never converted the cross-centre V_ne"


@pytest.mark.slow
def test_builder_h1_complex_hermitian_off_plane():
    """PH3 is non-planar: cross-centre h1 must be complex and Hermitian."""
    import geovac.molecular_spec as ms
    res = bc.build_balanced_hamiltonian(ms.ph3_spec(max_n=2), R=2.683)
    h = res['h1_cross_vne']
    assert np.iscomplexobj(h) and np.abs(h.imag).max() > 1e-4
    assert np.abs(h - h.conj().T).max() < 1e-10
