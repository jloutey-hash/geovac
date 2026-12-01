"""Paper 62, Sec. hf (Table tab:hf): regression guard for the second molecule, hydrogen fluoride.

Record: docs/predictions/2026-10-31_hf_slater_second_molecule.md (HS, GO).  Written as a separate step after the
result was homed (CLAUDE.md Sec. 9, guard-writing rule) and fire-tested against the wrong answers named below.

Recomputed here: the free F atom's radial average-of-configuration HF energy at the stored primitives, and that they
are a stationary minimum (fast); cc-pVDZ (as published and with its polarization re-optimized on HF) and
aug-cc-pVDZ on HF, end to end: RHF, fc-CCSD(T), and the fc Jordan-Wigner cost (slow, about 3 min).

ORBITAL CONVENTION (record SA, docs/predictions/2026-12-01_hf_symmetry_adapted_counts.md). HF has exactly
degenerate pi/delta pairs; canonical RHF returns an arbitrary rotation inside each pair (it moved with the BLAS
thread count), and the Pauli count and 1-norm move with it. Every count and 1-norm here is in C2v-symmetry-adapted
orbitals: inside each degenerate block the orbitals are rotated to eigenvectors of sigma_xz, which is diagonal in
the AO basis (every AO is an axis-centred Cartesian or real-spherical function of definite y-parity).
test_symmetry_adapted_count_ignores_the_degenerate_rotation scrambles each block by a random rotation first and
asserts the same count and 1-norm, the failure the canonical guards could not see.
Read, not recomputed: the Slater DZP energies AND its symmetry-adapted count and 1-norm (record SA computed them
once, 7 min), cc-pVDZ+TZpol and cc-pVTZ (energies, counts, 1-norms),
as the registered literals (registry `p62_hf_*`, C21-pinned to the paper).  Basis files and fitted exponents are
stored beside this test (tests/data/paper62_hf_*), so nothing is read from debug/.
"""
import importlib.util
import json
import os

import numpy as np
import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
_spec = importlib.util.spec_from_file_location('water_ccsd_for_p62_hf', os.path.join(HERE, 'test_water_ccsd.py'))
w = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(w)

DATA = json.load(open(os.path.join(HERE, 'data', 'paper62_hf_2026_10_31.json')))
DZ = os.path.join(HERE, 'data', 'paper62_hf_cc_pvdz_H_F_2026_10_31.json')
AUG = os.path.join(HERE, 'data', 'paper62_hf_aug_cc_pvdz_H_F_2026_10_31.json')
S_N = (1, 1, 2, 2)
NUC = [(np.zeros(3), 9.0), (np.array([0.0, 0.0, DATA['R_HF']]), 1.0)]

# READ (registered literals; measured in their own runs)
DZP_FC, DZP_RHF, DZP_LAMBDA = -100.287713, -100.060707, 426.4   # lambda: record SA, symmetry-adapted
TZPOL_FC, CCPVTZ_FC = -100.255091, -100.338356
# RECOMPUTED here and asserted
CCPVDZ_FC, CCPVDZ_RHF, CCPVDZ_LAMBDA = -100.228146, -100.019419, 422.1
POLOPT_FC, POLOPT_RHF, POLOPT_LAMBDA = -100.228217, -100.019359, 425.2   # lambda: record SA
AUG_FC, AUG_LAMBDA = -100.263583, 1134.4
PAULI_19, PAULI_AUG = 37391, 328394          # symmetry-adapted (record SA); canonical 63535 / 591674 retired

_CACHE = {}


def basis_with_pol(path, d_exp, p_exp):
    data = json.load(open(path))
    for Z, val, am in (('9', d_exp, 2), ('1', p_exp, 1)):
        for sh in data['elements'][Z]['electron_shells']:
            if sh['angular_momentum'][0] == am and len(sh['exponents']) == 1:
                sh['exponents'] = [str(val)]
    tmp = os.path.join(HERE, 'data', '_paper62_hf_polopt_tmp.json')
    json.dump(data, open(tmp, 'w'))
    try:
        return w.gaussian_basis(tmp, NUC)
    finally:
        os.remove(tmp)


def y_parity(fns, T):
    """+1/-1 per AO column under y -> -y; asserts each column is pure and every centre lies in the xz plane."""
    par = []
    for j in range(T.shape[1]):
        ps = {(-1) ** fns[i].lmn[1] for i in np.nonzero(np.abs(T[:, j]) > 1e-14)[0]}
        assert len(ps) == 1, j
        par.append(ps.pop())
    assert all(abs(f.center[1]) < 1e-12 for f in fns)
    return np.array(par, dtype=float)


def degenerate_blocks(eps, tol=1e-6):
    out, i = [], 0
    while i < len(eps):
        j = i + 1
        while j < len(eps) and abs(eps[j] - eps[i]) < tol:
            j += 1
        if j - i > 1:
            out.append((i, j))
        i = j
    return out


def symmetry_adapt(C, eps, S, par):
    C = C.copy()
    for i, j in degenerate_blocks(eps):
        Cb = C[:, i:j]
        M = Cb.T @ S @ (par[:, None] * Cb)
        C[:, i:j] = Cb @ np.linalg.eigh(0.5 * (M + M.T))[1]
    return C


def jw_cost(S, h, g, C, eps, par, enuc):
    Cs = symmetry_adapt(C, eps, S, par)
    hm = Cs.T @ h @ Cs
    gm = np.einsum('pqrs,pa,qb,rc,sd->abcd', g, Cs, Cs, Cs, Cs, optimize=True)
    hh, gg, ecore = w.freeze_core(hm, gm, 1)
    st = w.jw_pauli_stats(hh, gg, enuc + ecore)
    return int(st['n_pauli']), float(st['one_norm']), 2 * hh.shape[0]


def run(name):
    if name in _CACHE:
        return _CACHE[name]
    if name == 'polopt':
        fns, T = basis_with_pol(DZ, *DATA['F_gto_pol'])
    else:
        fns, T = w.gaussian_basis({'ccpvdz': DZ, 'aug': AUG}[name], NUC)
    S, h, g = w.ao_integrals(fns, NUC, T)
    enuc = w.vnn(NUC)
    r = w.run(S, h, g, 10, enuc, frozen_core=1)
    _, eps, C = w.rhf(S, h, g, 10, enuc)
    n_pauli, one_norm, qubits = jw_cost(S, h, g, C, eps, y_parity(fns, T), enuc)
    out = {'nbf': T.shape[1], 'RHF': float(r['RHF']), 'fc': float(r['CCSD(T)']), 'qubits': qubits,
           'n_pauli': n_pauli, 'one_norm': one_norm}
    _CACHE[name] = out
    return out


def atom_energy(z):
    return w.radial_atom([(n, x) for n, x in zip(S_N, z[:4])], [(2, x) for x in z[4:]], Z=9.0, q_p=5)[0]


def test_fluorine_primitives_are_the_free_atom_optimum():
    """The stored F primitives give the registered free-atom energy -99.408295 and are a stationary minimum of the
    radial average-of-configuration HF objective (Z = 9, five p electrons): the design rule, not a molecular fit.

    Wrong answers rejected: primitives optimized for another occupation (oxygen's four p electrons), exponents
    tuned on the molecule, and a stored energy that does not match its exponents.
    """
    z = np.array(DATA['F_atom']['s'] + DATA['F_atom']['p'])
    E = atom_energy(z)
    assert abs(E - (-99.408295)) < 1e-6, E
    assert abs(E - DATA['F_atom']['E_radial_avg']) < 1e-9
    for k in range(len(z)):
        hstep = 1e-3 * z[k]
        up, dn = z.copy(), z.copy()
        up[k] += hstep
        dn[k] -= hstep
        Eu, Ed = atom_energy(up), atom_energy(dn)
        assert abs((Eu - Ed) / (2 * hstep)) < 5e-5, (k, (Eu - Ed) / (2 * hstep))
        assert Eu > E - 1e-9 and Ed > E - 1e-9, k


@pytest.mark.slow
def test_gaussian_rungs_recompute_to_the_registered_values():
    """cc-pVDZ (published and re-optimized polarization) and aug-cc-pVDZ on HF, recomputed end to end: energies,
    RHF, fc Pauli count, non-identity 1-norm and qubits match the registered values.

    Wrong answers rejected: a basis file that moved, a solver that drifted, the all-electron energy reported as
    frozen-core, the identity counted into the 1-norm, and the frozen core dropped from the qubit step.
    """
    d, p, a = run('ccpvdz'), run('polopt'), run('aug')
    assert d['nbf'] == 19 and a['nbf'] == 32
    assert abs(d['fc'] - CCPVDZ_FC) < 5e-6 and abs(d['RHF'] - CCPVDZ_RHF) < 5e-6, d
    assert abs(p['fc'] - POLOPT_FC) < 5e-6 and abs(p['RHF'] - POLOPT_RHF) < 5e-6, p
    assert p['n_pauli'] == PAULI_19 and abs(p['one_norm'] - POLOPT_LAMBDA) < 0.05, (p['n_pauli'], p['one_norm'])
    assert abs(a['fc'] - AUG_FC) < 5e-6, a
    assert d['qubits'] == 36 and a['qubits'] == 62
    assert d['n_pauli'] == PAULI_19 and a['n_pauli'] == PAULI_AUG, (d['n_pauli'], a['n_pauli'])
    assert abs(d['one_norm'] - CCPVDZ_LAMBDA) < 0.05 and abs(a['one_norm'] - AUG_LAMBDA) < 0.05


@pytest.mark.slow
def test_hs_predictions_follow_from_the_recomputed_rungs():
    """HS1-HS4 derived from the recomputed Gaussian rungs and the registered Slater DZP: the equal-size gap is 59.50
    mHa (> 20, inside [39.6, 81.4]), its RHF share 0.695 (> 0.5); aug-cc-pVDZ (and the TZpol rung) lie above the Slater
    DZP and cc-pVTZ below; aug-cc-pVDZ costs 8.78x the terms and 2.66x the 1-norm (symmetry-adapted orbitals).

    Wrong answers rejected: a gap of the wrong sign or below the bound, a share read from all-electron energies, the
    gap measured against the published rather than the re-optimized cc-pVDZ, and aug-cc-pVDZ at or below the DZP.
    """
    p, a = run('polopt'), run('aug')
    gap = 1e3 * (p['fc'] - DZP_FC)
    assert 20 < gap and 39.6 <= gap <= 81.4 and abs(gap - 59.50) < 0.01, gap
    share = (p['RHF'] - DZP_RHF) / (p['fc'] - DZP_FC)
    assert share > 0.5 and abs(share - 0.695) < 0.001, share
    assert a['fc'] > DZP_FC and TZPOL_FC > DZP_FC and CCPVTZ_FC < DZP_FC
    assert abs(a['n_pauli'] / PAULI_19 - 8.78) < 0.01
    assert abs(a['one_norm'] / DZP_LAMBDA - 2.66) < 0.01


@pytest.mark.slow
def test_symmetry_adapted_count_ignores_the_degenerate_rotation():
    """HF cc-pVDZ: scramble every degenerate orbital block by a random orthogonal rotation (what a different BLAS
    environment does to canonical RHF), then symmetry-adapt. The count and 1-norm must equal the registered
    symmetry-adapted values, while the scrambled canonical ones move.

    Wrong answers rejected: a count computed in canonical orbitals (it changes with the rotation), and an adaptation
    that leaves any orbital of mixed y-parity.
    """
    fns, T = w.gaussian_basis(DZ, NUC)
    S, h, g = w.ao_integrals(fns, NUC, T)
    enuc = w.vnn(NUC)
    _, eps, C = w.rhf(S, h, g, 10, enuc)
    par = y_parity(fns, T)
    blocks = degenerate_blocks(eps)
    assert len(blocks) == 5
    rng = np.random.default_rng(7)
    canon = set()
    for trial in range(3):
        Cr = C.copy()
        for i, j in blocks:
            Q, _ = np.linalg.qr(rng.normal(size=(j - i, j - i)))
            Cr[:, i:j] = Cr[:, i:j] @ Q
        n, lam, _ = jw_cost(S, h, g, Cr, eps, par, enuc)
        assert n == PAULI_19 and abs(lam - CCPVDZ_LAMBDA) < 0.05, (trial, n, lam)
        Cs = symmetry_adapt(Cr, eps, S, par)
        for k in range(Cs.shape[1]):
            v = Cs[:, k]
            assert abs(abs(v @ S @ (par * v)) - 1) < 1e-8, k
        hm = Cr.T @ h @ Cr
        gm = np.einsum('pqrs,pa,qb,rc,sd->abcd', g, Cr, Cr, Cr, Cr, optimize=True)
        hh, gg, ec = w.freeze_core(hm, gm, 1)
        canon.add(round(float(w.jw_pauli_stats(hh, gg, enuc + ec)['one_norm']), 3))
    assert len(canon) > 1, canon      # the canonical 1-norm does move with the rotation
