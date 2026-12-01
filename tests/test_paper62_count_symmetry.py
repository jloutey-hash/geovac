"""Paper 62, sec:qubit item 1: WHY every twenty-four-function water basis has the same Pauli count.

Claim (upgraded from a reading): in orbitals of definite C2v symmetry, the frozen-core Jordan-Wigner Pauli count of
water is fixed by how many orbitals each irrep holds. The selection rule is the abelian one: h_pq vanishes unless
G_p = G_q, and (pq|rs) vanishes unless G_p x G_q x G_r x G_s = A1; nothing else in this basis vanishes below the
counter's 1e-10. So two bases with the same irrep make-up (every 24-function basis here shares the [3s2p1d/2s1p]
shell pattern) have the same count, whatever their radial functions.

Tests (water, canonical RHF orbitals, no degenerate pairs; irrep make-up on cc-pVDZ, ANO-R1, pcseg-1 and def2-SVP,
the generic model on cc-pVDZ and ANO-R1; the Slater kits share the shell pattern but are not labelled here):
  * the irrep of every orbital is read from its characters under the two reflections sigma_xz and sigma_yz
    (sigma_yz exchanges the hydrogens, so it is built as a permutation of the Cartesian AO functions);
  * the four Gaussian 24-function bases hold the same number of orbitals in each irrep;
  * a GENERIC model -- random integrals wherever the selection rule allows them, zero elsewhere, with the actual
    orbitals' irrep labels -- gives exactly the measured 107,382 (identity included, F core frozen as in the paper):
    the count is a function of the labels alone;
  * a random rotation WITHIN each irrep (frozen core untouched) leaves the actual count at 107,382; a rotation that
    mixes two irreps changes it.

Wrong answers rejected (fire-tested): a generic model that ignores the selection rule (all integrals allowed), a
selection rule with the wrong product (B1 x B1 forbidden), and an irrep assignment from one reflection only.
"""
import importlib.util
import os

import numpy as np
import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
_spec = importlib.util.spec_from_file_location('water_ccsd_for_p62_sym', os.path.join(HERE, 'test_water_ccsd.py'))
w = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(w)

PAULI_24 = 107382      # h2o_ccpvdz_pauli (fc, Q = 46, identity included)
FILES = {'cc-pVDZ': os.path.join(HERE, 'data', 'water_ccsd', 'cc-pvdz_H_O.json'),
         'ANO-R1': os.path.join(HERE, 'data', 'paper62_ano_r1_H_O_Ne_2026_11_11.json'),
         'pcseg-1': os.path.join(HERE, 'data', 'paper62_pcseg_1_H_O_Ne_2026_11_11.json'),
         'def2-SVP': os.path.join(HERE, 'data', 'paper62_def2_svp_H_O_Ne_2026_11_11.json')}
_CACHE = {}


def reflection(fns, T, axis):
    """AO-basis matrix of the reflection x_axis -> -x_axis (axis 0: sigma_yz, axis 1: sigma_xz)."""
    n = len(fns)
    P = np.zeros((n, n))
    for i, f in enumerate(fns):
        img = f.center.copy()
        img[axis] = -img[axis]
        js = [j for j, g in enumerate(fns) if g.lmn == f.lmn and np.allclose(g.center, img, atol=1e-10)
              and len(g.alphas) == len(f.alphas) and np.allclose(g.alphas, f.alphas)
              and np.allclose(g.coeffs, f.coeffs)]
        assert len(js) == 1, (i, f.lmn, f.center)
        P[js[0], i] = (-1) ** f.lmn[axis]
    O = np.linalg.pinv(T) @ P @ T
    assert np.allclose(T @ O, P @ T, atol=1e-10)          # the AO span is invariant
    return O


def setup(name):
    if name in _CACHE:
        return _CACHE[name]
    nuc = w.water_nuclei()
    fns, T = w.gaussian_basis(FILES[name], nuc)
    S, h, g = w.ao_integrals(fns, nuc, T)
    enuc = w.vnn(nuc)
    _, eps, C = w.rhf(S, h, g, 10, enuc)
    assert np.min(np.diff(eps)) > 1e-4                   # no degenerate pairs: canonical orbitals are pure irreps
    chars = []
    for axis in (1, 0):
        O = reflection(fns, T, axis)
        x = np.einsum('ak,ab,bk->k', C, S @ O, C)
        assert np.allclose(np.abs(x), 1.0, atol=1e-8), x
        chars.append(np.sign(x).astype(int))
    labels = np.array(list(zip(*chars)))                 # (sigma_xz, sigma_yz) per orbital
    _CACHE[name] = (S, h, g, enuc, C, labels)
    return _CACHE[name]


def cost(h, g, C, enuc):
    hm = C.T @ h @ C
    gm = np.einsum('pqrs,pa,qb,rc,sd->abcd', g, C, C, C, C, optimize=True)
    hh, gg, ec = w.freeze_core(hm, gm, 1)
    return w.jw_pauli_stats(hh, gg, enuc + ec)['n_pauli']


def generic_count(labels, rule=True, seed=3):
    """Random integrals where the C2v selection rule allows them (rule=False: everywhere)."""
    lab = labels[1:]                                     # active orbitals (orbital 0 frozen)
    m = len(lab)
    rng = np.random.default_rng(seed)
    same = np.all(lab[:, None, :] == lab[None, :, :], axis=2)
    h = rng.normal(size=(m, m)); h = 0.5 * (h + h.T)
    if rule:
        h = h * same
    g = rng.normal(size=(m, m, m, m))
    g = (g + g.transpose(1, 0, 2, 3) + g.transpose(0, 1, 3, 2) + g.transpose(1, 0, 3, 2)
         + g.transpose(2, 3, 0, 1) + g.transpose(3, 2, 0, 1) + g.transpose(2, 3, 1, 0) + g.transpose(3, 2, 1, 0)) / 8
    if rule:
        ok = np.ones((m, m, m, m), dtype=bool)
        for c in range(lab.shape[1]):
            x = lab[:, c]
            ok &= (x[:, None, None, None] * x[None, :, None, None] * x[None, None, :, None] * x[None, None, None, :]) == 1
        g = g * ok
    return w.jw_pauli_stats(h, g, 0.0)['n_pauli']


@pytest.mark.slow
def test_irrep_make_up_is_shared_by_the_24_function_bases():
    counts = {}
    for name in FILES:
        labels = setup(name)[5]
        keys, n = np.unique(labels, axis=0, return_counts=True)
        counts[name] = dict(zip(map(tuple, keys), n))
    assert all(counts[k] == counts['cc-pVDZ'] for k in counts), counts
    assert sum(counts['cc-pVDZ'].values()) == 24 and len(counts['cc-pVDZ']) == 4


@pytest.mark.slow
@pytest.mark.parametrize('name', ['cc-pVDZ', 'ANO-R1'])
def test_generic_model_with_the_actual_labels_gives_the_measured_count(name):
    S, h, g, enuc, C, labels = setup(name)
    assert cost(h, g, C, enuc) == PAULI_24
    assert generic_count(labels) == PAULI_24
    assert generic_count(labels, seed=11) == PAULI_24            # independent of the random values
    assert generic_count(labels, rule=False) != PAULI_24         # the selection rule is what fixes it


@pytest.mark.slow
def test_rotations_within_irreps_keep_the_count_and_mixing_irreps_breaks_it():
    S, h, g, enuc, C, labels = setup('cc-pVDZ')
    rng = np.random.default_rng(5)
    Cw = C.copy()
    for key in np.unique(labels, axis=0):
        idx = [k for k in range(1, C.shape[1]) if tuple(labels[k]) == tuple(key)]
        Q, _ = np.linalg.qr(rng.normal(size=(len(idx), len(idx))))
        Cw[:, idx] = C[:, idx] @ Q
    assert cost(h, g, Cw, enuc) == PAULI_24
    a = [k for k in range(1, C.shape[1]) if tuple(labels[k]) == (1, 1)][-1]
    b = [k for k in range(1, C.shape[1]) if tuple(labels[k]) != (1, 1)][-1]
    th = 0.3
    Cm = C.copy()
    Cm[:, a], Cm[:, b] = np.cos(th) * C[:, a] + np.sin(th) * C[:, b], -np.sin(th) * C[:, a] + np.cos(th) * C[:, b]
    assert cost(h, g, Cm, enuc) > PAULI_24
