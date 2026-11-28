"""Paper 26 Discussion, Limitations ("d-orbital systems"): orbital mutual information
in the composed 3d block of the first-row transition-metal hydrides.

Backs the MEASURED statement added 2026-11-27 (/weave papers, Reader B S1).
Convention is the one Sec. IV uses for N--F: I(i,j) = s_i + s_j - s_ij from
the full one- and two-orbital reduced density matrices
(geovac/entanglement_drivers/first_row.py), evaluated on members of the
degenerate ground multiplet found by dense diagonalization, with Haar-random
members sampled (200 per multiplet, fixed seed).

Object: the 3d block of transition_metal_hydride_spec(Z), Z = 21..30, as built
by build_composed_hamiltonian (five 3d orbitals at Z_eff = Z - 18, n_d
electrons), sliced exactly as tests/test_paper26_molecular_entanglement.py
slices the LiH blocks, and solved by determinant FCI (spin orbital 2i+s,
ascending determinants -- the ordering first_row.py's phase bookkeeping
assumes).

What it pins, and the wrong answer each leg rejects:
  * h1 of the block is a multiple of the identity, so the ground eigenspace is
    Z_eff-independent (Cr = Mn projector).  Rejects: "a one-body term shapes the
    d-block entanglement".
  * Hund ground degeneracies d1..d8 = 10, 21, 28, 6, 25, 28, 21; d10 = 1.
  * Every open-shell multiplet contains a single determinant (MI = 0 on every
    pair) AND sampled members whose strongest pair exceeds 0.5.  Rejects: "the
    d block has a member-independent (basis-constant) hub or MI value".
  * Sampled maxima pinned to the paper's quoted values (fixed seed).  Rejects a
    regression to the retired diagonal-only single-orbital entropy routine.
  * d10 (Cu, Zn): one determinant, MI = 0 exactly.
"""
from __future__ import annotations

import itertools
import warnings
from typing import Dict, List, Tuple

import numpy as np
import pytest

from geovac.composed_qubit import build_composed_hamiltonian
from geovac.entanglement_drivers.first_row import (
    compute_mutual_information_matrix, compute_single_orbital_entropies)
from geovac.molecular_spec import transition_metal_hydride_spec

pytestmark = pytest.mark.slow

_N_D = {21: 1, 22: 2, 23: 3, 24: 5, 25: 5, 26: 6, 27: 7, 28: 8, 29: 10, 30: 10}
_DEG = {1: 10, 2: 21, 3: 28, 5: 6, 6: 25, 7: 28, 8: 21, 10: 1}
# Sampled maximum of the strongest-pair MI over 200 Haar members, seed = n_d,
# measured 2026-11-27 (Paper 26 quotes the range 0.60--1.12).
_SAMPLED_MAX = {21: 1.1160, 22: 0.8221, 23: 0.6728, 24: 0.6000, 25: 0.6345,
                26: 0.8557, 27: 0.6579, 28: 0.8349}
_N_SAMPLES = 200


def _d_block(Z: int) -> Tuple[np.ndarray, np.ndarray]:
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        ham = build_composed_hamiltonian(transition_metal_hydride_spec(Z),
                                         verbose=False)
    off = 0
    for blk in ham['blocks']:
        n = blk['n_orbitals']
        if '_3d' in blk['label']:
            sl = slice(off, off + n)
            assert n == 5
            return (ham['h1'][sl, sl].copy(),
                    ham['eri'][sl, sl, sl, sl].copy())
        off += n
    raise AssertionError("no 3d block")


def _det_fci(h1: np.ndarray, eri: np.ndarray, ne: int
             ) -> Tuple[np.ndarray, List[Tuple[int, ...]]]:
    """Dense determinant FCI; eri in chemist notation (pq|rs)."""
    nso = 2 * h1.shape[0]
    dets = list(itertools.combinations(range(nso), ne))
    idx = {d: k for k, d in enumerate(dets)}

    def ann(occ: List[int], p: int):
        if p not in occ:
            return None, 0
        k = occ.index(p)
        return occ[:k] + occ[k + 1:], (-1) ** k

    def cre(occ: List[int], p: int):
        if p in occ:
            return None, 0
        k = sum(1 for x in occ if x < p)
        return occ[:k] + [p] + occ[k:], (-1) ** k

    H = np.zeros((len(dets), len(dets)))
    for J, d in enumerate(dets):
        occ = list(d)
        for q in occ:
            for p in range(nso):
                if p % 2 != q % 2 or h1[p // 2, q // 2] == 0:
                    continue
                o1, s1 = ann(occ, q)
                o2, s2 = cre(o1, p)
                if o2 is not None:
                    H[idx[tuple(o2)], J] += h1[p // 2, q // 2] * s1 * s2
        for r in occ:
            for s in occ:
                if r == s:
                    continue
                o1, s1 = ann(occ, r)
                o2, s2 = ann(o1, s)
                for q in range(nso):
                    if q % 2 != s % 2:
                        continue
                    o3, s3 = cre(o2, q)
                    if o3 is None:
                        continue
                    for p in range(nso):
                        if p % 2 != r % 2:
                            continue
                        v = eri[p // 2, r // 2, q // 2, s // 2]
                        if v == 0:
                            continue
                        o4, s4 = cre(o3, p)
                        if o4 is not None:
                            H[idx[tuple(o4)], J] += 0.5 * v * s1 * s2 * s3 * s4
    return H, dets


def _ground(Z: int):
    h1, eri = _d_block(Z)
    H, dets = _det_fci(h1, eri, _N_D[Z])
    assert np.allclose(H, H.T, atol=1e-12)
    ev, vec = np.linalg.eigh(H)
    deg = int(np.sum(ev - ev[0] < 1e-8))
    return h1, dets, vec[:, :deg]


def _max_pair_mi(civ: np.ndarray, dets) -> float:
    s1 = compute_single_orbital_entropies(civ, dets, 5, 10)
    return float(compute_mutual_information_matrix(civ, dets, 5, 10, s1).max())


def test_fci_matches_singlet_fci_on_two_electron_block():
    """The determinant FCI reproduces the singlet-adapted FCI of
    geovac/entanglement_drivers/molecular.py on a 2e block (ScH sigma)."""
    from geovac.entanglement_drivers import molecular as em
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        ham = build_composed_hamiltonian(transition_metal_hydride_spec(21),
                                         verbose=False)
    sl = slice(0, ham['blocks'][0]['n_orbitals'])
    h, g = ham['h1'][sl, sl], ham['eri'][sl, sl, sl, sl]
    Hd, _ = _det_fci(h, g, 2)
    cf = em.enumerate_singlet_configs(h.shape[0])
    Hs = em.build_fci_matrix_from_integrals(h.copy(), g.copy(), cf, h.shape[0])
    assert np.linalg.eigvalsh(Hd)[0] == pytest.approx(
        np.linalg.eigvalsh(Hs)[0], abs=1e-10)


def test_dblock_h1_identity_and_zeff_independence():
    for Z in range(21, 31):
        h1, _ = _d_block(Z)
        assert np.abs(h1 - h1[0, 0] * np.eye(5)).max() < 1e-14, Z
    # Same n_d, different Z_eff (Cr 6, Mn 7): identical ground eigenspace.
    _, _, V24 = _ground(24)
    _, _, V25 = _ground(25)
    assert np.abs(V24 @ V24.T - V25 @ V25.T).max() < 1e-10


@pytest.mark.parametrize("Z", list(range(21, 29)))
def test_dblock_open_shell_mi_is_member_dependent(Z: int):
    nd = _N_D[Z]
    _, dets, V = _ground(Z)
    deg = V.shape[1]
    assert deg == _DEG[nd], f"Z={Z}: degeneracy {deg} != {_DEG[nd]}"

    # A single determinant lies in the ground eigenspace: an exact MI = 0 member.
    P = V @ V.T
    in_space = [k for k in range(len(dets)) if abs(P[k, k] - 1.0) < 1e-10]
    assert in_space, f"Z={Z}: no determinant in the ground multiplet"
    e = np.zeros(len(dets)); e[in_space[0]] = 1.0
    assert _max_pair_mi(e, dets) < 1e-12

    # Sampled members: strongly correlated ones exist; maximum as quoted.
    rng = np.random.RandomState(nd)
    vals = []
    for _ in range(_N_SAMPLES):
        c = rng.randn(deg); c /= np.linalg.norm(c)
        vals.append(_max_pair_mi(V @ c, dets))
    assert max(vals) > 0.5, f"Z={Z}: max {max(vals):.3f}"
    assert max(vals) == pytest.approx(_SAMPLED_MAX[Z], abs=5e-4), (
        f"Z={Z}: sampled max {max(vals):.4f} != {_SAMPLED_MAX[Z]}")
    assert max(vals) <= 2 * np.log(4.0) + 1e-9


@pytest.mark.parametrize("Z", [29, 30])
def test_dblock_closed_d10_has_zero_mi(Z: int):
    _, dets, V = _ground(Z)
    assert len(dets) == 1 and V.shape[1] == 1
    assert _max_pair_mi(V[:, 0], dets) < 1e-12
