"""Paper 62, frozen natural orbitals cut from cc-pVTZ (Sec. matched, record FN): regression guard.

Record: docs/predictions/2026-11-28_fno_baseline.md (registration d5cd11a0; GO, FN1-FN4 held).
Written as a separate step after the paper was restated (CLAUDE.md Sec. 9, guard-writing rule)
and fire-tested against the wrong answers named below.

The claim.  Water at Paper 62's geometry (R_OH 1.809 bohr, 104.5 deg), cc-pVTZ RHF; frozen-core
(O 1s) MP2 over the canonical orbitals; natural virtuals = eigenvectors of the unrelaxed
virtual-virtual MP2 density, by decreasing occupation; keep n_v of them and semicanonicalize
them; energy = cc-pVTZ RHF + fc-CCSD(T) correlation in [4 valence occupied + n_v virtuals].
n_v = 14 is the fewest that reach the Slater DZP (-76.281739, registry p62_dzp_fc): -76.282629,
0.89 mHa below; n_v = 13 falls 3.5 mHa short.  The 18-orbital space costs 39,535 Pauli terms
(identity counted, |c| > 1e-10) and a 1-norm of 419.0 Ha (identity excluded) under
Jordan-Wigner with the O 1s folded into the one-body operator.

Independent route.  The record's driver (debug/fno_baseline_driver.py) used the in-house
integral engine, RHF, CCSD(T), MP2 density formula, frozen-core fold and closed-form Pauli
counter of tests/test_water_ccsd.py.  None of those is used here: basis data (PySCF's own
cc-pVTZ), integrals, RHF, MP2 density (MP2.make_rdm1), CCSD and (T) are PySCF's; the
frozen-core fold is done here from PySCF's AO J/K; the Pauli count and 1-norm are
OpenFermion's full Jordan-Wigner expansion.  Only the registered literals below are read.

What is READ: the Slater DZP target p62_dzp_fc (45 min to recompute; Paper 62's own guards
cover it).  Everything else asserted is RECOMPUTED.

Convention note.  The Pauli count depends on the orbital rotation inside the kept virtual
space.  Semicanonical orbitals are unique up to sign here (every irrep of C2v is one-
dimensional and the semicanonical energies are non-degenerate), and signs do not change which
coefficients vanish, so the count is reproducible under the record's convention; it is not a
rotation-invariant property of the space.

Relaxed vs unrelaxed density.  Orbital relaxation (the Z-vector term) adds only occupied-
virtual and core-active-occupied blocks; the virtual-virtual block is the same, so a "relaxed
density" plant on the vv block is not a wrong answer this guard can or should see.  The
wrong-density plant used instead is canonical (orbital-energy) truncation.

Fire tests (python debug/qa/fire_test.py tests/test_paper62_fno_baseline.py --plant-in
tests/test_paper62_fno_baseline.py --plant "OLD=>NEW"), 2026-11-28:
  canonical virtuals by orbital energy instead of natural  FIRED
  N_STAR = 14 -> 15, and 14 -> 13                         FIRED, FIRED
  frozen core off everywhere (NFC = 1 -> 0)                FIRED
  frozen core off in the MP2 density step only             FIRED
  identity excluded from the count / included in 1-norm    FIRED, FIRED
  semicanonicalization skipped                             FIRED

Cost: about 20 s (PySCF ~2 s, OpenFermion JW on 36 qubits ~15 s); @pytest.mark.slow.
"""
import math
from functools import lru_cache

import numpy as np
import pytest

pyscf = pytest.importorskip('pyscf')
openfermion = pytest.importorskip('openfermion')
from pyscf import ao2mo, cc, gto, mp, scf  # noqa: E402

R_OH, ANGLE = 1.809, 104.5
NFC = 1                    # O 1s frozen
NOCC = 5                   # doubly occupied orbitals of water
N_STAR = 14                # the record's n*

# READ (registered literal, C21-pinned)
DZP_FC = -76.281739        # p62_dzp_fc

# RECOMPUTED here and asserted
CCPVTZ_RHF = -76.057162    # p62_ccpvtz_rhf
FNO_FC = -76.282629        # p62_fno_fc
FNO_PAULI = 39535          # p62_fno_pauli_fc
FNO_LAMBDA = 419.0         # p62_fno_lambda_fc (raw 419.005)
FNO_NACT = 18              # p62_fno_nact


@lru_cache(maxsize=None)
def _parent():
    th = math.radians(ANGLE / 2)
    mol = gto.M(atom=[('O', (0.0, 0.0, 0.0)),
                      ('H', (R_OH * math.sin(th), 0.0, R_OH * math.cos(th))),
                      ('H', (-R_OH * math.sin(th), 0.0, R_OH * math.cos(th)))],
                unit='Bohr', basis='cc-pvtz', cart=False, verbose=0)
    mf = scf.RHF(mol)
    mf.conv_tol = 1e-12
    mf.kernel()
    assert mf.converged
    pt = mp.MP2(mf, frozen=NFC)
    pt.kernel()
    dm = pt.make_rdm1()                      # MO basis, unrelaxed, spin-summed
    Dvv = dm[NOCC:, NOCC:]
    occ, U = np.linalg.eigh(Dvv)
    idx = np.argsort(-occ)
    return mol, mf, U[:, idx]


@lru_cache(maxsize=None)
def _space(n_v: int) -> np.ndarray:
    """MO coefficients [core + valence occupied, n_v semicanonical natural virtuals, the rest]."""
    mol, mf, U = _parent()
    C, eps = mf.mo_coeff, mf.mo_energy
    Uk = U[:, :n_v]
    _, V = np.linalg.eigh(Uk.T @ np.diag(eps[NOCC:]) @ Uk)
    return np.hstack([C[:, :NOCC], C[:, NOCC:] @ Uk @ V, C[:, NOCC:] @ U[:, n_v:]])


@lru_cache(maxsize=None)
def _energy(n_v: int) -> float:
    mol, mf, _ = _parent()
    mo = _space(n_v)
    frozen = list(range(NFC)) + list(range(NOCC + n_v, mo.shape[1]))
    mycc = cc.CCSD(mf, frozen=frozen, mo_coeff=mo)
    mycc.conv_tol = 1e-10
    mycc.kernel()
    assert mycc.converged
    return float(mf.e_tot + mycc.e_corr + mycc.ccsd_t())


@lru_cache(maxsize=None)
def _jw_cost(n_v: int):
    """OpenFermion JW of the active-space Hamiltonian, core folded in from AO J/K."""
    from openfermion import InteractionOperator, jordan_wigner
    mol, mf, _ = _parent()
    mo = _space(n_v)
    Cc, Ca = mo[:, :NFC], mo[:, NFC:NOCC + n_v]
    hcore = mf.get_hcore()
    dmc = 2 * Cc @ Cc.T
    vj, vk = mf.get_jk(mol, dmc)
    ecore = float(np.einsum('pq,pq->', dmc, hcore + 0.5 * (vj - 0.5 * vk)))
    h = Ca.T @ (hcore + vj - 0.5 * vk) @ Ca
    M = Ca.shape[1]
    g = ao2mo.restore(1, ao2mo.kernel(mol, Ca), M)          # chemist (pq|rs)
    n = 2 * M
    sp, sg = np.arange(n) // 2, np.arange(n) % 2
    same = (sg[:, None] == sg[None, :]).astype(float)
    one = h[sp][:, sp] * same
    # coefficient of a+_P a+_Q a_R a_S is 1/2 <PQ|SR> = 1/2 (PS|QR)
    two = 0.5 * g[np.ix_(sp, sp, sp, sp)].transpose(0, 2, 3, 1) * same[:, None, None, :] * same[None, :, :, None]
    q = jordan_wigner(InteractionOperator(ecore + mol.energy_nuc(), one, two))
    terms = {k: v for k, v in q.terms.items() if abs(v) > 1e-10}
    n_pauli = len(terms)                                     # identity counted
    one_norm = float(sum(abs(v) for k, v in terms.items() if k))   # identity excluded
    # <HF|H_JW|HF> on the occupation bitstring: tests the core fold, the K scale, the 2e factor
    # and the identity constant together (the Pauli count is blind to coefficient values).
    n_occ_so = 2 * (NOCC - NFC)
    e_hf = 0.0
    for k, v in q.terms.items():
        if all(op == 'Z' for _, op in k):
            e_hf += float(np.real(v)) * float(np.prod([-1.0 if i < n_occ_so else 1.0 for i, _ in k]))
    return M, n_pauli, one_norm, e_hf, float(mf.e_tot)


@pytest.mark.slow
def test_parent_is_the_registered_cc_pvtz_rhf():
    """Rejects a different basis or geometry (pyscf's cc-pVTZ vs the record's file)."""
    mol, mf, _ = _parent()
    assert mol.nao == 58
    assert abs(mf.e_tot - CCPVTZ_RHF) < 1e-6


@pytest.mark.slow
def test_fourteen_natural_virtuals_is_the_fewest_that_reach_the_slater_dzp():
    """(a) E(14) < DZP < E(13), so n* = 14; (b) E(14) = p62_fno_fc to 2e-5 Ha; E(13) 3.5 mHa short.
    Rejects canonical truncation, a wrong n*, frozen core off, unsemicanonicalized virtuals."""
    e13, e14 = _energy(N_STAR - 1), _energy(N_STAR)
    assert e14 < DZP_FC < e13
    assert abs(e14 - FNO_FC) < 2e-5
    assert abs(1000 * (e13 - DZP_FC) - 3.5) < 0.05


@pytest.mark.slow
def test_fno_space_jw_cost_is_the_registered_count_and_1_norm():
    """(c) 39,535 Pauli terms exactly (identity counted, 1e-10); (d) 1-norm 419.0 +- 0.5 Ha
    (identity excluded); 18 active orbitals.  Rejects the identity convention flipped either way,
    frozen core dropped from the qubit step, n_v off by one, unsemicanonicalized virtuals."""
    M, n_pauli, one_norm, e_hf, e_rhf = _jw_cost(N_STAR)
    assert M == FNO_NACT
    assert abs(e_hf - e_rhf) < 1e-8, (e_hf, e_rhf)
    assert n_pauli == FNO_PAULI
    assert abs(one_norm - FNO_LAMBDA) < 0.5
