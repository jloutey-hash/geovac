"""
Verification tests for Paper 27 (Entropy as a Projection Artifact).

Covers the three verification-pending claims in the Equation Verification
section of papers/core/paper_27_entropy_projection.tex:

1. Table I — Section III (Numerical Confirmation)
   S_kin/S_full ~ 1e-14 on He at n_max = 2, 3 in the S^3 angular momentum
   eigenbasis. Reproduces debug/data/ep1_entropy_partition.json.

2. Eqs. (3)-(5) — Section IV (Area Law as Pair Counting)
   Combinatorial identities on Paper 0 shell degeneracies g_n = 2n^2:
     A_n = g_n^2 = 4 n^4,
     (1/2) g_n (g_n - 1) = n^2 (2 n^2 - 1),
     g_n g_{n-1} = 4 n^2 (n-1)^2,
   and their common leading-order log A_n = 4 log n + const.

3. Section V numerical values — energy-graph characterization
   Hot-node V_(1s,1s),(1s,1s) = 5/8 (exact rational),
   relative commutator norm ||[H1, V_ee]||_F / ||V_ee||_F saturating at
   ~5-6% (non-vanishing) across n_max = 3, 4.

The operator-theoretic proposition in Section II is a standard free-fermion
fact (Peschel 2003); its empirical signature is Table I.
"""

from __future__ import annotations

import math
import os
import sys

import numpy as np
import pytest

# Ensure project root on path (mirrors conftest).
sys.path.insert(0, os.path.abspath(os.path.join(os.path.dirname(__file__), '..')))

from geovac.entanglement_drivers.decoupling import (  # noqa: E402
    build_decomposed_hamiltonians,
    solve_and_entangle,
)


# ---------------------------------------------------------------------------
# Paper 27 Table I — EP-1 reproduction
# ---------------------------------------------------------------------------

# Reference values frozen from debug/data/ep1_entropy_partition.json
# (committed alongside Paper 27). Tolerances are loose because the
# proposition only requires S_kin at the floating-point noise floor.
_EP1_REFERENCE = {
    2: {
        'E_full':  -2.8894787019709867,
        'S_full':   0.03954502764024503,
        'occ_full_0': 1.9884915650203696,
    },
    3: {
        'E_full':  -2.8931097422339307,
        'S_full':   0.04081105136647098,
        'occ_full_0': 1.988247530135314,
    },
}


@pytest.mark.parametrize('n_max', [2, 3])
def test_paper27_table1_ep1_reproduction(n_max):
    """Re-run EP-1 and check S_kin/S_full is at the noise floor."""
    data = build_decomposed_hamiltonians(Z_float=2.0, n_max=n_max)
    configs = data['configs']
    n_spatial = data['n_spatial']

    H_full = data['H_h1_diag'] + data['H_h1_offdiag'] + data['H_vee_full']
    H_kin  = data['H_h1_diag'] + data['H_h1_offdiag']

    E_full, _, _, ent_full = solve_and_entangle(H_full, configs, n_spatial)
    E_kin,  _, _, ent_kin  = solve_and_entangle(H_kin,  configs, n_spatial)

    S_full = float(ent_full['von_neumann_entropy'])
    S_kin  = float(ent_kin['von_neumann_entropy'])
    occ_full = ent_full['occupation_numbers']
    occ_kin  = ent_kin['occupation_numbers']

    ref = _EP1_REFERENCE[n_max]

    # Table I columns.
    assert E_full == pytest.approx(ref['E_full'], abs=1e-10), \
        f'E_full drift at n_max={n_max}'
    assert S_full == pytest.approx(ref['S_full'], rel=1e-8), \
        f'S_full drift at n_max={n_max}'

    # The central claim: kinetic-only entropy at the floating-point
    # noise floor. 1e-12 is ~4 orders of magnitude above the observed
    # ~1e-16 but still 10 orders below the full value (~4e-2).
    assert abs(S_kin) < 1e-12, \
        f'S_kin={S_kin:.3e} exceeds noise floor at n_max={n_max}'
    assert abs(S_kin) / S_full < 1e-10, \
        f'S_kin/S_full={S_kin / S_full:.3e} exceeds 1e-10 at n_max={n_max}'

    # Natural-orbital occupation structure: kinetic-only gives {0, 2},
    # full Hamiltonian gives deviations at the 1e-3 level.
    assert occ_kin[0] == pytest.approx(2.0, abs=1e-10), \
        'kinetic-only top occupation should be 2 (doubled-spin closed shell)'
    assert occ_kin[1] < 1e-10, \
        'kinetic-only second occupation should be ~0'
    assert occ_full[0] == pytest.approx(ref['occ_full_0'], rel=1e-6)
    # The O(10^-2) deviation from 2 is the V_ee correlation signature
    # (the rel=1e-6 pin above already enforces the value; this band is
    # documentation).
    assert 1e-3 < 2.0 - occ_full[0] < 2e-2, \
        'full occupation deviation from 2 should be O(1e-2)'


# ---------------------------------------------------------------------------
# Paper 27 Eqs. (3)-(5) — area-law combinatorics
# ---------------------------------------------------------------------------

@pytest.mark.parametrize('n', [1, 2, 3, 4, 5, 6, 8, 10])
def test_paper27_area_law_pair_counts(n):
    """A_n = g_n^2 = 4 n^4 and companion pair counts."""
    g_n = 2 * n * n
    assert g_n == 2 * n ** 2

    # Eq. (3): A_n = g_n^2 = 4 n^4 (ordered pair count).
    A_n = g_n * g_n
    assert A_n == 4 * n ** 4

    # Eq. (4): (1/2) g_n (g_n - 1) = n^2 (2 n^2 - 1) (antisymmetrized pairs).
    anti_pairs = g_n * (g_n - 1) // 2
    assert anti_pairs == n * n * (2 * n * n - 1)

    # Eq. (5): g_n * g_{n-1} = 4 n^2 (n-1)^2 (adjacent-shell pair count).
    if n >= 1:
        g_nm1 = 2 * (n - 1) ** 2
        assert g_n * g_nm1 == 4 * (n ** 2) * ((n - 1) ** 2)


def test_paper27_area_law_leading_order_agrees():
    """All three pair counts give log A_n = 4 log n + const at large n."""
    for n in (20, 50, 100, 200):
        g_n = 2 * n * n
        ordered    = g_n * g_n
        anti       = g_n * (g_n - 1) // 2
        adjacent   = g_n * (2 * (n - 1) ** 2)
        # Divide out the leading 4 n^4 and check ratios -> {1, 1/2, 1} + O(1/n).
        assert abs(ordered   / (4.0 * n ** 4) - 1.0)   < 1e-12
        assert abs(anti      / (2.0 * n ** 4) - 1.0)   < 1.0 / n
        assert abs(adjacent  / (4.0 * n ** 4) - 1.0)   < 4.0 / n
        # Common leading logarithmic slope.
        for count in (ordered, anti, adjacent):
            slope = math.log(count) / math.log(n)
            assert 3.5 < slope < 4.5, f'slope {slope} off for n={n}'


def test_paper27_one_body_counts_differ_from_area_law():
    """One-body counts have leading-order slope 2 and 3, not 4 — Paper 5 check.

    Tests the leading-order exponent by comparing ratios at successive
    doublings of n, where log(count(2n)/count(n)) / log 2 converges to
    the true exponent monotonically.
    """
    def exponent(f, n):
        return math.log(f(2 * n) / f(n)) / math.log(2)

    # Anchor the formulas to the ACTUAL lattice at small n (cert-2 N2:
    # the old version exercised only hand-written lambdas; note the
    # paper's N(n) = n(n+1)(2n+1)/3 is the spin-inclusive count -- the
    # spatial count is /6, both exponent 3).
    from geovac.lattice import GeometricLattice
    for k in (1, 2, 3, 4):
        lat = GeometricLattice(k)
        assert lat.num_states == k * (k + 1) * (2 * k + 1) // 6
        g_k = sum(1 for (n_, l_, m_) in lat.states if n_ == k)
        assert g_k == k * k  # spatial shell count; x2 spin = 2n^2

    for n in (100, 1000, 10000):
        # g_n = 2 n^2: exponent 2.
        assert abs(exponent(lambda k: 2 * k * k, n) - 2.0) < 1e-9
        # N_n(spatial) = n(n+1)(2n+1)/6: exponent 3 in the limit.
        N = lambda k: k * (k + 1) * (2 * k + 1) // 6
        assert abs(exponent(N, n) - 3.0) < 0.05
        # A_n = 4 n^4: exponent 4.
        assert abs(exponent(lambda k: 4 * k ** 4, n) - 4.0) < 1e-9


# ---------------------------------------------------------------------------
# Paper 27 Section V — energy-graph structural values
# ---------------------------------------------------------------------------

# Reference values frozen from debug/data/energy_graph_nmax{3,4}.json
# (hop-augmented model, V at k=1: the paper's parenthetical "earlier" row).
# The V_diagonal_fraction is the unsquared Frobenius ratio
# ||diag(V)|| / ||V|| in the eigenbasis of H1, as computed in
# debug/energy_graph_exploration.py.  H1 has degenerate eigenspaces
# (6 at n_max=3, 21 at n_max=4), so that ratio depends on which
# orthonormal basis eigh returns inside each one: it moved 0.920258 ->
# 0.920240 when the 2026-08-29 Condon-Shortley sign fix (v5.2.0) flipped
# V_IJ -> D V D with D = +-1 commuting with H1 -- a pure gauge change.
# Its spread over that gauge is ~1e-3, so it is pinned only at the
# paper's printed precision.  The gauge-INVARIANT version -- the mass of V
# inside the H1 eigenspaces, ||P_blk V|| / ||V|| -- is pinned tightly; it
# is the supremum of the diagonal fraction over the gauge.
_ENERGY_GRAPH_REFERENCE = {
    3: {
        'n_nodes':                   31,
        'commutator_rel_norm':       0.0608693635999042,
        'V_frobenius':               0.9891187247955867,
        'V_diag_fraction_printed':   0.920,
        'V_blockdiag_fraction':      0.9218678992912449,
        'V_1s1s_diagonal':           0.625,   # = 5/8 exactly
    },
    4: {
        'n_nodes':                   101,
        'commutator_rel_norm':       0.05319420456063309,
        'V_frobenius':               1.1206101403143007,
        'V_diag_fraction_printed':   0.892,
        'V_blockdiag_fraction':      0.8937503049104757,
        'V_1s1s_diagonal':           0.625,
    },
}


def _h1_eigenspace_block_fraction(V, H1, tol=1e-8):
    """||P_blk V||_F / ||V||_F: V's mass inside the eigenspaces of H1."""
    e, U = np.linalg.eigh(H1)
    Vb = U.T @ V @ U
    blk = 0.0
    i = 0
    while i < len(e):
        j = i
        while j + 1 < len(e) and e[j + 1] - e[i] < tol:
            j += 1
        blk += float(np.sum(Vb[i:j + 1, i:j + 1] ** 2))
        i = j + 1
    return float(np.sqrt(blk) / np.linalg.norm(V))


@pytest.mark.parametrize('n_max', [3, 4])
def test_paper27_energy_graph_structural_invariants(n_max):
    """Regression-lock the Section V commutator and hot-node numbers."""
    from geovac.entanglement_drivers.energy_graph import characterize

    summary, V, H1, _pairs, _orbs = characterize(n_max)
    ref = _ENERGY_GRAPH_REFERENCE[n_max]

    assert summary['n_nodes'] == ref['n_nodes']

    h1_vs_v = summary['h1_vs_v']
    assert h1_vs_v['relative_commutator_norm'] == pytest.approx(
        ref['commutator_rel_norm'], rel=1e-8)
    assert h1_vs_v['V_frobenius'] == pytest.approx(
        ref['V_frobenius'], rel=1e-8)
    # Gauge-invariant eigenspace mass: tight.
    blk = _h1_eigenspace_block_fraction(V, H1)
    assert blk == pytest.approx(ref['V_blockdiag_fraction'], rel=1e-8)
    # Basis-dependent diagonal fraction: bounded by the eigenspace mass in
    # every gauge, and equal to the paper's printed value at its precision.
    diag_frac = h1_vs_v['V_diagonal_fraction_in_H1_eigenbasis']
    assert diag_frac <= blk + 1e-12
    assert diag_frac == pytest.approx(ref['V_diag_fraction_printed'], abs=1e-3)

    # Hot-node: (1s,1s) diagonal is exactly 5/8 (Slater F^0(1s,1s),
    # Paper 7 Eq. 29). This is at k_orb = 1, the graph-native value.
    V_1s1s = summary['cusp_signature']['diagonal_top'][0]['Vii']
    assert V_1s1s == pytest.approx(5.0 / 8.0, abs=1e-12)
    assert V_1s1s == pytest.approx(ref['V_1s1s_diagonal'], abs=1e-12)
    # LOCALIZATION (cert-2 D5): the paper's claim is about WHICH
    # pair-state carries the maximum -- pin the labels, not just the
    # value.  (1s,1s) max diagonal; next diagonal at 41.6%; hottest
    # off-diagonal edge (1s,1s)<->(1s,2s).
    top = summary['cusp_signature']['diagonal_top']
    _n = lambda lbl: lbl.replace(' ', '')
    assert _n(top[0]['node']) == '((1,0,0),(1,0,0))', top[0]['node']
    if n_max == 3:  # the paper's 41.6% next-diagonal figure is n_max=3
        assert top[1]['Vii'] / top[0]['Vii'] == pytest.approx(0.4158, abs=2e-3)
    ho = summary['cusp_signature']['hottest_offdiag']
    assert {_n(ho['a']), _n(ho['b'])} == {'((1,0,0),(1,0,0))',
                                          '((1,0,0),(2,0,0))'}, \
        f"hottest edge {ho['a']} <-> {ho['b']}"


# ---------------------------------------------------------------------------
# Paper 27 Section VII.A — EP-2b HO two-fermion experiment
# ---------------------------------------------------------------------------

def _ep2b_nmax2():
    """Shared build for the EP-2b tests (cached result via module-level lru)."""
    from geovac.nuclear.ho_two_fermion import build_decomposed_ho_hamiltonians
    return build_decomposed_ho_hamiltonians(N_max=2, hw=10.0)


def test_paper27_ep2b_ho_kinetic_interaction_does_not_commute():
    """[H_HO, V_NN] is O(1) -- the claimed commutativity is RETRACTED.

    Was test_paper27_ep2b_ho_kinetic_interaction_commute, asserting
    rel_norm < 1e-12 on the mechanism that the Moshinsky-Talmi
    transformation makes N_tot = N_rel + N_CM a good quantum number of
    any central V. That is false: the BRACKET conserves N_tot, the
    potential MATRIX ELEMENT does not (a central V(r_rel) couples
    different relative-n). The published ~1e-16 came from an
    undocumented `if N_bra != N_ket: return 0.0` guard in
    geovac/nuclear/moshinsky.py, removed 2026-08-22.

    Paper 27 sec:pred1 (RETRACTED); Paper 24 sec:entanglement-rigidity.
    The pinned value follows the standard Minnesota V_S = -91.85 MeV.
    """
    data = _ep2b_nmax2()
    H_kin = data['H_h1_diag'] + data['H_h1_offdiag']
    H_vee = data['H_vee_full']
    C = H_kin @ H_vee - H_vee @ H_kin
    rel_norm = np.linalg.norm(C) / np.linalg.norm(H_kin)
    # Corrected Paper 27 tab:ep2b: 0.75 at N_max=2 (0.64/0.67 at 3/4).
    # PINNED (cert-2: the old 0.3-1.2 band could not discriminate the
    # 0.47 digit transposition from the true value).
    assert rel_norm == pytest.approx(0.7531, abs=0.01), \
        f'[H_HO, V_NN] / ||H_HO|| = {rel_norm:.4f} != 0.75'


def test_paper27_ep2b_ho_gs_is_not_a_single_determinant():
    """S_HO is NONZERO and the GS is not pure (0s)^2 -- RETRACTED claim.

    Was test_paper27_ep2b_ho_gs_is_single_determinant. Pins the
    corrected Paper 27 tab:ep2b row-by-row: the entropy is a few
    hundredths of a nat and GROWS with basis size, the leading natural
    occupation is below 2, and E_full DECREASES with N_max (the old
    "basis-independent 22.185 at both N_max" was the guard's signature,
    not a projection property). The pinned values follow the standard
    Minnesota V_S = -91.85 MeV.
    """
    from geovac.nuclear.ho_two_fermion import build_decomposed_ho_hamiltonians
    from geovac.entanglement_drivers.geometry import (
        build_1rdm_from_singlet_ci,
        compute_entanglement_measures,
    )
    # Corrected Paper 27 tab:ep2b (E_full MeV, S_full nats, occ0).
    expected = {2: (21.5437, 0.0692, 1.9793),
                3: (21.5182, 0.0736, 1.9784)}

    energies, entropies = [], []
    for N_max in (2, 3):
        data = (_ep2b_nmax2() if N_max == 2
                else build_decomposed_ho_hamiltonians(N_max=3, hw=10.0))
        eigs, vecs = np.linalg.eigh(data['H_full'])
        rho = build_1rdm_from_singlet_ci(
            vecs[:, 0], data['configs'], data['n_spatial'])
        ent = compute_entanglement_measures(rho)
        occ = ent['occupation_numbers']
        S = ent['von_neumann_entropy']

        e_ref, s_ref, o_ref = expected[N_max]
        assert eigs[0] == pytest.approx(e_ref, abs=5e-3), \
            f'E_full = {eigs[0]:.4f} MeV (expected {e_ref}) at N_max={N_max}'
        assert S == pytest.approx(s_ref, abs=2e-3), \
            f'S_full = {S:.4f} (expected {s_ref}) at N_max={N_max}'
        assert occ[0] == pytest.approx(o_ref, abs=2e-3), \
            f'occ0 = {occ[0]:.4f} (expected {o_ref}) at N_max={N_max}'
        # The state has genuine correlation: the next occupations are
        # nonzero, which the retracted claim denied.
        assert occ[1] > 1e-4, \
            f'occ1 = {occ[1]:.3e} should be nonzero at N_max={N_max}'

        energies.append(eigs[0])
        entropies.append(S)

    # Variational: enlarging the basis LOWERS the energy.
    assert energies[1] < energies[0], \
        f'E_full must decrease with basis: {energies}'
    # And raises the entropy -- the opposite of "locked to one block".
    assert entropies[1] > entropies[0], \
        f'S_full must increase with basis: {entropies}'


# ---------------------------------------------------------------------------
# Paper 27 §VII.B — EP-2c pilot power law
# ---------------------------------------------------------------------------

def test_paper27_ep2c_dimensionless_power_law():
    """S_B ~ (w_B / ||H_kin||)^alpha with alpha ≈ 2.38, R² > 0.99."""
    Z_list = [2.0, 3.0, 4.0, 6.0, 8.0, 10.0]
    S = []
    w_dim = []
    for Z in Z_list:
        data = build_decomposed_hamiltonians(Z_float=Z, n_max=3)
        H_kin = data['H_h1_diag'] + data['H_h1_offdiag']
        H_vee = data['H_vee_full']
        _, _, _, ent = solve_and_entangle(
            H_kin + H_vee, data['configs'], data['n_spatial'])
        S.append(float(ent['von_neumann_entropy']))
        _eH, U = np.linalg.eigh(H_kin)
        V_in = U.T @ H_vee @ U
        V_frob = np.linalg.norm(V_in)
        V_diag = np.sqrt(np.sum(np.diag(V_in) ** 2))
        V_off = np.sqrt(max(0.0, V_frob ** 2 - V_diag ** 2))
        w_dim.append(float(V_off / np.linalg.norm(H_kin)))

    lx = np.log(np.array(w_dim))
    ly = np.log(np.array(S))
    alpha, intercept = np.polyfit(lx, ly, 1)
    pred = alpha * lx + intercept
    ss_res = np.sum((ly - pred) ** 2)
    ss_tot = np.sum((ly - ly.mean()) ** 2)
    r2 = 1.0 - ss_res / ss_tot

    # Paper 27 (hop-augmented model, sec. "Numerical confirmation"):
    # gamma = 2.383, A = 8.16, R^2 = 0.998.  Measured 2026-11-26 (/weave
    # tests sweep): alpha = 2.38202, A = 8.13235, R^2 = 0.998204.  Old
    # guard: alpha +-0.05, A +-5%, R^2 > 0.99 -- it accepted alpha = 2.43,
    # A = 8.56.  New guard: regression pins at the fit's measured values,
    # plus agreement with the paper's printed alpha and R^2 at their
    # printed precision.  The printed A = 8.16 is NOT reproduced at its
    # printed precision (measured 8.13, 0.34% low): see the strict xfail
    # test_paper27_ep2c_prefactor_at_printed_precision below.
    A = float(np.exp(intercept))
    assert abs(alpha - 2.38202) < 5e-5, f'alpha={alpha:.6f}, pinned 2.38202'
    assert abs(A - 8.13235) < 5e-4, f'A={A:.6f}, pinned 8.13235'
    assert abs(r2 - 0.998204) < 5e-6, f'R^2={r2:.7f}, pinned 0.998204'
    assert abs(alpha - 2.383) < 0.0015, f'alpha={alpha:.4f} vs paper 2.383'
    assert abs(r2 - 0.998) < 0.0005, f'R^2={r2:.5f} vs paper 0.998'
    assert abs(A - 8.13) < 0.005, f'A={A:.4f} vs paper 8.13 (printed precision)'


def test_paper27_ep2c_prefactor_at_printed_precision():
    """A rounds to the paper's printed 8.13 (|A - 8.13| < 0.005).

    Paper 27 printed A = 8.16 until 2026-11-27; the fit (Z in {2,3,4,6,8,10})
    gives 8.1324, so the paper was restated to 8.13 with a note.  This test
    rejects the old printed 8.16 (it would need |A - 8.16| < 0.005)."""
    S, w = [], []
    for Z in (2.0, 3.0, 4.0, 6.0, 8.0, 10.0):
        data = build_decomposed_hamiltonians(Z_float=Z, n_max=3)
        H_kin = data['H_h1_diag'] + data['H_h1_offdiag']
        H_vee = data['H_vee_full']
        _, _, _, ent = solve_and_entangle(
            H_kin + H_vee, data['configs'], data['n_spatial'])
        S.append(float(ent['von_neumann_entropy']))
        _eH, U = np.linalg.eigh(H_kin)
        V_in = U.T @ H_vee @ U
        V_off = np.sqrt(max(0.0, np.linalg.norm(V_in) ** 2
                            - np.sum(np.diag(V_in) ** 2)))
        w.append(float(V_off / np.linalg.norm(H_kin)))
    _alpha, intercept = np.polyfit(np.log(w), np.log(S), 1)
    assert abs(float(np.exp(intercept)) - 8.13) < 0.005


def test_paper27_ep2c_multi_block_z_range_control():
    """Z-range control: He-like atoms at the Z values the composed specs
    use fall on the dimensionless line to within 10%; combined-fit
    alpha in [2.3, 2.45].  Does NOT build composed blocks -- _row
    constructs a He-like atom from the block's Z_center scalar, so this
    cannot discriminate composed-block structure (cert-2 finding D3).
    """
    from geovac.molecular_spec import lih_spec, h2o_spec, nh3_spec, hf_spec

    def _row(Z, n_max):
        data = build_decomposed_hamiltonians(Z, n_max)
        H_kin = data['H_h1_diag'] + data['H_h1_offdiag']
        H_vee = data['H_vee_full']
        _, _, _, ent = solve_and_entangle(
            H_kin + H_vee, data['configs'], data['n_spatial'])
        S_B = float(ent['von_neumann_entropy'])
        _e, U = np.linalg.eigh(H_kin)
        V_in = U.T @ H_vee @ U
        V_frob = np.linalg.norm(V_in)
        V_diag = np.sqrt(np.sum(np.diag(V_in) ** 2))
        V_off = np.sqrt(max(0.0, V_frob ** 2 - V_diag ** 2))
        return S_B, float(V_off / np.linalg.norm(H_kin))

    S_vals, w_vals = [], []

    # He-like reference.
    for Z in (2.0, 3.0, 4.0, 6.0, 8.0, 10.0):
        S, w = _row(Z, 3)
        S_vals.append(S); w_vals.append(w)

    # Z values drawn from composed 2e single-center blocks, DEDUPED
    # (cert-2 D3: repeated Z added exact-duplicate points inflating
    # the fit) and excluding Z already in the reference set.
    zs = set()
    for spec_fn in (lih_spec, hf_spec, h2o_spec, nh3_spec):
        spec = spec_fn()
        for blk in spec.blocks:
            if blk.n_electrons != 2 or blk.has_h_partner:
                continue
            zs.add(float(blk.Z_center))
    for Zc in sorted(zs - {2.0, 3.0, 4.0, 6.0, 8.0, 10.0}):
        S, w = _row(Zc, 3)
        S_vals.append(S); w_vals.append(w)

    # Combined fit.
    lx = np.log(np.array(w_vals))
    ly = np.log(np.array(S_vals))
    alpha, intercept = np.polyfit(lx, ly, 1)
    pred = alpha * lx + intercept
    ss = np.sum((ly - pred) ** 2)
    st = np.sum((ly - ly.mean()) ** 2)
    r2 = 1.0 - ss / st
    A = float(np.exp(intercept))

    # Combined fit, consistent with the paper's He-like single-variable
    # law (alpha=2.383, A=8.16).  No 'Eq. (multi_fit)' exists in the
    # paper; a phantom citation was removed here (cert-2 D3).
    # Measured 2026-11-26 (/weave tests sweep; extra Z = 5, 7, 9):
    # alpha = 2.37541, A = 7.90206, R^2 = 0.998091, max_rel = 0.08171.
    # Old guard: alpha in (2.30, 2.45), A in (6.5, 9.5), R^2 > 0.99,
    # max_rel < 10% -- it accepted A anywhere in a +-20% band.
    assert abs(alpha - 2.37541) < 5e-5, f'alpha={alpha:.6f}, pinned 2.37541'
    assert abs(A - 7.90206) < 5e-4, f'A={A:.6f}, pinned 7.90206'
    assert abs(r2 - 0.998091) < 5e-6, f'R²={r2:.7f}, pinned 0.998091'

    # Max relative deviation from He-like reference line.
    A_ref, alpha_ref = 8.16, 2.383
    max_rel = 0.0
    for S, w in zip(S_vals, w_vals):
        S_pred = A_ref * w ** alpha_ref
        max_rel = max(max_rel, abs(S_pred - S) / S)
    assert max_rel < 0.10, f'max_rel={max_rel:.4f} exceeds 10%'
    assert abs(max_rel - 0.08171) < 5e-5, f'max_rel={max_rel:.6f}, pinned 0.08171'


def test_paper27_ep2d_z_range_artifact():
    """The 'lone-pair' A offset reproduces on the pure He-like family
    when restricted to the same Z-subset — confirming it is a Z-range
    fit artifact, not a block-type invariant.
    """
    def _row(Z):
        data = build_decomposed_hamiltonians(Z, 3)
        H_kin = data['H_h1_diag'] + data['H_h1_offdiag']
        H_vee = data['H_vee_full']
        _, _, _, ent = solve_and_entangle(
            H_kin + H_vee, data['configs'], data['n_spatial'])
        _e, U = np.linalg.eigh(H_kin)
        V_in = U.T @ H_vee @ U
        V_frob = np.linalg.norm(V_in)
        V_diag = np.sqrt(np.sum(np.diag(V_in) ** 2))
        V_off = np.sqrt(max(0.0, V_frob ** 2 - V_diag ** 2))
        return (float(ent['von_neumann_entropy']),
                float(V_off / np.linalg.norm(H_kin)))

    def _fit(Zs):
        w, S = [], []
        for Z in Zs:
            s, wd = _row(float(Z))
            S.append(s); w.append(wd)
        lx = np.log(np.array(w)); ly = np.log(np.array(S))
        alpha, intercept = np.polyfit(lx, ly, 1)
        return alpha, float(np.exp(intercept))

    # Lone-pair Z-set (Z=5,6,7) on the pure He-like family.
    alpha_lp, A_lp = _fit([5, 6, 7])
    # Core Z-set (Z=2,3,4,6,7,8,9,10).
    alpha_co, A_co = _fit([2, 3, 4, 6, 7, 8, 9, 10])

    # Must reproduce EP-2c split: core A ~7.8, lone-pair A ~4.7,
    # difference near 40%.
    # Measured 2026-11-26 (/weave tests sweep): A_lp = 4.75268,
    # A_co = 8.00814, A_co/A_lp = 1.68497, offset (A_co-A_lp)/A_co = 0.40652;
    # alpha_lp = 2.24245, alpha_co = 2.37692.  Old guard: each A within 5%
    # of 4.73 / 8.04 and the offset in (0.35, 0.48) -- it accepted a ratio
    # anywhere in 1.54..1.92.  The paper states only "40%" (Methodological
    # robustness (a)); 4.73 / 8.04 were the test's own earlier values.
    assert abs(A_lp - 4.75268) < 5e-4, f'A_lp={A_lp:.6f}, pinned 4.75268'
    assert abs(A_co - 8.00814) < 5e-4, f'A_co={A_co:.6f}, pinned 8.00814'
    assert abs(A_co / A_lp - 1.68497) < 1e-4, \
        f'A_co/A_lp={A_co / A_lp:.6f}, pinned 1.68497'
    assert abs((A_co - A_lp) / A_co - 0.40) < 0.0075, \
        'Z-range fit offset on He-like family should round to the paper 40%'
    assert abs(alpha_lp - 2.24245) < 5e-5 and abs(alpha_co - 2.37692) < 5e-5, \
        f'alpha_lp={alpha_lp:.6f}, alpha_co={alpha_co:.6f}'
    # Exponent drift: core range has lower-Z samples → higher alpha.
    assert alpha_co > alpha_lp + 0.05, \
        f'alpha should decrease with Z: core={alpha_co:.3f}, lp={alpha_lp:.3f}'


def test_paper27_ep2g_universal_w_over_delta():
    """(w_dim / delta) collapses single-center and bond data.

    Single-center He-like Z in {2..10}: fit S = A * (w/delta)^gamma.
    Expected gamma ~ 2.1, A ~ 0.1, R^2 > 0.99.
    """
    Zs = [2.0, 3.0, 4.0, 6.0, 8.0, 10.0]
    ratios, Ss = [], []
    for Z in Zs:
        data = build_decomposed_hamiltonians(Z, 3)
        H_kin = data['H_h1_diag'] + data['H_h1_offdiag']
        H_vee = data['H_vee_full']
        _, _, _, ent = solve_and_entangle(
            H_kin + H_vee, data['configs'], data['n_spatial'])
        Ss.append(float(ent['von_neumann_entropy']))
        e, U = np.linalg.eigh(H_kin)
        V_in = U.T @ H_vee @ U
        V_frob = np.linalg.norm(V_in)
        V_diag = np.sqrt(np.sum(np.diag(V_in) ** 2))
        V_off = np.sqrt(max(0.0, V_frob ** 2 - V_diag ** 2))
        kin_frob = np.linalg.norm(H_kin)
        e_sort = np.sort(e)
        delta = float(abs(e_sort[1] - e_sort[0]) / kin_frob)
        w = float(V_off / kin_frob)
        ratios.append(w / delta)

    lx = np.log(np.array(ratios))
    ly = np.log(np.array(Ss))
    gamma, logA = np.polyfit(lx, ly, 1)
    pred = gamma * lx + logA
    r2 = 1 - np.sum((ly - pred) ** 2) / np.sum((ly - ly.mean()) ** 2)
    A = float(np.exp(logA))

    # Paper 27 Eq. (pred2_universal): gamma ~ 2.1-2.4 depending on Z-range,
    # A ~ 0.1-0.2, R^2 > 0.99 (tight single-center curve).
    # This 6-point Z in {2..10} fit gives gamma~2.37, A~0.17.
    assert 2.0 < gamma < 2.5, f'gamma={gamma:.3f} out of range'
    assert 0.10 < A < 0.25, f'A={A:.4f} out of range'
    assert r2 > 0.99, f'R^2={r2:.4f} too loose'


def test_paper27_ep2h_nmax_residue_persists():
    """gamma(n_max) decreases monotonically but does NOT reach 2.

    Z in {2,3,4,6,10} at n_max in {2,3,4} gives gamma(2)>gamma(3)>gamma(4)
    with gamma(4) > 2.1 — finite-basis residue persists.
    """
    def _row(Z, n_max):
        data = build_decomposed_hamiltonians(Z, n_max)
        H_kin = data['H_h1_diag'] + data['H_h1_offdiag']
        H_vee = data['H_vee_full']
        _, _, _, ent = solve_and_entangle(
            H_kin + H_vee, data['configs'], data['n_spatial'])
        e, U = np.linalg.eigh(H_kin)
        V_in = U.T @ H_vee @ U
        V_frob = np.linalg.norm(V_in)
        V_diag = np.sqrt(np.sum(np.diag(V_in) ** 2))
        V_off = np.sqrt(max(0.0, V_frob ** 2 - V_diag ** 2))
        kin = np.linalg.norm(H_kin)
        e_sort = np.sort(e)
        return (float(ent['von_neumann_entropy']),
                float(V_off / kin),
                float(abs(e_sort[1] - e_sort[0]) / kin))

    Zs = [2.0, 3.0, 4.0, 6.0, 10.0]
    gammas = {}
    for n_max in (2, 3, 4):
        ratios, Ss = [], []
        for Z in Zs:
            S, w, d = _row(Z, n_max)
            ratios.append(w / d); Ss.append(S)
        gamma, _ = np.polyfit(np.log(ratios), np.log(Ss), 1)
        gammas[n_max] = float(gamma)

    # Monotonic decrease.
    assert gammas[2] > gammas[3] > gammas[4], \
        f'gamma not monotone: {gammas}'
    # But does NOT reach 2 even at n_max=4.
    assert gammas[4] > 2.1, \
        f'gamma(n_max=4) = {gammas[4]:.3f} unexpectedly reached 2'
    # Drift magnitude.
    assert gammas[2] - gammas[4] > 0.2, \
        f'gamma drift {gammas[2] - gammas[4]:.3f} smaller than expected'


def test_paper27_ep2i_gamma_asymptote():
    """Local slope gamma(Z=15->30) sits BELOW 2 at every n_max and descends
    (the GLOBAL-window exponents are the ones approaching 2 from above;
    Paper 27 warns the two columns must not be conflated).

    The global-window fit gamma exceeds 2 (finite-basis residue); the
    LOCAL slope at large Z converges to 2 from above, with a mild
    n_max downshift.
    """
    def _row(Z, n_max):
        data = build_decomposed_hamiltonians(Z, n_max)
        H_kin = data['H_h1_diag'] + data['H_h1_offdiag']
        H_vee = data['H_vee_full']
        _, _, _, ent = solve_and_entangle(
            H_kin + H_vee, data['configs'], data['n_spatial'])
        e, U = np.linalg.eigh(H_kin)
        V_in = U.T @ H_vee @ U
        V_frob = np.linalg.norm(V_in)
        V_diag = np.sqrt(np.sum(np.diag(V_in) ** 2))
        V_off = np.sqrt(max(0.0, V_frob ** 2 - V_diag ** 2))
        kin = np.linalg.norm(H_kin)
        e_sort = np.sort(e)
        S = float(ent['von_neumann_entropy'])
        w_over_d = float(V_off / kin) / float(abs(e_sort[1] - e_sort[0]) / kin)
        return S, w_over_d

    for n_max in (2, 3, 4):
        S15, w15 = _row(15.0, n_max)
        S30, w30 = _row(30.0, n_max)
        local_slope = (np.log(S30) - np.log(S15)) / (np.log(w30) - np.log(w15))
        # The paper's fifth headline is 'below RS 2': the upper bound
        # sits AT 2.0 (cert-2 finding D2: the old 2.05 ceiling admitted
        # a sign flip of the below-2 headline).
        assert 1.9 < local_slope < 2.0, \
            f'n_max={n_max} local slope = {local_slope:.4f} not below 2'

    # Verify monotonic n_max downshift.
    slopes = []
    for n_max in (2, 3, 4):
        S15, w15 = _row(15.0, n_max)
        S30, w30 = _row(30.0, n_max)
        slopes.append((np.log(S30) - np.log(S15)) /
                      (np.log(w30) - np.log(w15)))
    assert slopes[0] > slopes[1] > slopes[2], \
        f'n_max trend not monotone: {slopes}'


def test_paper27_ep2l_nmax5_below_two():
    """Local slope (Z=15->30) at n_max=5 lies BELOW 2 (1.959 measured),
    confirming the asymptotic gamma_infinity is sub-2.
    """
    def _row(Z, n_max):
        data = build_decomposed_hamiltonians(Z, n_max)
        H_kin = data['H_h1_diag'] + data['H_h1_offdiag']
        H_vee = data['H_vee_full']
        _, _, _, ent = solve_and_entangle(
            H_kin + H_vee, data['configs'], data['n_spatial'])
        e, U = np.linalg.eigh(H_kin)
        V_in = U.T @ H_vee @ U
        V_frob = np.linalg.norm(V_in)
        V_diag = np.sqrt(np.sum(np.diag(V_in) ** 2))
        V_off = np.sqrt(max(0.0, V_frob ** 2 - V_diag ** 2))
        kin = np.linalg.norm(H_kin)
        e_sort = np.sort(e)
        return (float(ent['von_neumann_entropy']),
                float(V_off / kin) / float(abs(e_sort[1] - e_sort[0]) / kin))

    S15, w15 = _row(15.0, 5)
    S30, w30 = _row(30.0, 5)
    slope = (np.log(S30) - np.log(S15)) / (np.log(w30) - np.log(w15))
    # Measured 1.959; constrain to [1.94, 1.99] to lock the sub-2 asymptote.
    assert 1.94 < slope < 1.99, f'n_max=5 local slope = {slope:.4f} out of range'


def test_paper27_ep2n_be_analytical_degenerate_pt():
    """Be 3x3 analytical degenerate-PT matches: GS dominantly 2s^2,
    occupations (2.000, 1.899, 0.034, 0.034, 0.034), S_full = 0.821 nats."""
    from geovac.entanglement_drivers.be_analytical import (
        diag_E_for_pair, two_e_int_singlet_pair,
    )
    Z = 4
    s2 = (2, 0, 0); p_m = (2, 1, -1); p_0 = (2, 1, 0); p_p = (2, 1, +1)
    E_A = diag_E_for_pair(s2, s2)
    E_B = diag_E_for_pair(p_0, p_0)
    E_C = diag_E_for_pair(p_m, p_p)
    V_AB = two_e_int_singlet_pair(s2, s2, p_0, p_0, Z)
    V_AC = np.sqrt(2.0) * two_e_int_singlet_pair(s2, s2, p_m, p_p, Z)
    V_BC = np.sqrt(2.0) * two_e_int_singlet_pair(p_0, p_0, p_m, p_p, Z)
    H_eff = np.array([[E_A, V_AB, V_AC],
                      [V_AB, E_B, V_BC],
                      [V_AC, V_BC, E_C]])
    eigs, vecs = np.linalg.eigh(H_eff)
    gs = vecs[:, 0]
    # Dominant 2s^2: |c_A| > 0.95.
    assert abs(gs[0]) > 0.95, f'GS should be dominantly 2s^2, c_A={gs[0]:.3f}'
    # Spatial 1-RDM diagonal occupations
    occ = np.array([2.0, 2 * gs[0]**2, gs[2]**2,
                    2 * gs[1]**2, gs[2]**2])
    # Pin the analytical occupations (paper: 2.000, 1.899, 0.034,
    # 0.034, 0.034).  The former occ.sum() == 4 assert was an algebraic
    # tautology -- 2 + 2|gs|^2 = 4 for ANY normalized vector (cert-2).
    assert occ[1] == pytest.approx(1.899, abs=1e-3)
    # A 1S state has equal 2p_{-1}, 2p_0, 2p_{+1} occupations
    # (|c_C|^2 = 2|c_B|^2).  The pre-2026-08-29 Gaunt sign error broke
    # this (0.020 / 0.037 / 0.020).
    assert occ[3] == pytest.approx(0.034, abs=1e-3)
    assert occ[2] == pytest.approx(occ[3], abs=1e-10)
    assert occ[4] == pytest.approx(occ[3], abs=1e-10)
    p = occ / occ.sum()
    p_pos = p[p > 1e-14]
    S_full = float(-np.sum(p_pos * np.log(p_pos)))
    # Analytical S_full = 0.821 nats.
    assert S_full == pytest.approx(0.821, abs=1e-3), f'S_full = {S_full:.4f}'


def test_paper26_27_consistency_z_scaling():
    """Paper 26's S(Z) ~ Z^-2.56 reproduces from Paper 27's machinery.

    Verifies that Paper 27 Sec VI.B subsumes Paper 26 Sec III's
    isoelectronic scaling at n_max=4 (Paper 26's setting).
    """
    Zs = [2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0, 9.0, 10.0]
    Ss = []
    for Z in Zs:
        data = build_decomposed_hamiltonians(Z, 4)
        H = data['H_h1_diag'] + data['H_h1_offdiag'] + data['H_vee_full']
        _, _, _, ent = solve_and_entangle(H, data['configs'], data['n_spatial'])
        Ss.append(float(ent['von_neumann_entropy']))
    lx = np.log(np.array(Zs)); ly = np.log(np.array(Ss))
    alpha_Z, _ = np.polyfit(lx, ly, 1)
    # Paper 26 Eq. (scaling): S ~ Z^-2.56.
    # Our reproduction at n_max=4 should agree to within 0.05.
    assert -2.65 < alpha_Z < -2.45, \
        f'alpha_Z={alpha_Z:.3f} out of range for Paper 26 reproduction'


@pytest.mark.slow
def test_paper27_commutator_saturates_not_vanishes():
    """||[H1, V_ee]|| / ||V_ee|| does not decrease to zero with n_max."""
    from geovac.entanglement_drivers.energy_graph import characterize

    r3 = characterize(3)[0]['h1_vs_v']
    r4 = characterize(4)[0]['h1_vs_v']

    # Both well above floating-point zero; basis extension from
    # n_max=3 to n_max=4 decreases the relative commutator by less
    # than 2 percentage points — the decrease is not consistent with
    # vanishing in the CBS limit.
    c3 = r3['relative_commutator_norm']
    c4 = r4['relative_commutator_norm']
    assert c3 > 0.05 and c4 > 0.05, \
        'commutator should be > 5% at both n_max'
    assert abs(c3 - c4) < 0.02, \
        'commutator should saturate (two-sided; cert-2 N6)'


def test_paper27_proposition_nondegeneracy_qualifier():
    """N >= 3 atoms (Li, Be) on the bare GeoVac S^3 graph have degenerate
    or quasi-degenerate H_1 ground states (n=2 hydrogenic shell + open-shell
    coupling), so S_kin > 0.  Validates that Paper 27 Section II's
    non-degeneracy clause is essential -- the operator-theoretic floor
    S_kin = 0 is a 2-electron (and closed-shell, gapped) statement, not a
    universal feature of the graph basis.

    Reproduces debug/data/ep2j_li_be_extension.json.
    """
    from geovac.entanglement_drivers.li_be_extension import run_atom

    li = run_atom(Z=3, n_e=3, ms_target=+0.5, ml_target=0,
                  label='Li (test)', n_max=3)
    be = run_atom(Z=4, n_e=4, ms_target=0.0, ml_target=0,
                  label='Be (test)', n_max=3)

    # Both fail the EP-1 floor: S_kin is well above the 2e floating-point
    # noise floor (~1e-14 in EP-1) because the graph H_1 ground state is
    # not strictly non-degenerate at N >= 3.
    assert abs(li['S_kin'] - 0.637) < 0.02, (  # paper: 0.637 nats
        f'Li S_kin={li["S_kin"]:.3e} unexpectedly small; '
        'open-shell quasi-degeneracy should give S_kin >> noise floor')
    assert abs(be['S_kin'] - 1.23) < 0.02, (  # paper: 1.23 nats
        f'Be S_kin={be["S_kin"]:.3e} unexpectedly small; '
        'closed-shell n=2 hydrogenic shell degeneracy in graph H_1 '
        'should give S_kin >> noise floor')

    # And Be H_1 ground state is exactly degenerate (the 2s/2p shell).
    assert be['gs_degeneracy_kin'] == 3, (
        f'Be H_1 gs_degeneracy={be["gs_degeneracy_kin"]} expected == 3 '
        'from hydrogenic n=2 shell degeneracy')
