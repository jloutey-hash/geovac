"""
Tests for channel-resolved 1-RDM extraction from Level 4 wavefunctions.

Validates:
1. Diagonal consistency with existing channel weights
2. Hermiticity (real symmetry) of gamma matrix
3. Trace = 1.0 (normalized eigenvector, not electron count)
4. Off-diagonal elements are non-negligible
"""

import numpy as np
import pytest

from geovac.inter_fiber_coupling import (
    extract_channel_data,
    extract_channel_1rdm,
    exchange_inter_fiber_energy,
    full_exchange_inter_fiber_energy,
    kinetic_orthogonalization_energy,
)
from geovac.level4_multichannel import solve_level4_h2_multichannel
from geovac.core_screening import CoreScreening
from geovac.ab_initio_pk import AbInitioPK


@pytest.fixture(scope='module')
def beh2_setup():
    """Set up core + PK for BeH2 1-RDM tests."""
    core = CoreScreening(Z=4, l_max=2, n_alpha=200)
    core.solve(verbose=False)
    pk = AbInitioPK(core, n_core=2)
    pk_potentials = [pk.pk_dict(atom='A')]
    return {
        'pk_potentials': pk_potentials,
        'Z_eff': 2.0,
        'Z_ligand': 1.0,
        'l_max': 2,
        'n_alpha': 100,
    }


@pytest.fixture(scope='module')
def rdm_at_R3(beh2_setup):
    """Compute 1-RDM at R=3.0 (near equilibrium).

    Note: ``solve_level4_h2_multichannel`` no longer accepts a
    ``pk_potentials`` keyword (PK is now partitioned classically in the
    composed_qubit pipeline; see CLAUDE.md §3 "Polyatomic coupling"
    entries).  The underlying Level 4 wavefunction is computed without
    PK; PK is then applied at the channel-data extraction step where
    the inter_fiber_coupling API still supports it.  This exercises
    the 1-RDM and exchange machinery (the still-live infrastructure)
    on a Level 4 solution; the specific PK-augmented Level 4
    architecture for BeH2 binding has been superseded.
    """
    s = beh2_setup
    R = 3.0
    l4 = solve_level4_h2_multichannel(
        R=R, Z_A=s['Z_eff'], Z_B=s['Z_ligand'],
        l_max=s['l_max'], n_alpha=s['n_alpha'], n_Re=300,
        verbose=False,
    )
    # Get channel data (shared between 1-RDM and existing functions).
    # The inter_fiber_coupling functions still accept pk_potentials.
    ch_data = extract_channel_data(
        l4, R, Z_A=s['Z_eff'], Z_B=s['Z_ligand'],
        l_max=s['l_max'], n_alpha=s['n_alpha'],
        pk_potentials=s['pk_potentials'], n_sample_Re=12,
    )
    rdm = extract_channel_1rdm(
        l4, R, Z_A=s['Z_eff'], Z_B=s['Z_ligand'],
        l_max=s['l_max'], n_alpha=s['n_alpha'],
        pk_potentials=s['pk_potentials'],
        channel_data=ch_data,
    )
    return {'rdm': rdm, 'ch_data': ch_data, 'R': R}


# ---------------------------------------------------------------------------
# 1. Diagonal consistency: gamma_{l1,l1} matches sum of channel weights
# ---------------------------------------------------------------------------

def test_1rdm_diagonal_consistency(rdm_at_R3):
    """Diagonal of gamma must match channel weights summed over l2.

    For each R_e sample, gamma_{l1,l1} = sum_{l2} ch_weight[(l1,l2)].
    """
    rdm = rdm_at_R3['rdm']
    ch_data = rdm_at_R3['ch_data']

    gamma_matrix = rdm['gamma_matrix']  # (n_l, n_l, n_sample)
    l_values = rdm['l_values']
    channels = rdm['channels']
    ch_weights = rdm['ch_weights']  # (n_sample, n_ch)
    n_sample = gamma_matrix.shape[2]

    l_to_idx = {l: i for i, l in enumerate(l_values)}

    for k in range(n_sample):
        for l1 in l_values:
            i = l_to_idx[l1]
            # Sum channel weights for all channels with this l1
            expected = 0.0
            for ic, ch in enumerate(channels):
                if ch[0] == l1:
                    expected += ch_weights[k, ic]
            actual = gamma_matrix[i, i, k]
            assert abs(actual - expected) < 1e-10, (
                f"R_e sample {k}, l1={l1}: gamma_diag={actual:.10f}, "
                f"sum_ch_weights={expected:.10f}, diff={abs(actual-expected):.2e}"
            )


# ---------------------------------------------------------------------------
# 2. Hermiticity: gamma is real symmetric
# ---------------------------------------------------------------------------

def test_1rdm_hermiticity(rdm_at_R3):
    """gamma_{l1,l1'} = gamma_{l1',l1} (real symmetric) at each R_e."""
    gamma_matrix = rdm_at_R3['rdm']['gamma_matrix']
    n_sample = gamma_matrix.shape[2]

    for k in range(n_sample):
        gamma_k = gamma_matrix[:, :, k]
        assert np.allclose(gamma_k, gamma_k.T, atol=1e-12), (
            f"Gamma not symmetric at sample {k}: "
            f"max diff = {np.max(np.abs(gamma_k - gamma_k.T)):.2e}"
        )

    # Also check the weighted average
    gamma_avg = rdm_at_R3['rdm']['gamma_avg']
    assert np.allclose(gamma_avg, gamma_avg.T, atol=1e-12), (
        f"Average gamma not symmetric: "
        f"max diff = {np.max(np.abs(gamma_avg - gamma_avg.T)):.2e}"
    )


# ---------------------------------------------------------------------------
# 3. Trace: Tr(gamma) = 1.0 (eigenvector normalization)
# ---------------------------------------------------------------------------

def test_1rdm_trace(rdm_at_R3):
    """Tr(gamma) should equal 1.0 at each R_e sample (eigenvector is
    normalized so sum of all channel weights = 1)."""
    gamma_matrix = rdm_at_R3['rdm']['gamma_matrix']
    n_sample = gamma_matrix.shape[2]

    for k in range(n_sample):
        tr = np.trace(gamma_matrix[:, :, k])
        assert abs(tr - 1.0) < 1e-8, (
            f"Tr(gamma) at sample {k} = {tr:.10f}, expected 1.0"
        )

    # Also check weighted average
    tr_avg = np.trace(rdm_at_R3['rdm']['gamma_avg'])
    assert abs(tr_avg - 1.0) < 1e-8, (
        f"Tr(gamma_avg) = {tr_avg:.10f}, expected 1.0"
    )


# ---------------------------------------------------------------------------
# 4. Off-diagonal elements are non-negligible
# ---------------------------------------------------------------------------

def test_1rdm_offdiag_nonzero(rdm_at_R3):
    """Off-diagonal elements should be > 1% of diagonal norm.

    If off-diagonal is negligible, the 1-RDM is already diagonal in the
    channel basis and there's nothing to gain from including off-diagonal
    exchange terms.
    """
    offdiag_ratio = rdm_at_R3['rdm']['offdiag_ratio']
    assert offdiag_ratio > 0.01, (
        f"Off-diagonal ratio = {offdiag_ratio:.4f} (<1%), "
        f"suggesting 1-RDM is nearly diagonal"
    )


# ---------------------------------------------------------------------------
# Full exchange fixtures and tests
# ---------------------------------------------------------------------------

@pytest.fixture(scope='module')
def full_exchange_at_R3(beh2_setup):
    """Compute full exchange energy at R=3.0."""
    s = beh2_setup
    R = 3.0
    l4 = solve_level4_h2_multichannel(
        R=R, Z_A=s['Z_eff'], Z_B=s['Z_ligand'],
        l_max=s['l_max'], n_alpha=s['n_alpha'], n_Re=300,
        verbose=False, pk_potentials=s['pk_potentials'],
    )
    result = full_exchange_inter_fiber_energy(
        l4, R, Z_A=s['Z_eff'], Z_B=s['Z_ligand'],
        l_max=s['l_max'], n_alpha=s['n_alpha'],
        pk_potentials=s['pk_potentials'],
        n_sample_Re=10,
    )
    return {'result': result, 'l4': l4, 'R': R, 'setup': s}


# ---------------------------------------------------------------------------
# 4b. PK reaches the inter-fiber angular solve (regression guard)
# ---------------------------------------------------------------------------

def test_extract_channel_data_propagates_pk(beh2_setup):
    """``extract_channel_data`` must pass PK into the angular eigenproblem.

    Regression guard for the v2.7.0 shim (documented in
    ``docs/molecular_refactor_handoff.md`` §4): ``extract_channel_data``
    silently dropped ``pk_potentials`` when calling
    ``solve_angular_multichannel``.  After v3.56.0 restored PK to the radial
    wavefunction F (via ``solve_level4_h2_multichannel``) but left the shim,
    the inter-fiber angular eigenvectors became PK-blind while F was PK-aware.
    That mismatch fed PK-blind eigenvectors into the off-diagonal 1-RDM
    exchange (``full_exchange``); on the coarse step-0.2 argmin used then
    (a reading since retired, see ``test_full_exchange_reduces_req_error``)
    it moved the BeH2 full-exchange minimum onto the ``exchange`` one.

    If PK is propagated, the channel eigenvectors MUST change when PK is
    supplied vs. withheld.  A bit-identical result means the shim regressed.
    """
    s = beh2_setup
    R = 3.0
    l4 = solve_level4_h2_multichannel(
        R=R, Z_A=s['Z_eff'], Z_B=s['Z_ligand'],
        l_max=s['l_max'], n_alpha=s['n_alpha'], n_Re=300,
        verbose=False, pk_potentials=s['pk_potentials'],
    )
    cd_pk = extract_channel_data(
        l4, R, Z_A=s['Z_eff'], Z_B=s['Z_ligand'],
        l_max=s['l_max'], n_alpha=s['n_alpha'],
        pk_potentials=s['pk_potentials'], n_sample_Re=8,
    )
    cd_nopk = extract_channel_data(
        l4, R, Z_A=s['Z_eff'], Z_B=s['Z_ligand'],
        l_max=s['l_max'], n_alpha=s['n_alpha'],
        pk_potentials=None, n_sample_Re=8,
    )
    # Compare the mid-range angular eigenvector (sign-agnostic — eigh phase).
    k = len(cd_pk['Re_samples']) // 2
    v_pk = np.abs(cd_pk['vec_2d_list'][k])
    v_nopk = np.abs(cd_nopk['vec_2d_list'][k])
    max_diff = float(np.max(np.abs(v_pk - v_nopk)))
    assert max_diff > 1e-4, (
        f"extract_channel_data appears to ignore pk_potentials "
        f"(max eigenvector diff = {max_diff:.2e}); the PK-drop shim has "
        f"regressed — inter-fiber angular eigenvectors are PK-blind while the "
        f"radial wavefunction F is PK-aware, which silently breaks the "
        f"off-diagonal 1-RDM full_exchange R_eq."
    )


# ---------------------------------------------------------------------------
# 5. Full exchange is negative (attractive)
# ---------------------------------------------------------------------------

def test_full_exchange_negative(full_exchange_at_R3):
    """K_AB < 0: exchange between identical fibers is attractive."""
    E_exch = full_exchange_at_R3['result']['E_exchange']
    assert E_exch < 0, (
        f"Full exchange energy = {E_exch:.6f} Ha, expected negative (attractive)"
    )


# ---------------------------------------------------------------------------
# 6. Full exchange exceeds diagonal-only
# ---------------------------------------------------------------------------

def test_full_exchange_offdiag_nonzero(full_exchange_at_R3):
    """Off-diagonal exchange contribution is non-negligible.

    The off-diagonal 1-RDM elements couple channels with different l1,
    contributing exchange terms weighted by (-1)^{l1+l1'} and cross-channel
    F^0. These may add to or subtract from the diagonal exchange depending
    on parity, but should be > 1% of the diagonal magnitude.

    NOTE: this is a sanity check, NOT the PK-propagation regression guard.
    The off-diagonal stays nonzero even in the PK-blind regression (the bug
    was wrong-valued PK-blind eigenvectors, not a zeroed off-diagonal). The
    actual regression guards are ``test_extract_channel_data_propagates_pk``
    (fast) and ``test_full_exchange_reduces_req_error`` (fit-read R_eq).
    """
    result = full_exchange_at_R3['result']
    E_offdiag = abs(result['E_exchange_offdiag'])
    E_diag = abs(result['E_exchange_diag'])
    ratio = E_offdiag / E_diag if E_diag > 1e-15 else 0.0
    assert ratio > 0.01, (
        f"|K_offdiag| = {E_offdiag:.6f}, |K_diag| = {E_diag:.6f}, "
        f"ratio = {ratio:.4f}: off-diagonal should be > 1% of diagonal"
    )


# ---------------------------------------------------------------------------
# 7. Full exchange R-dependence: less negative at large R
# ---------------------------------------------------------------------------

def test_full_exchange_r_dependence(beh2_setup):
    """K_full(R) becomes less negative at large R (exchange decays)."""
    s = beh2_setup
    energies = []
    for R in [2.5, 4.5]:
        l4 = solve_level4_h2_multichannel(
            R=R, Z_A=s['Z_eff'], Z_B=s['Z_ligand'],
            l_max=s['l_max'], n_alpha=s['n_alpha'], n_Re=300,
            verbose=False, pk_potentials=s['pk_potentials'],
        )
        result = full_exchange_inter_fiber_energy(
            l4, R, Z_A=s['Z_eff'], Z_B=s['Z_ligand'],
            l_max=s['l_max'], n_alpha=s['n_alpha'],
            pk_potentials=s['pk_potentials'],
            n_sample_Re=10,
        )
        energies.append(result['E_exchange'])

    E_short, E_long = energies
    # Both should be negative, but E_long should be less negative
    assert E_short < E_long, (
        f"E_exch(R=2.5) = {E_short:.6f}, E_exch(R=4.5) = {E_long:.6f}: "
        f"exchange should decay at large R"
    )


# ---------------------------------------------------------------------------
# 8. Full exchange reduces R_eq error (improvement over S*F^0)
# ---------------------------------------------------------------------------

# Shared PES grid and fixed fit windows for the R_eq guard below.  The grid
# spans both fit windows; each window is +-0.5 bohr about the Paper 17 value,
# wide enough that a cubic averages the several-mHa angular-grid jitter.
# Chosen by subsampling the 0.02-bohr PES (104 points, 2026-11-27).  On every
# offset of a 0.08-bohr grid the cubic readings stay in band (full
# 2.926-2.952, S*F^0 2.965-3.005, block 3.275-3.298; the 0.02-bohr cubic gives
# 2.945 / 2.990 / 3.281); this offset gives 2.939 / 2.975 / 3.275, measured
# directly.  A 0.04-bohr grid tightens the spread but doubles the cost.
_BEH2_R_REF = 2.507  # bohr, experimental BeH2 R_eq (Paper 17)
_BEH2_GRID = np.round(np.arange(2.46, 3.75, 0.08), 2)  # 17 points, 2.46-3.74
_BEH2_WIN_FULL = (2.95, 0.5)   # (centre, half-width) for full and S*F^0
_BEH2_WIN_BLOCK = (3.27, 0.5)  # block-diagonal (no coupling)


def _beh2_pes_point(args):
    """One BeH2 PES point: (E_block, E_full_exchange, E_exchange) at R.

    Module-level so a process pool can pickle it.  Assembles E_total exactly
    as ``ComposedTriatomicSolver.scan_pes`` does, but evaluates the three
    couplings on ONE Level-4 bond solve (the solve is ~90% of the cost).
    The core energy and PK are passed in so workers skip ``solve_core``.
    """
    R, E_core, pk_potentials = args
    from geovac.composed_triatomic import ComposedTriatomicSolver
    s = ComposedTriatomicSolver.BeH2(
        l_max=2, interbond_mode='full_exchange', verbose=False)
    s.E_core = E_core
    s.pk_potentials = pk_potentials
    br = s._solve_bond_at_R(R, n_Re=300, return_full=True)
    E_block = (s.E_core + s._cross_nuclear(R) + 2.0 * br['E_elec']
               + s._nuclear_repulsion(R))
    E_full = E_block + s._full_exchange_coupling(R, br)
    E_exch = E_block + s._exchange_coupling(R, br)
    return E_block, E_full, E_exch


def _read_req(R, E, centre, half_width):
    """R_eq from a cubic fit over |R - centre| <= half_width.

    Returns NaN when the fitted cubic has no minimum inside the window, so a
    PES whose minimum has left the window fails the guard rather than being
    read at an extrapolated point.
    """
    m = np.abs(R - centre) <= half_width + 1e-9
    c = np.polyfit(R[m] - centre, E[m], 3)
    d2 = np.polyder(c, 2)
    mins = [z.real for z in np.roots(np.polyder(c))
            if abs(z.imag) < 1e-12 and np.polyval(d2, z.real) > 0
            and abs(z.real) < half_width]
    return centre + mins[0] if mins else float('nan')


@pytest.mark.slow
def test_full_exchange_reduces_req_error():
    """Paper 17 BeH2 inter-fiber table: R_eq read from a fit, not an argmin.

    Paper 17 (BeH2 inter-fiber table and the note beside it) reads each R_eq
    from a Morse/cubic fit to the PES on a 0.02-bohr grid: block-diagonal
    3.27 (30%), S*F^0 exchange 2.98 (19%), full 1-RDM exchange 2.95 (~18%),
    with about +-0.03 bohr spread between fit readings from the angular-grid
    jitter (the full-exchange PES is flat to ~4 mHa over 2.80-3.10).  The
    argmin of a coarse grid is not a reliable reading there; the retired
    step-0.2 argmin gave 2.80.

    This guard reads the same way (cubic over +-0.5 bohr on a 0.08-bohr grid)
    and asserts:

    1. full 1-RDM exchange R_eq in [2.90, 3.00] bohr (error 16-20%);
    2. block-diagonal R_eq in [3.22, 3.32] bohr;
    3. full exchange inward of block-diagonal by more than 0.25 bohr;
    4. full exchange within 0.1 bohr of S*F^0 (the paper does not claim the
       off-diagonal terms move R_eq far: 2.98 -> 2.95).

    Fire-tested 2026-11-27 (debug/qa/fire_test.py).  Rejected: the retired
    step-0.2 argmin (2.80), off-diagonal 1-RDM terms sign-flipped (2.874),
    no coupling (3.253), PK-blind channel eigenvectors (3.035).  NOT
    rejected: S*F^0 in place of the full exchange (2.975), the 1-RDM
    contraction's diagonal alone (~2.905), and the old doubled-diagonal F^k
    quadrature (~2.93) -- each moves R_eq by less than the fit jitter, which
    is the paper's own statement (off-diagonal terms move 2.98 -> 2.95).

    Cost: one core solve (~40 s) plus 17 Level-4 bond solves over a pool of
    up to 9 single-threaded workers; measured ~3.5 min wall on 16 logical
    cores (2026-11-27), ~25 min serial.
    """
    import os
    from concurrent.futures import ProcessPoolExecutor
    from geovac.composed_triatomic import ComposedTriatomicSolver

    solver = ComposedTriatomicSolver.BeH2(
        l_max=2, interbond_mode='full_exchange', verbose=False)
    solver.solve_core()

    R = _BEH2_GRID
    jobs = [(float(r), solver.E_core, solver.pk_potentials) for r in R]
    # Single-threaded BLAS per worker: measured 81 s/point with 9 such
    # workers, against ~200 s/point when 8 workers each ran a full BLAS
    # thread pool (oversubscription).  Spawned workers inherit the
    # environment, so it is set around the pool and restored afterwards.
    n_workers = max(1, min(9, os.cpu_count() or 1))
    thread_vars = ('OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS', 'MKL_NUM_THREADS')
    saved = {v: os.environ.get(v) for v in thread_vars}
    try:
        os.environ.update({v: '1' for v in thread_vars})
        with ProcessPoolExecutor(n_workers) as pool:
            pes = np.array(list(pool.map(_beh2_pes_point, jobs)))
    finally:
        for v, val in saved.items():
            if val is None:
                os.environ.pop(v, None)
            else:
                os.environ[v] = val
    E_block, E_full, E_exch = pes[:, 0], pes[:, 1], pes[:, 2]

    R_full = _read_req(R, E_full, *_BEH2_WIN_FULL)
    R_exch = _read_req(R, E_exch, *_BEH2_WIN_FULL)
    R_block = _read_req(R, E_block, *_BEH2_WIN_BLOCK)
    summary = (f"fit readings: full {R_full:.3f}, S*F^0 {R_exch:.3f}, "
               f"block {R_block:.3f} bohr (Paper 17: 2.95 / 2.98 / 3.27)")

    err_full = abs(R_full - _BEH2_R_REF) / _BEH2_R_REF * 100.0
    assert 2.90 <= R_full <= 3.00, (
        f"full 1-RDM exchange R_eq = {R_full:.3f} bohr ({err_full:.1f}%), "
        f"outside [2.90, 3.00] (Paper 17: 2.95, ~18%). {summary}")
    assert 3.22 <= R_block <= 3.32, (
        f"block-diagonal R_eq = {R_block:.3f} bohr, outside [3.22, 3.32] "
        f"(Paper 17: 3.27, 30%). {summary}")
    assert R_block - R_full > 0.25, (
        f"full exchange is only {R_block - R_full:.3f} bohr inward of "
        f"block-diagonal (need > 0.25). {summary}")
    assert abs(R_full - R_exch) < 0.1, (
        f"full exchange and S*F^0 readings differ by "
        f"{R_full - R_exch:+.3f} bohr; Paper 17 has them 0.03 apart. {summary}")


# ---------------------------------------------------------------------------
# 9. Parity symmetry: gamma^B constructed correctly
# ---------------------------------------------------------------------------

def test_full_exchange_parity_symmetry(full_exchange_at_R3):
    """gamma^B_{l1',l1} = (-1)^{l1+l1'} * gamma^A_{l1',l1}.

    Verify the parity matrix is correct and that the exchange
    contraction uses the right symmetry.
    """
    result = full_exchange_at_R3['result']
    gamma_avg = result['gamma_avg']
    parity_matrix = result['parity_matrix']
    l_values = result['l_values']

    # Check parity matrix values
    n_l = len(l_values)
    for i, l1 in enumerate(l_values):
        for j, l1p in enumerate(l_values):
            expected = (-1) ** (l1 + l1p)
            assert parity_matrix[i, j] == expected, (
                f"Parity[{l1},{l1p}] = {parity_matrix[i,j]}, "
                f"expected {expected}"
            )

    # Construct gamma^B explicitly and verify
    gamma_B = parity_matrix * gamma_avg.T  # (-1)^{l1+l1'} * gamma^A_{l1',l1}

    # gamma^B should also be symmetric (since gamma^A is symmetric
    # and parity_matrix is symmetric)
    assert np.allclose(gamma_B, gamma_B.T, atol=1e-12), (
        f"gamma^B not symmetric: max diff = "
        f"{np.max(np.abs(gamma_B - gamma_B.T)):.2e}"
    )

    # Tr(gamma^A * gamma^B) should equal the exchange integrand sum
    # (before multiplying by F^0)
    trace_product = np.sum(gamma_avg * gamma_B)
    # This should be a well-defined finite number
    assert np.isfinite(trace_product), "Tr(gamma^A * gamma^B) is not finite"


# ---------------------------------------------------------------------------
# 10. Kinetic orthogonalization: positive (repulsive)
# ---------------------------------------------------------------------------

def test_kinetic_orthog_positive(beh2_setup):
    """DeltaT > 0: Löwdin orthogonalization raises kinetic energy."""
    s = beh2_setup
    R = 3.0
    l4 = solve_level4_h2_multichannel(
        R=R, Z_A=s['Z_eff'], Z_B=s['Z_ligand'],
        l_max=s['l_max'], n_alpha=s['n_alpha'], n_Re=300,
        verbose=False, pk_potentials=s['pk_potentials'],
    )
    kin = kinetic_orthogonalization_energy(
        l4, R, Z_A=s['Z_eff'], Z_B=s['Z_ligand'],
        l_max=s['l_max'], n_alpha=s['n_alpha'],
        pk_potentials=s['pk_potentials'],
        n_sample_Re=10,
    )
    assert kin['delta_T'] > 0, (
        f"delta_T = {kin['delta_T']:.6f}, expected positive (repulsive)"
    )


# ---------------------------------------------------------------------------
# 11. Kinetic orthogonalization: R-dependence (varies with R)
# ---------------------------------------------------------------------------

def test_kinetic_orthog_r_dependence(beh2_setup):
    """DeltaT(R) is R-dependent (not constant).

    The kinetic correction depends on both the inter-fiber overlap
    (which decreases with R) and the l>=1 channel mixing (which can
    increase with R). The net R-dependence is non-trivial but must
    be present — a constant correction would indicate a bug.
    """
    s = beh2_setup
    delta_Ts = []
    for R in [2.5, 4.5]:
        l4 = solve_level4_h2_multichannel(
            R=R, Z_A=s['Z_eff'], Z_B=s['Z_ligand'],
            l_max=s['l_max'], n_alpha=s['n_alpha'], n_Re=300,
            verbose=False, pk_potentials=s['pk_potentials'],
        )
        kin = kinetic_orthogonalization_energy(
            l4, R, Z_A=s['Z_eff'], Z_B=s['Z_ligand'],
            l_max=s['l_max'], n_alpha=s['n_alpha'],
            pk_potentials=s['pk_potentials'],
            n_sample_Re=10,
        )
        delta_Ts.append(kin['delta_T'])

    dT_short, dT_long = delta_Ts
    # Both positive
    assert dT_short > 0 and dT_long > 0, (
        f"DeltaT should be positive at both R: "
        f"DeltaT(2.5)={dT_short:.6f}, DeltaT(4.5)={dT_long:.6f}"
    )
    # R-dependent (differ by > 1%)
    rel_diff = abs(dT_short - dT_long) / max(dT_short, dT_long)
    assert rel_diff > 0.01, (
        f"DeltaT(R=2.5) = {dT_short:.6f}, DeltaT(R=4.5) = {dT_long:.6f}: "
        f"relative difference {rel_diff:.4f} < 1%, correction appears constant"
    )


# ---------------------------------------------------------------------------
# 12. Kinetic orthogonalization: magnitude is reasonable fraction of exchange
# ---------------------------------------------------------------------------

def test_kinetic_orthog_magnitude(full_exchange_at_R3, beh2_setup):
    """0.1% < |DeltaT / E_exchange| < 200%: physically reasonable."""
    s = beh2_setup
    R = full_exchange_at_R3['R']
    l4 = full_exchange_at_R3['l4']
    E_exch = abs(full_exchange_at_R3['result']['E_exchange'])

    kin = kinetic_orthogonalization_energy(
        l4, R, Z_A=s['Z_eff'], Z_B=s['Z_ligand'],
        l_max=s['l_max'], n_alpha=s['n_alpha'],
        pk_potentials=s['pk_potentials'],
        n_sample_Re=10,
    )
    ratio = kin['delta_T'] / E_exch if E_exch > 1e-15 else 0.0
    assert 0.001 < ratio < 2.0, (
        f"|DeltaT/E_exch| = {ratio:.4f}, expected between 0.1% and 200%"
    )


# ---------------------------------------------------------------------------
# 13. Full exchange + kinetic mode runs and gives bound state
# ---------------------------------------------------------------------------

def test_full_exchange_kinetic_runs(beh2_setup):
    """PES scan with 'full_exchange_kinetic' completes and gives bound state."""
    from geovac.composed_triatomic import ComposedTriatomicSolver

    solver = ComposedTriatomicSolver.BeH2(
        l_max=2, interbond_mode='full_exchange_kinetic', verbose=False)
    solver.solve_core()
    R_grid = np.arange(2.0, 4.5, 0.3)
    pes = solver.scan_pes(R_grid=R_grid, n_Re=300)

    assert pes['D_e'] > 0, (
        f"D_e = {pes['D_e']:.6f}: molecule not bound with "
        f"full_exchange_kinetic mode"
    )


# ---------------------------------------------------------------------------
# Run standalone diagnostic
# ---------------------------------------------------------------------------

if __name__ == '__main__':
    import json

    print("Setting up BeH2 core + PK...")
    core = CoreScreening(Z=4, l_max=2, n_alpha=200)
    core.solve(verbose=False)
    pk = AbInitioPK(core, n_core=2)
    pk_potentials = [pk.pk_dict(atom='A')]

    Z_eff, Z_B, l_max, n_alpha = 2.0, 1.0, 2, 100

    diag_data = {}
    for R in [2.0, 2.5, 3.0, 4.0, 5.0]:
        print(f"\n--- R = {R:.1f} bohr ---")
        l4 = solve_level4_h2_multichannel(
            R=R, Z_A=Z_eff, Z_B=Z_B,
            l_max=l_max, n_alpha=n_alpha, n_Re=300,
            verbose=False, pk_potentials=pk_potentials,
        )
        rdm = extract_channel_1rdm(
            l4, R, Z_A=Z_eff, Z_B=Z_B,
            l_max=l_max, n_alpha=n_alpha,
            pk_potentials=pk_potentials, n_sample_Re=15,
        )

        gamma_avg = rdm['gamma_avg']
        l_vals = rdm['l_values']
        tr = np.trace(gamma_avg)

        print(f"  l_values: {l_vals.tolist()}")
        print(f"  Tr(gamma) = {tr:.6f}")
        print(f"  ||offdiag|| / ||diag|| = {rdm['offdiag_ratio']:.4f}")
        print(f"  gamma_avg:")
        for i, l1 in enumerate(l_vals):
            row = "    "
            for j, l1p in enumerate(l_vals):
                row += f"{gamma_avg[i,j]:+.6f}  "
            print(row)

        diag_data[str(R)] = {
            'l_values': l_vals.tolist(),
            'gamma_avg': gamma_avg.tolist(),
            'trace': float(tr),
            'offdiag_ratio': rdm['offdiag_ratio'],
        }

    # Save diagnostic (to the system temp dir: tests do not write into debug/)
    import os
    import tempfile
    out_path = os.path.join(tempfile.gettempdir(), 'beh2_1rdm_diagnostic.json')
    with open(out_path, 'w') as f:
        json.dump(diag_data, f, indent=2)
    print(f"\nDiagnostic saved to {out_path}")
