"""Energy-entanglement decoupling in the graph-native (hop-augmented) He-like CI.

Backs Paper 26 (isoelectronic decoupling table, basis-rotation sparsity) and
Paper 27 (EP-1 entropy partition) through ``tests/test_paper26_entanglement.py``
and ``tests/test_paper27_entropy.py``.  Promoted verbatim (type hints and this
docstring added; no change to any computation; the plotting and ``main`` driver
not promoted) from ``debug/archive/misc/energy_entanglement_decoupling.py``,
which remains in place as the sprint record.
"""
from __future__ import annotations

import time
from typing import Any, Dict, Tuple

import numpy as np

from geovac.casimir_ci import two_electron_integral
from geovac.entanglement_drivers.geometry import (
    build_1rdm_from_singlet_ci,
    compute_entanglement_measures,
)


def build_decomposed_hamiltonians(Z_float: float, n_max: int) -> Dict[str, Any]:
    """Build decomposed Hamiltonians: h1_diag, h1_offdiag, V_ee_diag, V_ee_offdiag.

    Returns config-space matrices and auxiliary data.
    """
    from geovac.lattice import GeometricLattice

    lattice = GeometricLattice(max_n=n_max)
    orbitals = list(lattice.states)
    n_spatial = lattice.num_states

    # Build full h1 in orbital space
    h1_mat = np.zeros((n_spatial, n_spatial))
    for i, (n, l, m) in enumerate(orbitals):
        h1_mat[i, i] = -Z_float * Z_float / (2.0 * n * n)
    kappa = -1.0 / 16.0
    A = lattice.adjacency
    if hasattr(A, 'toarray'):
        A_dense = A.toarray()
    else:
        A_dense = np.array(A)
    for i in range(n_spatial):
        for j in range(n_spatial):
            if i != j and abs(A_dense[i, j]) > 1e-15:
                h1_mat[i, j] = kappa * (-A_dense[i, j])

    h1_diag_orb = np.diag(np.diag(h1_mat))
    h1_offdiag_orb = h1_mat - h1_diag_orb

    # Build m_total=0 singlet configs
    configs = []
    for i in range(n_spatial):
        for j in range(i, n_spatial):
            if orbitals[i][2] + orbitals[j][2] == 0:
                configs.append((i, j))
    n_configs = len(configs)
    k_orb = Z_float

    def build_config_matrix(h1_src: Any, include_vee: bool = False,
                            vee_diag_only: bool = False) -> np.ndarray:
        """Build config-space matrix from orbital-space h1 and optionally V_ee."""
        H = np.zeros((n_configs, n_configs))
        for I, (i, j) in enumerate(configs):
            for J in range(I, n_configs):
                p, q = configs[J]
                I_perms = [(i, j)]
                if i != j:
                    I_perms.append((j, i))
                J_perms = [(p, q)]
                if p != q:
                    J_perms.append((q, p))
                N_I = np.sqrt(float(len(I_perms)))
                N_J = np.sqrt(float(len(J_perms)))
                me = 0.0
                for a, b in I_perms:
                    for c, d in J_perms:
                        if h1_src is not None:
                            if b == d:
                                me += h1_src[a, c]
                            if a == c:
                                me += h1_src[b, d]
                        if include_vee:
                            na, la, ma_ = orbitals[a]
                            nb, lb, mb_ = orbitals[b]
                            nc, lc, mc_ = orbitals[c]
                            nd, ld, md_ = orbitals[d]
                            me += two_electron_integral(
                                na, la, ma_, nb, lb, mb_,
                                nc, lc, mc_, nd, ld, md_, k_orb)
                me /= (N_I * N_J)
                H[I, J] = me
                H[J, I] = me
        return H

    H_h1_diag = build_config_matrix(h1_diag_orb, include_vee=False)
    H_h1_offdiag = build_config_matrix(h1_offdiag_orb, include_vee=False)
    H_vee_full = build_config_matrix(None, include_vee=True)
    H_vee_diag = np.diag(np.diag(H_vee_full))
    H_vee_offdiag = H_vee_full - H_vee_diag

    H_full = H_h1_diag + H_h1_offdiag + H_vee_full

    return {
        'H_full': H_full,
        'H_h1_diag': H_h1_diag,
        'H_h1_offdiag': H_h1_offdiag,
        'H_vee_full': H_vee_full,
        'H_vee_diag': H_vee_diag,
        'H_vee_offdiag': H_vee_offdiag,
        'configs': configs,
        'orbitals': orbitals,
        'n_spatial': n_spatial,
        'n_configs': n_configs,
        'h1_mat': h1_mat,
        'h1_diag_orb': h1_diag_orb,
        'h1_offdiag_orb': h1_offdiag_orb,
    }


def solve_and_entangle(H: np.ndarray, configs: list, n_spatial: int
                       ) -> Tuple[float, np.ndarray, np.ndarray, Dict[str, Any]]:
    """Solve FCI and compute entanglement measures."""
    evals, evecs = np.linalg.eigh(H)
    E0 = evals[0]
    ci = evecs[:, 0]
    rho = build_1rdm_from_singlet_ci(ci, configs, n_spatial)
    ent = compute_entanglement_measures(rho)
    return E0, ci, rho, ent


# =============================================================================
# Part 1: Isoelectronic sequence — energy-entanglement decoupling
# =============================================================================

def part1_isoelectronic_decoupling(n_max: int = 4) -> Dict[str, Dict[str, Any]]:
    """Quantify energy vs entanglement fractions from h1 vs V_ee across Z."""
    print("\n" + "=" * 70)
    print(f"PART 1: ENERGY-ENTANGLEMENT DECOUPLING (n_max={n_max})")
    print("=" * 70)

    Z_values = [2, 3, 4, 5, 6, 8, 10]

    # Exact non-relativistic energies for He-like ions
    E_exact = {
        2: -2.903724377,
        3: -7.279913413,
        4: -13.65556624,
        5: -22.03097159,
        6: -32.40624671,
        8: -59.15696,
        10: -93.9068,
    }

    results = {}

    for Z in Z_values:
        t0 = time.time()
        print(f"\n  Z = {Z}...")

        decomp = build_decomposed_hamiltonians(float(Z), n_max)
        H_full = decomp['H_full']
        configs = decomp['configs']
        n_spatial = decomp['n_spatial']

        # Full solution
        E_full, ci_full, rho_full, ent_full = solve_and_entangle(
            H_full, configs, n_spatial)
        S_full = ent_full['von_neumann_entropy']

        # HF energy = energy of the 1s^2 configuration (first config = (0,0))
        # This is the diagonal element H[0,0] for the (1s,1s) config
        E_HF = H_full[0, 0]
        E_corr_full = E_full - E_HF

        # --- Energy decomposition ---
        # Expectation values of each component in the full ground state
        E_h1_diag = ci_full @ decomp['H_h1_diag'] @ ci_full
        E_h1_offdiag = ci_full @ decomp['H_h1_offdiag'] @ ci_full
        E_vee_diag = ci_full @ decomp['H_vee_diag'] @ ci_full
        E_vee_offdiag = ci_full @ decomp['H_vee_offdiag'] @ ci_full

        # HF has all weight on first config, so HF energies are:
        E_HF_h1_diag = decomp['H_h1_diag'][0, 0]
        E_HF_h1_offdiag = decomp['H_h1_offdiag'][0, 0]  # should be 0 for (1s,1s)
        E_HF_vee_diag = decomp['H_vee_diag'][0, 0]
        E_HF_vee_offdiag = decomp['H_vee_offdiag'][0, 0]  # should be 0

        # Correlation energy from each component
        dE_h1_diag = E_h1_diag - E_HF_h1_diag
        dE_h1_offdiag = E_h1_offdiag - E_HF_h1_offdiag
        dE_vee_diag = E_vee_diag - E_HF_vee_diag
        dE_vee_offdiag = E_vee_offdiag - E_HF_vee_offdiag

        # Fractions
        if abs(E_corr_full) > 1e-15:
            frac_E_h1_offdiag = dE_h1_offdiag / E_corr_full
            frac_E_vee_offdiag = dE_vee_offdiag / E_corr_full
            frac_E_h1_diag = dE_h1_diag / E_corr_full
            frac_E_vee_diag = dE_vee_diag / E_corr_full
        else:
            frac_E_h1_offdiag = frac_E_vee_offdiag = 0.0
            frac_E_h1_diag = frac_E_vee_diag = 0.0

        # --- Entanglement decomposition ---
        # Solve with subsets of the Hamiltonian to get entanglement from each layer

        # Layer A: h1_diag + V_ee_diag only (no off-diagonal anything)
        H_layer_A = decomp['H_h1_diag'] + decomp['H_vee_diag']
        _, _, _, ent_A = solve_and_entangle(H_layer_A, configs, n_spatial)
        S_A = ent_A['von_neumann_entropy']

        # Layer B: h1_diag + h1_offdiag + V_ee_diag (add graph topology)
        H_layer_B = decomp['H_h1_diag'] + decomp['H_h1_offdiag'] + decomp['H_vee_diag']
        _, _, _, ent_B = solve_and_entangle(H_layer_B, configs, n_spatial)
        S_B = ent_B['von_neumann_entropy']

        # Layer C: full (add V_ee off-diagonal)
        S_C = S_full

        # Entanglement fractions (incremental)
        if S_full > 1e-15:
            frac_S_rational = S_A / S_full
            frac_S_h1_offdiag = (S_B - S_A) / S_full
            frac_S_vee_offdiag = (S_C - S_B) / S_full
        else:
            frac_S_rational = frac_S_h1_offdiag = frac_S_vee_offdiag = 0.0

        elapsed = time.time() - t0

        error_pct = (E_full - E_exact[Z]) / abs(E_exact[Z]) * 100

        print(f"    E_full = {E_full:.6f} Ha (error = {error_pct:.2f}%)")
        print(f"    E_HF = {E_HF:.6f}, E_corr = {E_corr_full:.6f} Ha")
        print(f"    S_full = {S_full:.6f}")
        print(f"    Energy fractions: h1_offdiag={frac_E_h1_offdiag:.3f}, "
              f"Vee_offdiag={frac_E_vee_offdiag:.3f}, "
              f"h1_diag={frac_E_h1_diag:.3f}, Vee_diag={frac_E_vee_diag:.3f}")
        print(f"    Entropy fractions: h1_offdiag={frac_S_h1_offdiag:.4f}, "
              f"Vee_offdiag={frac_S_vee_offdiag:.4f}, "
              f"rational={frac_S_rational:.4f}")
        print(f"    Time: {elapsed:.1f}s")

        results[str(Z)] = {
            'Z': Z,
            'E_full': float(E_full),
            'E_HF': float(E_HF),
            'E_corr_full': float(E_corr_full),
            'error_pct': float(error_pct),
            'S_full': float(S_full),
            'S_A_rational': float(S_A),
            'S_B_topological': float(S_B),
            # Energy decomposition (expectation values)
            'E_h1_diag': float(E_h1_diag),
            'E_h1_offdiag': float(E_h1_offdiag),
            'E_vee_diag': float(E_vee_diag),
            'E_vee_offdiag': float(E_vee_offdiag),
            # Correlation energy from each component
            'dE_h1_diag': float(dE_h1_diag),
            'dE_h1_offdiag': float(dE_h1_offdiag),
            'dE_vee_diag': float(dE_vee_diag),
            'dE_vee_offdiag': float(dE_vee_offdiag),
            # Fractions
            'frac_E_h1_offdiag': float(frac_E_h1_offdiag),
            'frac_E_vee_offdiag': float(frac_E_vee_offdiag),
            'frac_E_h1_diag': float(frac_E_h1_diag),
            'frac_E_vee_diag': float(frac_E_vee_diag),
            'frac_S_rational': float(frac_S_rational),
            'frac_S_h1_offdiag': float(frac_S_h1_offdiag),
            'frac_S_vee_offdiag': float(frac_S_vee_offdiag),
            # Occupation numbers
            'occupation_numbers': [float(x) for x in ent_full['occupation_numbers'][:15]],
            'time_s': float(elapsed),
        }

    return results


# =============================================================================
# Part 2: Basis rotation test — does rotating away destroy sparsity?
# =============================================================================

def build_orbital_integrals(Z_float: float, n_max: int
                            ) -> Tuple[np.ndarray, np.ndarray, list, int]:
    """Build 1e and 2e integral arrays in the orbital basis.

    Returns h1[p,q] and eri[p,q,r,s] arrays.
    """
    from geovac.lattice import GeometricLattice

    lattice = GeometricLattice(max_n=n_max)
    orbitals = list(lattice.states)
    n_spatial = lattice.num_states

    # h1 matrix (graph-native)
    h1 = np.zeros((n_spatial, n_spatial))
    for i, (n, l, m) in enumerate(orbitals):
        h1[i, i] = -Z_float * Z_float / (2.0 * n * n)
    kappa = -1.0 / 16.0
    A = lattice.adjacency
    if hasattr(A, 'toarray'):
        A_dense = A.toarray()
    else:
        A_dense = np.array(A)
    for i in range(n_spatial):
        for j in range(n_spatial):
            if i != j and abs(A_dense[i, j]) > 1e-15:
                h1[i, j] = kappa * (-A_dense[i, j])

    # 2e integrals: eri[p,q,r,s] = <pq|rs> (physics convention)
    k_orb = Z_float
    eri = np.zeros((n_spatial, n_spatial, n_spatial, n_spatial))
    for p in range(n_spatial):
        for q in range(n_spatial):
            for r in range(n_spatial):
                for s in range(n_spatial):
                    np_, lp, mp = orbitals[p]
                    nq, lq, mq = orbitals[q]
                    nr, lr, mr = orbitals[r]
                    ns, ls, ms = orbitals[s]
                    eri[p, q, r, s] = two_electron_integral(
                        np_, lp, mp, nq, lq, mq,
                        nr, lr, mr, ns, ls, ms, k_orb)

    return h1, eri, orbitals, n_spatial


def rotate_integrals(h1: np.ndarray, eri: np.ndarray, U: np.ndarray
                     ) -> Tuple[np.ndarray, np.ndarray]:
    """Rotate 1e and 2e integrals by unitary U.

    h1'[p,q] = sum_ab U[p,a] h1[a,b] U*[q,b]
    eri'[p,q,r,s] = sum_abcd U[p,a] U[q,b] eri[a,b,c,d] U*[r,c] U*[s,d]
    """
    # h1 rotation
    h1_rot = U @ h1 @ U.T  # U is real orthogonal

    # eri rotation via einsum (feasible for small n_spatial)
    eri_rot = np.einsum('pa,qb,abcd,rc,sd->pqrs', U, U, eri, U, U)

    return h1_rot, eri_rot


def count_significant(arr: np.ndarray, threshold: float = 1e-10) -> int:
    """Count elements with |value| > threshold."""
    return int(np.sum(np.abs(arr) > threshold))


def part2_basis_rotation(n_max: int = 2, Z: int = 2, n_rotations: int = 20,
                         n_angles: int = 15) -> Dict[str, Any]:
    """Test how basis rotation affects integral sparsity."""
    print("\n" + "=" * 70)
    print(f"PART 2: BASIS ROTATION SPARSITY TEST (n_max={n_max}, Z={Z})")
    print("=" * 70)

    t0 = time.time()

    h1, eri, orbitals, n_spatial = build_orbital_integrals(float(Z), n_max)

    # Count significant integrals in graph basis
    n_h1_graph = count_significant(h1)
    n_eri_graph = count_significant(eri)
    total_h1 = n_spatial * n_spatial
    total_eri = n_spatial ** 4

    print(f"\n  n_spatial = {n_spatial}")
    print(f"  Graph basis: h1 significant = {n_h1_graph}/{total_h1} "
          f"({n_h1_graph/total_h1*100:.1f}%)")
    print(f"  Graph basis: ERI significant = {n_eri_graph}/{total_eri} "
          f"({n_eri_graph/total_eri*100:.1f}%)")

    # Generate random rotation generators (antisymmetric matrices)
    np.random.seed(42)
    generators = []
    for _ in range(n_rotations):
        G = np.random.randn(n_spatial, n_spatial)
        G = (G - G.T) / 2.0  # antisymmetric
        G /= np.linalg.norm(G)  # normalize
        generators.append(G)

    # Sweep rotation angle theta from 0 to pi/2
    thetas = np.linspace(0, np.pi / 2, n_angles)

    rotation_results = []

    for i_gen, G in enumerate(generators):
        print(f"\n  Rotation {i_gen + 1}/{n_rotations}...", end="", flush=True)
        for theta in thetas:
            U = scipy_matrix_exp(theta * G)
            h1_rot, eri_rot = rotate_integrals(h1, eri, U)
            n_h1_rot = count_significant(h1_rot)
            n_eri_rot = count_significant(eri_rot)

            rotation_results.append({
                'rotation_idx': i_gen,
                'theta': float(theta),
                'n_h1_significant': n_h1_rot,
                'n_eri_significant': n_eri_rot,
                'h1_density': float(n_h1_rot / total_h1),
                'eri_density': float(n_eri_rot / total_eri),
            })
        print(" done.", flush=True)

    # Compute statistics at each angle
    angle_stats = {}
    for theta in thetas:
        entries = [r for r in rotation_results if abs(r['theta'] - theta) < 1e-10]
        h1_counts = [r['n_h1_significant'] for r in entries]
        eri_counts = [r['n_eri_significant'] for r in entries]
        angle_stats[f"{theta:.4f}"] = {
            'theta': float(theta),
            'h1_mean': float(np.mean(h1_counts)),
            'h1_std': float(np.std(h1_counts)),
            'h1_min': int(np.min(h1_counts)),
            'h1_max': int(np.max(h1_counts)),
            'eri_mean': float(np.mean(eri_counts)),
            'eri_std': float(np.std(eri_counts)),
            'eri_min': int(np.min(eri_counts)),
            'eri_max': int(np.max(eri_counts)),
        }

    elapsed = time.time() - t0
    print(f"\n  Total time: {elapsed:.1f}s")

    # Print summary
    print(f"\n  Angle-dependent sparsity (ERI):")
    print(f"    theta=0.00: ERI = {n_eri_graph} (graph basis)")
    for key in sorted(angle_stats.keys(), key=lambda x: float(x)):
        s = angle_stats[key]
        if s['theta'] > 0.01:
            print(f"    theta={s['theta']:.2f}: ERI = {s['eri_mean']:.0f} "
                  f"+/- {s['eri_std']:.0f} "
                  f"(ratio = {s['eri_mean']/n_eri_graph:.2f}x)")

    results = {
        'Z': Z,
        'n_max': n_max,
        'n_spatial': n_spatial,
        'n_h1_graph': n_h1_graph,
        'n_eri_graph': n_eri_graph,
        'total_h1': total_h1,
        'total_eri': total_eri,
        'n_rotations': n_rotations,
        'n_angles': n_angles,
        'angle_stats': angle_stats,
        'time_s': float(elapsed),
    }

    return results


def scipy_matrix_exp(M: np.ndarray) -> np.ndarray:
    """Matrix exponential for real matrices."""
    from scipy.linalg import expm
    return expm(M)
