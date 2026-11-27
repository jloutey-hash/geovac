"""First-row (He-Ne) orbital entanglement from N-electron LatticeIndex FCI.

Backs Paper 26 Table II (first-row entropies, core-valence mutual information)
and the single-/two-orbital entropy and subadditivity checks, through
``tests/test_paper26_entanglement.py``.  Promoted verbatim (type hints and this
docstring added; no change to any computation; plotting and ``main`` not
promoted) from ``debug/archive/misc/entanglement_first_row.py``, which remains
in place as the sprint record.
"""
from __future__ import annotations

import time
import warnings
from collections import defaultdict
from typing import Any, Dict, List, Sequence, Tuple

import numpy as np


def build_1rdm_spinorb(ci_vector: np.ndarray, sd_basis: Sequence[Tuple[int, ...]],
                       n_spinorb: int) -> np.ndarray:
    """Build the spin-orbital 1-RDM from an N-electron CI vector."""
    n_sd = len(sd_basis)
    rho1 = np.zeros((n_spinorb, n_spinorb))

    sd_index = {sd: i for i, sd in enumerate(sd_basis)}

    for I, sd_I in enumerate(sd_basis):
        c_I = ci_vector[I]
        if abs(c_I) < 1e-15:
            continue
        occ_set_I = set(sd_I)

        # Diagonal
        for p in sd_I:
            rho1[p, p] += c_I * c_I

        # Off-diagonal
        for kp, p in enumerate(sd_I):
            remaining = list(sd_I[:kp]) + list(sd_I[kp+1:])
            for q in range(n_spinorb):
                if q == p or q in occ_set_I:
                    continue
                new_sd = tuple(sorted(remaining + [q]))
                J_idx = sd_index.get(new_sd)
                if J_idx is None:
                    continue
                c_J = ci_vector[J_idx]
                if abs(c_J) < 1e-15:
                    continue
                n_before_q_in_J = sum(1 for x in new_sd if x < q)
                n_before_p_in_remaining = sum(1 for x in remaining if x < p)
                phase = (-1) ** (n_before_q_in_J + n_before_p_in_remaining)
                rho1[p, q] += c_I * c_J * phase

    return rho1


def build_spatial_1rdm(rho1_spinorb: np.ndarray, n_spatial: int) -> np.ndarray:
    """Convert spin-orbital 1-RDM to spatial 1-RDM by tracing over spin."""
    rho_spatial = np.zeros((n_spatial, n_spatial))
    for i in range(n_spatial):
        for j in range(n_spatial):
            rho_spatial[i, j] = (rho1_spinorb[2*i, 2*j] +
                                 rho1_spinorb[2*i+1, 2*j+1])
    return rho_spatial


# =============================================================================
# Entanglement measures
# =============================================================================

def compute_entanglement_from_1rdm(rho_spatial: np.ndarray, n_electrons: int
                                   ) -> Dict[str, Any]:
    """Von Neumann entropy and occupation spectrum from spatial 1-RDM."""
    occ_numbers = np.linalg.eigvalsh(rho_spatial)[::-1]
    rho_norm = rho_spatial / n_electrons
    evals_norm = np.linalg.eigvalsh(rho_norm)
    S = 0.0
    for ev in evals_norm:
        if ev > 1e-15:
            S -= ev * np.log(ev)
    per_orb_entropy = np.zeros(rho_spatial.shape[0])
    for i in range(rho_spatial.shape[0]):
        n_i = rho_spatial[i, i]
        p = n_i / n_electrons
        if p > 1e-15 and p < 1 - 1e-15:
            per_orb_entropy[i] = -p * np.log(p) - (1 - p) * np.log(1 - p)
    return {
        'von_neumann_entropy': float(S),
        'occupation_numbers': occ_numbers,
        'per_orbital_entropy': per_orb_entropy,
    }


def compute_single_orbital_entropies(ci_vector: np.ndarray, sd_basis: Sequence[Tuple[int, ...]],
                                     n_spatial: int, n_spinorb: int) -> np.ndarray:
    """Compute single-orbital von Neumann entropy s_i for each spatial orbital.

    CORRECTED 2026-08-29.  The previous implementation built rho_i
    DIAGONAL-ONLY -- it binned the occupation probabilities
    (p_0, p_up, p_dn, p_2) and returned their Shannon entropy.  That
    discards the spin coherence <up|rho_i|dn>, which is nonzero whenever
    the state is not an M_S eigenstate: the two configurations it connects
    have the same environment and opposite spin on orbital i, so they differ
    by Delta M_S = 1 and cannot both appear in an M_S eigenstate -- but they
    do appear in an arbitrary member of a degenerate open-shell multiplet,
    which is precisely what an eigensolver returns.

    Because a diagonal Shannon entropy majorizes the von Neumann entropy of
    the full matrix (Schur concavity), the old routine OVERESTIMATED s_i and
    the mutual information built from it violated subadditivity (5 of 10
    pairs at Z=7; orbital (2,1,1): 0.797813 reported vs 0.312525 true, with
    |<up|rho|dn>| = 0.38).

    This now delegates to ``compute_subsystem_entropy``, which builds the
    full reduced density matrix with fermionic phase bookkeeping and
    diagonalizes it.  The two agree to machine precision wherever the
    coherence vanishes.  See debug/sprint_eri_evaluator_defects_memo.md.
    """
    return np.array([
        compute_subsystem_entropy(ci_vector, sd_basis, [orb_i], n_spinorb)
        for orb_i in range(n_spatial)
    ])


def compute_two_orbital_entropy(ci_vector: np.ndarray, sd_basis: Sequence[Tuple[int, ...]],
                                orb_i: int, orb_j: int, n_spinorb: int) -> float:
    """Compute two-orbital von Neumann entropy s_{ij}."""
    so_map = {
        2 * orb_i: 0, 2 * orb_i + 1: 1,
        2 * orb_j: 2, 2 * orb_j + 1: 3,
    }
    subspace_sos = set(so_map.keys())
    env_vectors = defaultdict(lambda: np.zeros(16))

    for I, sd_I in enumerate(sd_basis):
        c_I = ci_vector[I]
        if abs(c_I) < 1e-15:
            continue
        sub_occ = [0, 0, 0, 0]
        env_orbs = []
        n_transpositions = 0
        n_sub_before = 0
        for k, so in enumerate(sd_I):
            if so in subspace_sos:
                sub_occ[so_map[so]] = 1
                n_transpositions += k - n_sub_before
                n_sub_before += 1
            else:
                env_orbs.append(so)
        phase = (-1) ** n_transpositions
        env_key = tuple(env_orbs)
        sub_idx = sub_occ[0]*8 + sub_occ[1]*4 + sub_occ[2]*2 + sub_occ[3]
        env_vectors[env_key][sub_idx] += c_I * phase

    rho_ij = np.zeros((16, 16))
    for env_key, vec in env_vectors.items():
        rho_ij += np.outer(vec, vec)
    rho_ij = (rho_ij + rho_ij.T) / 2.0

    evals = np.linalg.eigvalsh(rho_ij)
    evals = np.maximum(evals, 0)
    s_ij = 0.0
    for ev in evals:
        if ev > 1e-15:
            s_ij -= ev * np.log(ev)
    return s_ij


def compute_mutual_information_matrix(ci_vector: np.ndarray, sd_basis: Sequence[Tuple[int, ...]],
                                      n_spatial: int, n_spinorb: int,
                                      s_single: np.ndarray) -> np.ndarray:
    """Compute mutual information I(i,j) = s_i + s_j - s_{ij} for all pairs."""
    MI = np.zeros((n_spatial, n_spatial))
    significant = np.where(s_single > 1e-8)[0]
    for ii, orb_i in enumerate(significant):
        for jj, orb_j in enumerate(significant):
            if orb_j <= orb_i:
                continue
            s_ij = compute_two_orbital_entropy(ci_vector, sd_basis,
                                               orb_i, orb_j, n_spinorb)
            I_ij = max(0.0, s_single[orb_i] + s_single[orb_j] - s_ij)
            MI[orb_i, orb_j] = I_ij
            MI[orb_j, orb_i] = I_ij
    return MI


def compute_subsystem_entropy(ci_vector: np.ndarray, sd_basis: Sequence[Tuple[int, ...]],
                              subsystem_orbitals: Sequence[int], n_spinorb: int) -> float:
    """Compute von Neumann entropy of a subsystem of spatial orbitals."""
    n_sub_spatial = len(subsystem_orbitals)
    n_sub_spinorb = 2 * n_sub_spatial
    dim_sub = 2 ** n_sub_spinorb

    sub_sos = {}
    idx = 0
    for orb in sorted(subsystem_orbitals):
        sub_sos[2 * orb] = idx
        sub_sos[2 * orb + 1] = idx + 1
        idx += 2
    sub_so_set = set(sub_sos.keys())

    env_vectors = defaultdict(lambda: np.zeros(dim_sub))
    for I, sd_I in enumerate(sd_basis):
        c_I = ci_vector[I]
        if abs(c_I) < 1e-15:
            continue
        sub_occ = [0] * n_sub_spinorb
        env_orbs = []
        n_transpositions = 0
        n_sub_before = 0
        for k, so in enumerate(sd_I):
            if so in sub_so_set:
                sub_occ[sub_sos[so]] = 1
                n_transpositions += k - n_sub_before
                n_sub_before += 1
            else:
                env_orbs.append(so)
        phase = (-1) ** n_transpositions
        env_key = tuple(env_orbs)
        sub_idx = 0
        for bit in sub_occ:
            sub_idx = sub_idx * 2 + bit
        env_vectors[env_key][sub_idx] += c_I * phase

    rho_sub = np.zeros((dim_sub, dim_sub))
    for env_key, vec in env_vectors.items():
        rho_sub += np.outer(vec, vec)
    rho_sub = (rho_sub + rho_sub.T) / 2.0

    evals = np.linalg.eigvalsh(rho_sub)
    evals = np.maximum(evals, 0)
    S = 0.0
    for ev in evals:
        if ev > 1e-15:
            S -= ev * np.log(ev)
    return S


# =============================================================================
# Main per-atom computation
# =============================================================================

def run_atom(Z: int, n_electrons: int, n_max: int, label: str
             ) -> Tuple[Dict[str, Any], np.ndarray, np.ndarray, List[Tuple[int, int, int]]]:
    """Run full entanglement analysis for an atom."""
    print(f"\n{'='*70}")
    print(f"  {label}: Z={Z}, N_e={n_electrons}, n_max={n_max}")
    print(f"{'='*70}")

    t0 = time.time()

    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        li = __import__('geovac.lattice_index', fromlist=['LatticeIndex']).LatticeIndex(
            n_electrons=n_electrons,
            max_n=n_max,
            nuclear_charge=Z,
            vee_method='slater_full',
        )

    n_spatial = li.lattice.num_states
    n_spinorb = li.n_sp
    n_sd = li.n_sd
    orbitals = list(li.lattice.states)
    orbital_labels = [f"({n},{l},{m})" for n, l, m in orbitals]

    print(f"  n_spatial={n_spatial}, n_spinorb={n_spinorb}, n_sd={n_sd}")

    # Solve for ground state
    print("  Solving FCI...")
    if n_sd == 1:
        # Only one determinant — trivially solved
        H = li.assemble_hamiltonian()
        E0 = float(H[0, 0]) if hasattr(H, 'toarray') else float(H[0, 0])
        ci_vector = np.array([1.0])
        eigvals = np.array([E0])
    else:
        eigvals, eigvecs = li.compute_ground_state(n_states=min(3, n_sd))
        E0 = eigvals[0]
        ci_vector = eigvecs[:, 0]

    # Reference energies (non-relativistic exact, Ha)
    E_exact = {
        2: -2.903724377,   # He
        3: -7.478060323,   # Li
        4: -14.66736,      # Be
        5: -24.65391,      # B
        6: -37.8450,       # C
        7: -54.5892,       # N
        8: -75.0673,       # O
        9: -99.7339,       # F
        10: -128.9376,     # Ne
    }
    ref = E_exact.get(Z)
    if ref is not None:
        error_pct = (E0 - ref) / abs(ref) * 100
        print(f"  E0 = {E0:.6f} Ha (exact: {ref:.6f}, error: {error_pct:.2f}%)")
    else:
        error_pct = None
        print(f"  E0 = {E0:.6f} Ha")

    # Top CI coefficients
    sorted_idx = np.argsort(np.abs(ci_vector))[::-1]
    print("  Top CI coefficients:")
    top_sds = []
    for rank in range(min(5, n_sd)):
        idx = sorted_idx[rank]
        sd = li.sd_basis[idx]
        c = ci_vector[idx]
        labels_list = []
        for so in sd:
            sp = so >> 1
            spin = 'a' if so % 2 == 0 else 'b'
            n, l, m = orbitals[sp]
            labels_list.append(f"({n},{l},{m}){spin}")
        print(f"    [{rank}] c={c:+.6f} (w={c**2:.6f}): {' '.join(labels_list)}")
        top_sds.append({
            'coefficient': float(c),
            'weight': float(c**2),
            'orbitals': labels_list,
        })

    # Build 1-RDM
    print("  Building 1-RDM...")
    rho1_spinorb = build_1rdm_spinorb(ci_vector, li.sd_basis, n_spinorb)
    rho_spatial = build_spatial_1rdm(rho1_spinorb, n_spatial)
    tr = np.trace(rho_spatial)
    print(f"  Tr(rho_spatial) = {tr:.6f} (should be {n_electrons})")

    # Entanglement measures
    ent = compute_entanglement_from_1rdm(rho_spatial, n_electrons)
    print(f"  Von Neumann entropy S = {ent['von_neumann_entropy']:.6f}")

    # Per-orbital occupations
    print("  Per-orbital occupation:")
    for i, (n, l, m) in enumerate(orbitals):
        occ = rho_spatial[i, i]
        if occ > 0.001:
            print(f"    ({n},{l},{m}): n_i = {occ:.6f}")

    # Single-orbital entropies
    print("  Computing single-orbital entropies...")
    s_single = compute_single_orbital_entropies(ci_vector, li.sd_basis,
                                                 n_spatial, n_spinorb)

    # Mutual information
    print("  Computing mutual information matrix...")
    MI = compute_mutual_information_matrix(ci_vector, li.sd_basis,
                                           n_spatial, n_spinorb, s_single)

    # Hub orbital: largest total MI
    total_mi = MI.sum(axis=1)
    hub_idx = np.argmax(total_mi)
    hub_orbital = orbitals[hub_idx]
    hub_label = f"({hub_orbital[0]},{hub_orbital[1]},{hub_orbital[2]})"
    total_mi_sum = total_mi.sum() / 2  # each pair counted twice
    hub_mi_pct = (total_mi[hub_idx] / total_mi_sum * 100) if total_mi_sum > 1e-10 else 0.0

    # Second hub
    total_mi_copy = total_mi.copy()
    total_mi_copy[hub_idx] = -1
    hub2_idx = np.argmax(total_mi_copy)
    hub2_orbital = orbitals[hub2_idx]
    hub2_label = f"({hub2_orbital[0]},{hub2_orbital[1]},{hub2_orbital[2]})"
    hub2_mi_pct = (total_mi[hub2_idx] / total_mi_sum * 100) if total_mi_sum > 1e-10 else 0.0

    print(f"  Hub orbital: {hub_label} ({hub_mi_pct:.1f}% of total MI)")
    print(f"  2nd hub: {hub2_label} ({hub2_mi_pct:.1f}%)")

    # Print top MI pairs
    mi_pairs = []
    for i in range(n_spatial):
        for j in range(i + 1, n_spatial):
            if MI[i, j] > 1e-8:
                mi_pairs.append((i, j, MI[i, j]))
    mi_pairs.sort(key=lambda x: x[2], reverse=True)
    print("  Top mutual information pairs:")
    for i, j, val in mi_pairs[:10]:
        oi = orbitals[i]
        oj = orbitals[j]
        print(f"    I(({oi[0]},{oi[1]},{oi[2]}), ({oj[0]},{oj[1]},{oj[2]})) = {val:.6f}")

    # Core-valence entanglement
    core_orbs = [i for i, (n, l, m) in enumerate(orbitals) if n == 1]
    val_orbs = [i for i, (n, l, m) in enumerate(orbitals) if n >= 2]

    if len(core_orbs) > 0 and len(val_orbs) > 0:
        if len(core_orbs) <= len(val_orbs):
            S_core = compute_subsystem_entropy(ci_vector, li.sd_basis,
                                               core_orbs, n_spinorb)
        else:
            S_core = compute_subsystem_entropy(ci_vector, li.sd_basis,
                                               val_orbs, n_spinorb)
        I_core_val = 2 * S_core  # pure state
    else:
        S_core = 0.0
        I_core_val = 0.0

    print(f"  Core-valence: S_core={S_core:.6f}, I(core,val)={I_core_val:.6f}")

    elapsed = time.time() - t0
    print(f"  Time: {elapsed:.1f}s")

    # Classify hub type
    hub_type = 's' if hub_orbital[1] == 0 else ('p' if hub_orbital[1] == 1 else 'd')

    results = {
        'Z': Z,
        'atom': label,
        'n_electrons': n_electrons,
        'n_max': n_max,
        'n_spatial': n_spatial,
        'n_spinorb': n_spinorb,
        'n_sd': n_sd,
        'E0': float(E0),
        'E_exact': ref,
        'error_pct': float(error_pct) if error_pct is not None else None,
        'von_neumann_entropy': float(ent['von_neumann_entropy']),
        'occupation_numbers': [float(x) for x in ent['occupation_numbers']],
        'per_orbital_occupation': {
            orbital_labels[i]: float(rho_spatial[i, i])
            for i in range(n_spatial)
        },
        'single_orbital_entropy': [float(x) for x in s_single],
        'mutual_information_matrix': MI.tolist(),
        'orbital_labels': orbital_labels,
        'hub_orbital': hub_label,
        'hub_mi_pct': float(hub_mi_pct),
        'hub_type': hub_type,
        'hub2_orbital': hub2_label,
        'hub2_mi_pct': float(hub2_mi_pct),
        'S_core': float(S_core),
        'I_core_valence': float(I_core_val),
        'top_ci_coefficients': top_sds,
        'top_mutual_info_pairs': [
            {'orbital_i': list(orbitals[i]),
             'orbital_j': list(orbitals[j]),
             'I_ij': float(val)}
            for i, j, val in mi_pairs[:15]
        ],
        'elapsed_s': elapsed,
    }

    return results, MI, s_single, orbitals
