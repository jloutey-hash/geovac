"""Two-electron singlet 1-RDM and its entanglement measures.

Backs Paper 26 (entanglement as projection, He-like physical columns) and
Paper 27 (entropy as projection) through ``tests/test_he_physical_hamiltonian.py``
and ``tests/test_paper27_entropy.py``.  Promoted verbatim (type hints and this
docstring added; no change to any computation) from
``debug/archive/misc/entanglement_geometry.py``, which remains in place as the
sprint record.
"""
from __future__ import annotations

from typing import Any, Dict, List, Tuple

import numpy as np


def build_1rdm_from_singlet_ci(
    ci_coeffs: np.ndarray,
    configs: List[Tuple[int, int]],
    n_spatial: int,
) -> np.ndarray:
    """Build the spatial 1-RDM from singlet spin-adapted CI coefficients.

    The singlet CI wavefunction is:
        |Psi> = sum_I c_I |Phi_I>
    where each |Phi_I> = [phi_i(1)*phi_j(2) + phi_j(1)*phi_i(2)] / N_IJ
    with N_IJ = sqrt(2) for i!=j, N_IJ = 1 for i==j.

    The spatial 1-RDM is:
        rho_{pq} = <Psi| (sum over electron) |p><q| |Psi>
               = 2 * sum_I,J c_I c_J * <Phi_I| |p(1)><q(1)| |Phi_J>
    (factor 2 for tracing over electron 2 in the singlet).

    For singlet CI, the 1-RDM can be computed as:
        rho_{pq} = sum_I,J c_I c_J * Gamma_{IJ,pq}

    where Gamma_{IJ,pq} accounts for the spatial overlaps after tracing
    out one electron.

    Parameters
    ----------
    ci_coeffs : array of shape (n_configs,)
        CI expansion coefficients.
    configs : list of (i, j) pairs
        Configuration list (spatial orbital indices, i <= j).
    n_spatial : int
        Number of spatial orbitals.

    Returns
    -------
    rho : array of shape (n_spatial, n_spatial)
        Spatial 1-RDM. Trace should equal 2 (two electrons).
    """
    rho = np.zeros((n_spatial, n_spatial))

    for I, (i, j) in enumerate(configs):
        for J, (p, q) in enumerate(configs):
            coeff = ci_coeffs[I] * ci_coeffs[J]
            if abs(coeff) < 1e-16:
                continue

            N_I = np.sqrt(2.0) if i != j else 1.0
            N_J = np.sqrt(2.0) if p != q else 1.0

            # The singlet spatial function for config I is:
            # |I> = [|i,j> + |j,i>] / N_I
            # Trace out electron 2:
            # rho1_{pq}^{IJ} = sum_r <I|p,r><q,r|J>
            #   = (1/N_I N_J) sum_r [
            #       <i|p><j|r> <q|p'><r|q'> + permutations
            #     ]
            # where I=(i,j), J=(p',q').

            # Explicitly: |I> has bra terms |i>|j> and |j>|i> (if i!=j)
            # |J> has ket terms |p>|q> and |q>|p> (if p!=q)
            # rho_{alpha,beta} = sum over electron-2 index gamma:
            #   sum_{(a,b) in I_perms} sum_{(c,d) in J_perms}
            #     <a|alpha> <b|gamma> <gamma|d> <beta|c>
            #   = sum_{(a,b),(c,d)} delta(a,alpha) delta(b,d) delta(beta,c)
            #   ... wait, this is wrong. Let me be more careful.

            # <Phi_I| alpha(1)><beta(1) |Phi_J>
            # = (1/N_I N_J) sum_{(a,b) in I} sum_{(c,d) in J}
            #   <a(1)b(2)| |alpha(1)><beta(1)| |c(1)d(2)>
            # = (1/N_I N_J) sum_{a,b,c,d} <a|alpha><beta|c> <b|d>
            # = (1/N_I N_J) sum_{a,b,c,d} delta(a,alpha)*delta(c,beta)*delta(b,d)

            # I permutations
            I_perms = [(i, j)]
            if i != j:
                I_perms.append((j, i))
            J_perms = [(p, q)]
            if p != q:
                J_perms.append((q, p))

            for a, b in I_perms:
                for c, d in J_perms:
                    if b == d:
                        # Contributes to rho[a, c]
                        rho[a, c] += coeff / (N_I * N_J)

    # Multiply by 2 for spin: each spatial orbital is occupied by
    # alpha+beta spin in a singlet, so the spin-traced spatial 1-RDM
    # has Tr = N_electrons = 2.
    rho *= 2.0

    return rho


def compute_entanglement_measures(rho: np.ndarray) -> Dict[str, Any]:
    """Compute entanglement measures from the spatial 1-RDM.

    For a 2-electron singlet, the spin-orbital 1-RDM is:
        rho_spin = rho_spatial / 2  (each spin gets half)
    and the occupation numbers of the spatial 1-RDM sum to 2.

    We define entanglement using the spatial natural orbital occupation
    numbers n_i (eigenvalues of rho, summing to 2). The von Neumann
    entropy of the normalized 1-RDM (divided by N_e) measures orbital
    entanglement.

    Parameters
    ----------
    rho : array of shape (M, M)
        Spatial 1-RDM with Tr(rho) = 2.

    Returns
    -------
    dict with:
        'occupation_numbers': sorted eigenvalues of rho (descending)
        'von_neumann_entropy': S = -sum n_i/2 * log(n_i/2)
        'single_orbital_entropy': array of s_i for each natural orbital
        'total_correlation': sum of s_i
    """
    # Eigenvalues of the spatial 1-RDM
    occ, nat_orbs = np.linalg.eigh(rho)
    # Sort descending
    idx = np.argsort(occ)[::-1]
    occ = occ[idx]
    nat_orbs = nat_orbs[:, idx]

    # Clean up tiny negative eigenvalues from numerical noise
    occ = np.maximum(occ, 0.0)

    # Von Neumann entropy of the normalized 1-RDM
    # For 2 electrons: rho_norm = rho / 2, eigenvalues lambda_i = n_i / 2
    # S = -Tr(rho_norm log rho_norm) = -sum lambda_i log(lambda_i)
    lam = occ / 2.0
    S = 0.0
    for x in lam:
        if x > 1e-15:
            S -= x * np.log(x)

    # Single-orbital entanglement entropy
    # For each spin-orbital with occupation n (0 <= n <= 1):
    #   s = -n log(n) - (1-n) log(1-n)
    # But here we have spatial occupation numbers (0 <= n_i <= 2).
    # In the spin-orbital picture, each spatial orbital gives TWO
    # spin-orbitals with occupation n_i/2 each.
    # s_i = 2 * [-n_i/2 * log(n_i/2) - (1 - n_i/2) * log(1 - n_i/2)]
    s_orbital = np.zeros(len(occ))
    for k, n in enumerate(occ):
        p = n / 2.0  # spin-orbital occupation
        if p > 1e-15 and p < 1.0 - 1e-15:
            s_orbital[k] = 2.0 * (-p * np.log(p) - (1 - p) * np.log(1 - p))
        elif p > 1e-15:
            s_orbital[k] = 2.0 * (-p * np.log(p))
        # else: 0

    return {
        'occupation_numbers': occ,
        'natural_orbitals': nat_orbs,
        'von_neumann_entropy': S,
        'single_orbital_entropy': s_orbital,
        'total_correlation': np.sum(s_orbital),
    }
