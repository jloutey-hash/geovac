"""Two-electron singlet FCI from (h1, eri) blocks of the composed builder.

Backs Paper 26 Sec. V.B/V.C (R-independent bond-block entropy, LiH core/bond
ratio) and the Paper 27 entropy-locus checks, through
``tests/test_paper26_molecular_entanglement.py`` and
``tests/test_paper27_entropy_locus.py``.  Promoted verbatim (type hints and this
docstring added; no change to any computation; the part drivers, plotting and
``main`` not promoted) from
``debug/archive/chemistry_qc_arc/entanglement_molecular.py``, which remains in
place as the sprint record.
"""
from __future__ import annotations

from typing import List, Tuple

import numpy as np

from geovac.molecular_spec import MolecularSpec, OrbitalBlock
from geovac.composed_qubit import build_composed_hamiltonian


def enumerate_singlet_configs(M: int) -> List[Tuple[int, int]]:
    """Enumerate 2-electron singlet configurations: (i, j) with i <= j.

    Each config represents:
      |Phi_{ij}> = [phi_i(1)phi_j(2) + phi_j(1)phi_i(2)] / N
    with N = 1 if i==j, sqrt(2) if i!=j.

    For m_total=0, we include all pairs (no m restriction for composed basis
    since the blocks may mix m values).
    """
    configs = []
    for i in range(M):
        for j in range(i, M):
            configs.append((i, j))
    return configs


def build_fci_matrix_from_integrals(h1: np.ndarray, eri: np.ndarray,
                                    configs: List[Tuple[int, int]], M: int) -> np.ndarray:
    """Build FCI Hamiltonian in singlet-adapted configuration basis.

    Parameters
    ----------
    h1 : (M, M) array
        One-electron integrals.
    eri : (M, M, M, M) array
        Two-electron integrals in chemist notation (pq|rs).
    configs : list of (i, j)
        Singlet configurations.

    Returns
    -------
    H : (n_configs, n_configs) array
    """
    n_configs = len(configs)
    H = np.zeros((n_configs, n_configs))

    for I, (i, j) in enumerate(configs):
        I_perms = [(i, j)]
        if i != j:
            I_perms.append((j, i))
        N_I = np.sqrt(float(len(I_perms)))

        for J in range(I, n_configs):
            p, q = configs[J]
            J_perms = [(p, q)]
            if p != q:
                J_perms.append((q, p))
            N_J = np.sqrt(float(len(J_perms)))

            me = 0.0
            for a, b in I_perms:
                for c, d in J_perms:
                    # One-body: <a|h1|c> * delta(b,d) + <b|h1|d> * delta(a,c)
                    if b == d:
                        me += h1[a, c]
                    if a == c:
                        me += h1[b, d]

                    # Two-body: chemist notation (ac|bd) - 0 for singlet
                    # In chemist notation, direct = (ac|bd), exchange = (ad|bc)
                    # For spatial singlet: <ab||cd> = (ac|bd)
                    # Actually for singlet spin-adapted:
                    # <Phi_I|V|Phi_J> involves (1/N_I N_J) * sum_perms
                    # direct Coulomb integral in chemist notation
                    me += eri[a, c, b, d]

            me /= (N_I * N_J)
            H[I, J] = me
            H[J, I] = me

    return H


def build_1rdm_from_singlet_ci(ci_coeffs: np.ndarray, configs: List[Tuple[int, int]],
                               n_spatial: int) -> np.ndarray:
    """Build spatial 1-RDM from singlet CI coefficients. Tr(rho) = 2."""
    rho = np.zeros((n_spatial, n_spatial))

    for I, (i, j) in enumerate(configs):
        for J, (p, q) in enumerate(configs):
            coeff = ci_coeffs[I] * ci_coeffs[J]
            if abs(coeff) < 1e-16:
                continue

            N_I = np.sqrt(2.0) if i != j else 1.0
            N_J = np.sqrt(2.0) if p != q else 1.0

            I_perms = [(i, j)]
            if i != j:
                I_perms.append((j, i))
            J_perms = [(p, q)]
            if p != q:
                J_perms.append((q, p))

            for a, b in I_perms:
                for c, d in J_perms:
                    if b == d:
                        rho[a, c] += coeff / (N_I * N_J)

    rho *= 2.0  # spin trace
    return rho


def compute_entanglement_entropy(rho: np.ndarray) -> Tuple[float, np.ndarray]:
    """Von Neumann entropy of normalized 1-RDM. rho has Tr=2."""
    occ = np.linalg.eigvalsh(rho)
    occ = np.sort(occ)[::-1]
    occ = np.maximum(occ, 0.0)

    # Normalize: lambda_i = n_i / 2
    lam = occ / 2.0
    S = 0.0
    for x in lam:
        if x > 1e-15:
            S -= x * np.log(x)

    return S, occ


def build_h2_bond_pair(R: float, max_n: int = 2
                       ) -> Tuple[np.ndarray, np.ndarray, int, float]:
    """Build H2 bond-pair Hamiltonian and return h1, eri, M."""
    spec = MolecularSpec(
        name='H2',
        blocks=[
            OrbitalBlock(
                label='H2_bond',
                block_type='bond_pair',
                Z_center=1.0,
                n_electrons=2,
                max_n=max_n,
            ),
        ],
        nuclear_repulsion_constant=1.0 / R,
        description=f'H2 bond-pair at R={R:.3f} bohr',
    )
    result = build_composed_hamiltonian(spec, verbose=False)
    return result['h1'], result['eri'], result['M'], result['nuclear_repulsion']
