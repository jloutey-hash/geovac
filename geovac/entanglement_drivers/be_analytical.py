"""EP-2N: Be closed-shell pair energies for the degenerate H_1 ground subspace.

Backs Paper 27's Be degenerate-perturbation entanglement entry through
``tests/test_paper27_entropy.py``.  Promoted verbatim (type hints and this
docstring added; no change to any computation; ``main`` not promoted) from
``debug/archive/misc/ep2N_be_analytical.py``, which remains in place as the
sprint record.
"""
from __future__ import annotations

from typing import Tuple

from geovac.casimir_ci import two_electron_integral

Orb = Tuple[int, int, int]


def two_e_int_singlet_pair(orb_a: Orb, orb_b: Orb, orb_c: Orb, orb_d: Orb,
                           Z: float) -> float:
    """<phi_a phi_b | 1/r12 | phi_c phi_d> via Gaunt-expansion engine."""
    na, la, ma = orb_a; nb, lb, mb = orb_b
    nc, lc, mc = orb_c; nd, ld, md = orb_d
    return two_electron_integral(na, la, ma, nb, lb, mb,
                                 nc, lc, mc, nd, ld, md, k_orb=Z)


def diag_E_for_pair(b_a: Orb, b_b: Orb, Z: float = 4) -> float:
    """Diagonal V_ee for closed-shell |1s^2, b_a, b_b; spatial-singlet>.

    If b_a == b_b: closed-shell sub-shell |1s^2 b^2>.
    Else (open n=2 pair, spatial singlet): symmetric.
    """
    s1 = (1, 0, 0)
    def J(x: Orb, y: Orb) -> float: return two_e_int_singlet_pair(x, y, x, y, Z)
    def K(x: Orb, y: Orb) -> float: return two_e_int_singlet_pair(x, y, y, x, Z)
    if b_a == b_b:
        J_ss = J(s1, s1); J_bb = J(b_a, b_a)
        J_sb = J(s1, b_a); K_sb = K(s1, b_a)
        return J_ss + J_bb + 4 * J_sb - 2 * K_sb
    return (J(s1, s1) + 2*J(s1, b_a) - K(s1, b_a)
            + 2*J(s1, b_b) - K(s1, b_b)
            + J(b_a, b_b) + K(b_a, b_b))
