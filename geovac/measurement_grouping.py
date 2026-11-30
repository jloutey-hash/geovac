"""
Measurement Grouping — Qubitwise-Commuting (QWC) Pauli Partitioning
====================================================================

Partitions a Pauli string Hamiltonian into qubitwise-commuting (QWC)
groups for efficient measurement on near-term quantum hardware.

Two Pauli strings qubitwise-commute if, on every qubit, either they
share the same Pauli operator or at least one has identity.  The number
of QWC groups determines the minimum number of distinct measurement
circuits needed to estimate all expectation values.

Algorithm: greedy sorted insertion (Verteletskyi et al., JCP 152,
124114, 2020).  Terms are sorted by descending |coefficient| (ties
broken by the Pauli string, so the count does not depend on round-off) and
inserted into the first compatible existing group.  This is O(N^2)
in the number of Pauli terms but fast enough for Q < 200.

Provides:
  - qwc_compatible : pure function checking QWC compatibility
  - qwc_groups     : greedy QWC partitioning
  - count_qwc_groups : convenience wrapper
  - MeasurementAnalysis : dataclass with group statistics
  - analyze_measurement_cost : full analysis
  - compare_measurement_cost : formatted comparison table

Author: GeoVac Development Team
Date: March 2026
"""

from dataclasses import dataclass
from typing import Dict, List, Tuple, Optional

import numpy as np

from openfermion import QubitOperator


# Type alias: a Pauli term is ((qubit, pauli_char), ...) as stored by OpenFermion
PauliTerm = Tuple[Tuple[int, str], ...]


# ---------------------------------------------------------------------------
# QWC compatibility check — pure function, no OpenFermion dependency
# ---------------------------------------------------------------------------

def qwc_compatible(term_a: PauliTerm, term_b: PauliTerm) -> bool:
    """
    Check if two Pauli terms qubitwise-commute (QWC).

    Two terms QWC if, on every qubit where both act non-trivially,
    they have the same Pauli operator.

    Parameters
    ----------
    term_a, term_b : PauliTerm
        Tuples of (qubit_index, pauli_char) pairs, e.g.
        ((0, 'X'), (2, 'Z')).  Identity qubits are omitted
        (OpenFermion convention).

    Returns
    -------
    bool
        True if the terms qubitwise-commute.

    Examples
    --------
    >>> qwc_compatible(((0, 'X'), (2, 'Z')), ((0, 'X'), (3, 'Y')))
    True   # qubit 0: both X; qubits 2,3: one is I
    >>> qwc_compatible(((0, 'X'), (1, 'Z')), ((0, 'Y'), (1, 'Z')))
    False  # qubit 0: X vs Y conflict
    """
    # Build qubit -> pauli map for term_a
    ops_a: Dict[int, str] = {q: p for q, p in term_a}

    # Check every qubit in term_b against term_a
    for q, p in term_b:
        if q in ops_a and ops_a[q] != p:
            return False

    return True


def _qwc_compatible_with_group(
    term: PauliTerm,
    group_ops: Dict[int, str],
) -> bool:
    """
    Check if a term is QWC-compatible with a group's merged operator map.

    Instead of checking against every term in the group, we maintain a
    merged dict mapping qubit -> required Pauli.  A new term is compatible
    iff it doesn't conflict on any qubit.

    Parameters
    ----------
    term : PauliTerm
        Candidate term.
    group_ops : dict
        Merged {qubit: pauli_char} for all terms already in the group.

    Returns
    -------
    bool
    """
    for q, p in term:
        if q in group_ops and group_ops[q] != p:
            return False
    return True


# ---------------------------------------------------------------------------
# Greedy sorted-insertion QWC grouping
# ---------------------------------------------------------------------------

QWC_TIE_RTOL = 1e-9


def _insertion_order(
    terms: List[Tuple[PauliTerm, complex]],
) -> List[Tuple[PauliTerm, complex]]:
    """Greedy insertion order: descending |coefficient|, with every run of
    magnitudes within QWC_TIE_RTOL (relative) of the run's largest treated as
    a tie and ordered by the Pauli string.

    Symmetry-equal coefficients differ only by float round-off, so without the
    tie-break their order -- and the greedy count -- follows the round-off.
    Runs rather than decimal rounding: many coefficients are exact binary
    fractions sitting on a decimal rounding boundary (0.12158203125)."""
    by_size = sorted(terms, key=lambda x: -abs(x[1]))
    out: List[Tuple[PauliTerm, complex]] = []
    i = 0
    while i < len(by_size):
        head = abs(by_size[i][1])
        j = i + 1
        while j < len(by_size) and head - abs(by_size[j][1]) <= QWC_TIE_RTOL * head:
            j += 1
        out.extend(sorted(by_size[i:j], key=lambda x: x[0]))
        i = j
    return out


def qwc_groups(
    qubit_op: QubitOperator,
) -> List[List[Tuple[PauliTerm, complex]]]:
    """
    Partition a QubitOperator into qubitwise-commuting (QWC) groups.

    Uses greedy sorted insertion: terms are sorted by descending
    |coefficient| (ties, to relative QWC_TIE_RTOL, by Pauli string), then each is placed into the first existing group
    where it is QWC-compatible.  If no group fits, a new group is created.

    Parameters
    ----------
    qubit_op : QubitOperator
        Pauli string Hamiltonian from Jordan-Wigner transformation.

    Returns
    -------
    list of list of (PauliTerm, complex)
        Each inner list is a QWC group.  Each element is
        (pauli_tuple, coefficient).

    References
    ----------
    Verteletskyi, Yen & Izmaylov, JCP 152, 124114 (2020).
    """
    terms = _insertion_order(list(qubit_op.terms.items()))
    if not terms:
        return []

    # Each Pauli string is two bit masks over the qubits (X: x; Z: z; Y: both),
    # packed into 64-bit words.  A group keeps the OR of its members' masks, and
    # a term fits a group when the two agree on every qubit both act on.  The
    # test against all existing groups is one vectorized pass, and the term goes
    # to the FIRST group that fits, so the partition is the same as the
    # term-by-term loop's (``_qwc_groups_reference``).
    n_qubits = 1 + max((q for term, _ in terms for q, _p in term), default=0)
    n_words = (n_qubits + 63) // 64

    def _masks(term: PauliTerm) -> Tuple[np.ndarray, np.ndarray]:
        x = [0] * n_words
        z = [0] * n_words
        for q, p in term:
            bit = 1 << (q % 64)
            if p != 'Z':
                x[q // 64] |= bit
            if p != 'X':
                z[q // 64] |= bit
        return np.array(x, dtype=np.uint64), np.array(z, dtype=np.uint64)

    cap = 64
    gx = np.zeros((cap, n_words), dtype=np.uint64)
    gz = np.zeros((cap, n_words), dtype=np.uint64)
    n_groups = 0
    members: List[List[Tuple[PauliTerm, complex]]] = []

    for term, coeff in terms:
        x, z = _masks(term)
        target = -1
        if n_groups:
            ax, az = gx[:n_groups], gz[:n_groups]
            overlap = (ax | az) & (x | z)
            clash = (((ax ^ x) | (az ^ z)) & overlap).any(axis=1)
            fits = np.flatnonzero(~clash)
            if fits.size:
                target = int(fits[0])
        if target < 0:
            if n_groups == cap:
                cap *= 2
                gx = np.concatenate([gx, np.zeros_like(gx)])
                gz = np.concatenate([gz, np.zeros_like(gz)])
            target = n_groups
            n_groups += 1
            members.append([])
        gx[target] |= x
        gz[target] |= z
        members[target].append((term, coeff))

    return members


def _qwc_groups_reference(
    qubit_op: QubitOperator,
) -> List[List[Tuple[PauliTerm, complex]]]:
    """The term-by-term greedy loop that ``qwc_groups`` vectorizes; kept as the
    reference its tests compare against."""
    terms = _insertion_order(list(qubit_op.terms.items()))
    groups: List[Tuple[List[Tuple[PauliTerm, complex]], Dict[int, str]]] = []
    for term, coeff in terms:
        placed = False
        for group_terms, group_ops in groups:
            if _qwc_compatible_with_group(term, group_ops):
                group_terms.append((term, coeff))
                for q, p in term:
                    group_ops[q] = p
                placed = True
                break
        if not placed:
            groups.append(([(term, coeff)], {q: p for q, p in term}))
    return [group_terms for group_terms, _ in groups]


def count_qwc_groups(qubit_op: QubitOperator) -> int:
    """Count the number of QWC measurement groups."""
    return len(qwc_groups(qubit_op))


# ---------------------------------------------------------------------------
# Analysis dataclass
# ---------------------------------------------------------------------------

@dataclass
class MeasurementAnalysis:
    """Statistics on QWC measurement grouping."""

    n_qwc_groups: int
    n_pauli_terms: int
    max_group_size: int
    min_group_size: int
    mean_group_size: float
    n_qubits: int

    def summary(self) -> str:
        """One-line summary string."""
        return (
            f"Q={self.n_qubits}, terms={self.n_pauli_terms:,}, "
            f"QWC_groups={self.n_qwc_groups}, "
            f"mean_size={self.mean_group_size:.1f}"
        )


def analyze_measurement_cost(qubit_op: QubitOperator) -> MeasurementAnalysis:
    """
    Full QWC measurement cost analysis.

    Parameters
    ----------
    qubit_op : QubitOperator
        Pauli string Hamiltonian.

    Returns
    -------
    MeasurementAnalysis
    """
    groups = qwc_groups(qubit_op)
    group_sizes = [len(g) for g in groups]

    # Determine n_qubits from the operator
    max_qubit = -1
    for term in qubit_op.terms:
        for q, _ in term:
            if q > max_qubit:
                max_qubit = q
    n_qubits = max_qubit + 1 if max_qubit >= 0 else 0

    return MeasurementAnalysis(
        n_qwc_groups=len(groups),
        n_pauli_terms=len(qubit_op.terms),
        max_group_size=max(group_sizes) if group_sizes else 0,
        min_group_size=min(group_sizes) if group_sizes else 0,
        mean_group_size=sum(group_sizes) / len(groups) if groups else 0.0,
        n_qubits=n_qubits,
    )


# ---------------------------------------------------------------------------
# Comparison table
# ---------------------------------------------------------------------------

def compare_measurement_cost(
    op_a: QubitOperator,
    op_b: QubitOperator,
    labels: Tuple[str, str] = ('GeoVac', 'Gaussian'),
) -> str:
    """
    Formatted comparison table of measurement costs for two Hamiltonians.

    Parameters
    ----------
    op_a, op_b : QubitOperator
        The two Pauli Hamiltonians to compare.
    labels : tuple of str
        Display names for the two systems.

    Returns
    -------
    str
        Multi-line formatted comparison table.
    """
    a = analyze_measurement_cost(op_a)
    b = analyze_measurement_cost(op_b)

    # Ratios (avoid division by zero)
    term_ratio = a.n_pauli_terms / max(1, b.n_pauli_terms)
    group_ratio = a.n_qwc_groups / max(1, b.n_qwc_groups)

    header = (
        f"{'Metric':<25} {labels[0]:>14} {labels[1]:>14} {'Ratio':>10}"
    )
    sep = f"{'-'*25} {'-'*14} {'-'*14} {'-'*10}"

    rows = [
        f"{'Qubits':<25} {a.n_qubits:>14} {b.n_qubits:>14} {'':>10}",
        f"{'Pauli terms':<25} {a.n_pauli_terms:>14,} {b.n_pauli_terms:>14,} {term_ratio:>10.2f}",
        f"{'QWC groups':<25} {a.n_qwc_groups:>14,} {b.n_qwc_groups:>14,} {group_ratio:>10.2f}",
        f"{'Max group size':<25} {a.max_group_size:>14} {b.max_group_size:>14} {'':>10}",
        f"{'Mean group size':<25} {a.mean_group_size:>14.1f} {b.mean_group_size:>14.1f} {'':>10}",
        f"{'Groups/term ratio':<25} "
        f"{a.n_qwc_groups / max(1, a.n_pauli_terms):>14.3f} "
        f"{b.n_qwc_groups / max(1, b.n_pauli_terms):>14.3f} {'':>10}",
    ]

    lines = ["", "=" * 68, header, sep] + rows + ["=" * 68, ""]
    return "\n".join(lines)
