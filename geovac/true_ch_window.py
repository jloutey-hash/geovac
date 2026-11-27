"""The true Camporesi-Higuchi window on S^3 = SU(2) (Paper 38's substrate).

What it is
==========
The *true window* at cutoff ``n_max`` is the span of the complete Dirac
eigenspaces of the Camporesi-Higuchi operator on the round unit S^3 with
``|lambda| <= n_max + 1/2``.  The Dirac spectrum is ``+-(n + 3/2)``, n >= 0,
with multiplicity ``(n+1)(n+2)`` for each sign, so the window keeps the levels
n = 0, ..., n_max - 1 of both signs: dimension ``2 sum_{n<n_max} (n+1)(n+2)``.
The truncated operator system ``O_{n_max}`` is the span of the compressions
``P a P`` of the multiplication operators by the matrix coefficients
``D^J_{M M'}`` of SU(2), with P the window projection.  Measured facts (frozen
in the tests below): band N = 2J + 1 compresses with rank N^2 for every
N <= 2 n_max and rank 0 above, so dim O = 5, 30, 91 at n_max = 1, 2, 3; and the
kernel of ``a -> [D, a]`` on O is exactly the scalars.

Paper 38 keystone
=================
This is the object on which Paper 38
(``papers/group1_operator_algebras/paper_38_su2_propinquity_convergence.tex``,
Sec. "Substrate: the true window", lem:band_injectivity, rem:dirac_degeneracy)
proves convergence to the round-S^3 spectral triple (the WH1 keystone).
Frozen falsifiers: ``tests/test_p38_true_ch_window.py`` (window, band
injectivity, commutator kernel; it carries a second, independent
Clebsch-Gordan-free construction that is checked against this module), and
the consumers ``tests/test_p38_gauge_window.py``,
``tests/test_p38_matrix_extension.py``, ``tests/test_p38_lifted_state_window.py``,
``tests/test_paper32_window_gauge_group.py``,
``tests/test_true_window_real_structure.py``.

Conventions
===========
* Hilbert space ``L^2(SU(2)) (x) C^2`` truncated to ``j <= n_max / 2``, with
  orthonormal basis ``sqrt(2j+1) D^j_{m m'} (x) e_s``; a basis label is the
  tuple ``(j, m, m', s)`` with ``j, m, m'`` as :class:`fractions.Fraction` and
  ``s in {0, 1}``; ``m`` runs ``j, j-1, ..., -j``.
* Dirac operator ``D = 2 sigma . J_R + 3/2``, where ``J_R`` is the spin-j
  matrices acting on the right index ``m'`` (identity on ``m``) and sigma the
  Pauli matrices on the spin index.  Its eigenvalues on the truncated space are
  the Camporesi-Higuchi ladder plus spurious top-shell values, which the window
  cut ``|lambda| <= n_max + 1/2`` removes; what survives is complete eigenspaces.
* Multiplication by ``D^J_{M M'}`` acts by Clebsch-Gordan coefficients on
  ``(m, m')`` (identity on spin), with the ``sqrt((2 j_1 + 1)/(2 j_2 + 1))``
  normalisation of the basis above.
* All arithmetic is float64 numpy; CG coefficients come from sympy exactly and
  are cast to float.

Internal prior art (and how this differs)
=========================================
* ``geovac/full_dirac_operator_system.py`` -- the *chirality-doubled* model:
  Weyl (+) and anti-Weyl (-) sectors in Fock labels (n, l, m_j), with the
  lifted multiplier block-diagonal, ``M^full = M^Weyl (+) M^Weyl``.  It has no
  sign-mixing blocks between positive and negative Dirac levels, so it misses
  the top band N = 2 n_max and its commutator kernel is larger than the
  scalars (10/14 at n_max = 2).  The true window keeps those blocks.
* ``geovac/operator_system.py`` (``TruncatedOperatorSystem``) -- the *scalar*
  operator system on hyperspherical harmonics (n, l, m) with Avery
  three-Y radial overlaps; no spinor bundle and no Dirac operator.
* ``geovac/spinor_operator_system.py`` -- the Weyl-only (single chirality)
  lift, on which the CH Dirac is diagonal in the Fock shell.

Here the construction is in the group (Peter-Weyl) basis of SU(2) itself,
so the full Dirac operator, both signs and the cross-sign multiplier blocks
come out of one Clebsch-Gordan build with no chirality bookkeeping.
"""
from __future__ import annotations

import itertools
from fractions import Fraction
from functools import lru_cache
from typing import Dict, List, Tuple

import numpy as np
from sympy import Rational
from sympy.physics.wigner import clebsch_gordan

__all__ = [
    "PAULI_X",
    "PAULI_Y",
    "PAULI_Z",
    "WINDOW_TOL",
    "Label",
    "clebsch_gordan_float",
    "spin_matrices",
    "build_dirac",
    "multiplication_operator",
    "window_operator_system",
]

PAULI_X: np.ndarray = np.array([[0, 1], [1, 0]], complex)
PAULI_Y: np.ndarray = np.array([[0, -1j], [1j, 0]], complex)
PAULI_Z: np.ndarray = np.array([[1, 0], [0, -1]], complex)

#: slack on the window cut |lambda| <= n_max + 1/2
WINDOW_TOL: float = 1e-9

Label = Tuple[Fraction, Fraction, Fraction, int]


@lru_cache(maxsize=None)
def clebsch_gordan_float(j1: Fraction, m1: Fraction, j2: Fraction, m2: Fraction,
                         J: Fraction, M: Fraction) -> float:
    """<j1 m1; j2 m2 | J M> as a float (exact sympy value, cast)."""
    if m1 + m2 != M:
        return 0.0
    R = lambda x: Rational(x.numerator, x.denominator)  # noqa: E731
    return float(clebsch_gordan(R(j1), R(j2), R(J), R(m1), R(m2), R(M)))


def spin_matrices(j: Fraction) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Spin-j matrices (J_x, J_y, J_z) in the basis m = j, j-1, ..., -j."""
    ms = [j - k for k in range(int(2 * j) + 1)]
    d = len(ms)
    jz = np.diag([float(m) for m in ms]).astype(complex)
    jp = np.zeros((d, d), complex)
    for a, m in enumerate(ms):
        if a > 0:
            jp[a - 1, a] = np.sqrt(float(j * (j + 1) - m * (m + 1)))
    return (jp + jp.conj().T) / 2, (jp - jp.conj().T) / (2j), jz


@lru_cache(maxsize=None)
def build_dirac(n_max: int) -> Tuple[List[Label], Dict[Label, int], np.ndarray,
                                     np.ndarray, np.ndarray]:
    """The truncated space j <= n_max/2 and D = 2 sigma.J_R + 3/2 on it.

    Returns ``(labels, idx, D, ev, U)``: the basis labels, label -> index map,
    the Dirac matrix, its ascending eigenvalues and eigenvectors (``eigh``).
    The window is ``U[:, |ev| <= n_max + 1/2 + WINDOW_TOL]``.  Cached; do not
    mutate the returned arrays.
    """
    js = [Fraction(k, 2) for k in range(0, n_max + 1)]
    labels: List[Label] = []
    for j in js:
        ms = [j - k for k in range(int(2 * j) + 1)]
        for m, mp, s in itertools.product(ms, ms, (0, 1)):
            labels.append((j, m, mp, s))
    idx = {lab: i for i, lab in enumerate(labels)}
    D = np.zeros((len(labels), len(labels)), complex)
    for j in js:
        d = int(2 * j) + 1
        jx, jy, jz = spin_matrices(j)
        blk_r = (2 * (np.kron(jx, PAULI_X) + np.kron(jy, PAULI_Y) + np.kron(jz, PAULI_Z))
                 + 1.5 * np.eye(2 * d))
        blk = np.kron(np.eye(d), blk_r)
        ms = [j - k for k in range(d)]
        ids = [idx[(j, m, mp, s)] for m in ms for mp in ms for s in (0, 1)]
        D[np.ix_(ids, ids)] = blk
    ev, U = np.linalg.eigh(D)
    return labels, idx, D, ev, U


def multiplication_operator(J: Fraction, M: Fraction, Mp: Fraction,
                            labels: List[Label], idx: Dict[Label, int]) -> np.ndarray:
    """Multiplication by the matrix coefficient D^J_{M M'} on the truncated
    space (Clebsch-Gordan on (m, m'), identity on spin; products leaving
    j <= n_max/2 are dropped)."""
    A = np.zeros((len(labels), len(labels)), complex)
    for (j1, m1, m1p, s) in labels:
        i1 = idx[(j1, m1, m1p, s)]
        for (j2, m2, m2p, s2) in labels:
            if s2 != s or m2 != m1 + M or m2p != m1p + Mp:
                continue
            if not (abs(j1 - J) <= j2 <= j1 + J):
                continue
            c = (clebsch_gordan_float(j1, m1, J, M, j2, m2)
                 * clebsch_gordan_float(j1, m1p, J, Mp, j2, m2p))
            if c != 0.0:
                A[idx[(j2, m2, m2p, s2)], i1] = np.sqrt(float((2 * j1 + 1) / (2 * j2 + 1))) * c
    return A


@lru_cache(maxsize=None)
def window_operator_system(n_max: int) -> Tuple[Dict[int, int], np.ndarray, np.ndarray,
                                                int, np.ndarray]:
    """Band ranks, compressed multipliers and compressed Dirac on the window.

    Returns ``(ranks, vecs, Dc, dimH, ev_kept)``: ``ranks[N]`` is the rank of the
    compressed band N = 2J+1 (N = 1 .. 2 n_max + 2); ``vecs`` stacks every
    compressed multiplier ``V^dag A V`` flattened (rows, all bands in order,
    (M, M') lexicographic with M = J, J-1, ...); ``Dc = V^dag D V``; ``dimH`` the
    window dimension; ``ev_kept`` the window eigenvalues.  Cached.
    """
    labels, idx, D, ev, U = build_dirac(n_max)
    keep = np.abs(ev) <= n_max + 0.5 + WINDOW_TOL
    V = U[:, keep]
    ev_kept = ev[keep]
    Dc = V.conj().T @ D @ V
    ranks: Dict[int, int] = {}
    vecs_all = []
    for N in range(1, 2 * n_max + 3):
        J = Fraction(N - 1, 2)
        Ms = [J - k for k in range(N)]
        vecs = []
        for M, Mp in itertools.product(Ms, Ms):
            A = multiplication_operator(J, M, Mp, labels, idx)
            T = V.conj().T @ A @ V
            vecs.append(T.reshape(-1))
        ranks[N] = int(np.linalg.matrix_rank(np.array(vecs), tol=1e-9))
        vecs_all.extend(vecs)
    return ranks, np.array(vecs_all), Dc, V.shape[1], ev_kept
