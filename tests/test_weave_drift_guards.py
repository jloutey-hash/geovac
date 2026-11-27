"""Drift guards from the /weave report docs/weave/2026-11-26_geovac.md (item 1).

The report found four places where the same object is implemented more than
once in ``geovac/`` with nothing tying the copies together.  They agree today;
these tests make any future divergence fail loudly.  Each test names, in its
docstring, the wrong answer it rejects.

1. Wigner 3j / Gaunt copies  vs  sympy.physics.wigner (exact).
2. Fock-graph edge Laplacian L1: graph_qed_photon  vs  fock_graph_hodge.
3. Photon channels: qed_anomalous_moment.get_photon_channels  vs
   qed_vertex.so4_channel_count.
4. Dirac basis on S^3: dirac_s3  vs  full_dirac_operator_system  vs
   spectral_triple (degeneracies and |lambda|).
"""
from __future__ import annotations

import math
from collections import Counter
from functools import lru_cache
from typing import Callable, Dict, List, Tuple

import numpy as np
import pytest
import sympy as sp
from sympy import Rational
from sympy.physics.wigner import clebsch_gordan, gaunt as sp_gaunt, wigner_3j

TOL = 1e-12
JMAX_3J = 3
LMAX_GAUNT = 2


# ---------------------------------------------------------------------------
# Guard 1: Wigner 3j and Gaunt consensus
# ---------------------------------------------------------------------------

def _threej_cases(jmax: int) -> List[Tuple[int, int, int, int, int, int]]:
    """All integer (j1,j2,j3;m1,m2,m3) with j <= jmax, |m_i| <= j_i and
    m1+m2+m3 = 0.  The triangle rule is NOT imposed, so the triangle-
    violating cases (which must return exactly 0) are exercised too."""
    out = []
    for j1 in range(jmax + 1):
        for j2 in range(jmax + 1):
            for j3 in range(jmax + 1):
                for m1 in range(-j1, j1 + 1):
                    for m2 in range(-j2, j2 + 1):
                        m3 = -m1 - m2
                        if abs(m3) <= j3:
                            out.append((j1, j2, j3, m1, m2, m3))
    return out


# Selection-rule-violating cases each copy must return 0 for.
_FORBIDDEN_3J = [
    (1, 1, 3, 0, 0, 0),    # triangle violated
    (2, 1, 0, 0, 0, 0),    # triangle violated
    (1, 1, 1, 1, 0, 0),    # m-sum != 0
    (1, 1, 1, 0, 0, 0),    # odd J with all m = 0 (vanishes by symmetry)
    (2, 2, 2, 1, -1, 0),   # allowed, kept as a positive control (nonzero)
]


@lru_cache(maxsize=None)
def _ref3j(j1: int, j2: int, j3: int, m1: int, m2: int, m3: int) -> float:
    return float(wigner_3j(j1, j2, j3, m1, m2, m3))


def _threej_impls() -> Dict[str, Callable[..., float]]:
    from geovac import angular_integrals, casimir_ci, composed_qubit
    from geovac import sturmian_secular, sturmian_solver, tc_integrals
    from geovac.lattice_index import LatticeIndex
    return {
        "angular_integrals.wigner3j": angular_integrals.wigner3j,
        "sturmian_secular.wigner3j": sturmian_secular.wigner3j,
        "sturmian_solver._wigner3j": sturmian_solver._wigner3j,
        "tc_integrals._wigner3j": tc_integrals._wigner3j,
        "composed_qubit._wigner3j": composed_qubit._wigner3j,
        "casimir_ci._wigner3j": casimir_ci._wigner3j,
        "LatticeIndex._wigner3j": LatticeIndex._wigner3j,
    }


def test_threej_case_count() -> None:
    """Wrong answer rejected: a shrunken case grid (e.g. jmax = 2, or a
    dropped m loop) that would let the consensus test below pass on far
    fewer symbols than the 580 the /weave report measured."""
    assert len(_threej_cases(JMAX_3J)) == 580


@pytest.mark.parametrize("name", list(_threej_impls().keys()))
def test_threej_consensus_with_sympy(name: str) -> None:
    """Every 3j copy equals sympy's exact wigner_3j on all 580 j <= 3 cases.

    Wrong answer rejected: a copy whose Racah phase drifts (e.g.
    (-1)^(j1-j2+m3) instead of (-1)^(j1-j2-m3)), whose triangle factor
    loses the (a+b+c+1)! denominator, or which stops returning 0 on a
    selection-rule violation.  Any such copy differs from sympy by O(1)
    on many of these cases.
    """
    f = _threej_impls()[name]
    worst = 0.0
    for args in _threej_cases(JMAX_3J) + _FORBIDDEN_3J:
        worst = max(worst, abs(float(f(*args)) - _ref3j(*args)))
    assert worst <= TOL, f"{name}: max |3j - sympy| = {worst:.3e}"


def _gaunt_lm_cases(lmax: int) -> List[Tuple[int, int, int, int, int, int]]:
    """(l1,l2,l3,m1,m2,m3) with l <= lmax, all |m_i| <= l_i (no sum rule,
    so selection-rule zeros are exercised too)."""
    out = []
    for l1 in range(lmax + 1):
        for l2 in range(lmax + 1):
            for l3 in range(2 * lmax + 1):
                for m1 in range(-l1, l1 + 1):
                    for m2 in range(-l2, l2 + 1):
                        for m3 in range(-l3, l3 + 1):
                            out.append((l1, l2, l3, m1, m2, m3))
    return out


@lru_cache(maxsize=None)
def _ref_gaunt(l1: int, l2: int, l3: int, m1: int, m2: int, m3: int) -> float:
    """sympy: int Y_l1m1 Y_l2m2 Y_l3m3 dOmega (no conjugation)."""
    return float(sp_gaunt(l1, l2, l3, m1, m2, m3))


def test_gaunt_sturmian_secular() -> None:
    """sturmian_secular.gaunt(l1,l2,l3,m1,m2,m3) = int Y Y Y (no conj).

    Wrong answer rejected: a copy that conjugates one harmonic (an extra
    (-1)^m3 with m3 -> -m3), or drops the sqrt(1/4pi) in the prefactor.
    """
    from geovac.sturmian_secular import gaunt
    worst = max(abs(gaunt(*c) - _ref_gaunt(*c)) for c in _gaunt_lm_cases(LMAX_GAUNT))
    assert worst <= TOL, worst


def test_gaunt_xtc_angular_sparsity() -> None:
    """xtc_angular_sparsity.gaunt(l1,m1,l2,m2,l3,m3) = int Y Y Y (no conj),
    complex harmonics, argument order (l,m) pairs.

    Wrong answer rejected: same as the sturmian_secular copy, plus a swap
    of the (l,m)-pair argument order against sympy's (l1,l2,l3,m1,m2,m3).
    """
    from geovac.xtc_angular_sparsity import gaunt
    worst = 0.0
    for (l1, l2, l3, m1, m2, m3) in _gaunt_lm_cases(LMAX_GAUNT):
        worst = max(worst, abs(gaunt(l1, m1, l2, m2, l3, m3) - _ref_gaunt(l1, l2, l3, m1, m2, m3)))
    assert worst <= TOL, worst


def test_gaunt_tc_integrals() -> None:
    """tc_integrals._gaunt_integral(l1,m1,l2,m2,l3,m3)
    = int Y_l1m1 Y_l2m2 conj(Y_l3m3) dOmega = (-1)^m3 gaunt(l1,l2,l3,m1,m2,-m3).

    Wrong answer rejected: the unconjugated integral (no (-1)^m3, m3 kept),
    which differs in sign on odd m3 and is nonzero on the wrong m-shell.
    """
    from geovac.tc_integrals import _gaunt_integral
    worst = 0.0
    for (l1, l2, l3, m1, m2, m3) in _gaunt_lm_cases(LMAX_GAUNT):
        ref = (-1) ** (m3 % 2) * _ref_gaunt(l1, l2, l3, m1, m2, -m3)
        worst = max(worst, abs(_gaunt_integral(l1, m1, l2, m2, l3, m3) - ref))
    assert worst <= TOL, worst


def test_gaunt_ck_casimir_ci() -> None:
    """casimir_ci._gaunt_ck(l1,m1,l2,m2,k) is the Condon-Shortley c^k:
    c^k = sqrt(4pi/(2k+1)) int conj(Y_l1m1) Y_k,(m1-m2) Y_l2m2 dOmega,
    with conj(Y_l1m1) = (-1)^m1 Y_l1,-m1.

    Wrong answer rejected: a c^k missing the sqrt(4pi/(2k+1)) normalisation
    (off by a k-dependent factor), or with the opposite q = m2 - m1 sign
    convention (zero on every m1 != m2 case where the right one is not).
    """
    from geovac.casimir_ci import _gaunt_ck
    worst = 0.0
    for l1 in range(LMAX_GAUNT + 1):
        for l2 in range(LMAX_GAUNT + 1):
            for k in range(l1 + l2 + 2):
                for m1 in range(-l1, l1 + 1):
                    for m2 in range(-l2, l2 + 1):
                        q = m1 - m2
                        ref = (math.sqrt(4 * math.pi / (2 * k + 1))
                               * (-1) ** (m1 % 2)
                               * float(sp_gaunt(l1, k, l2, -m1, q, m2))) if abs(q) <= k else 0.0
                        worst = max(worst, abs(_gaunt_ck(l1, m1, l2, m2, k) - ref))
    assert worst <= TOL, worst


def test_gaunt_legendre_hyperspherical() -> None:
    """hyperspherical_angular.gaunt_integral(l1,k,l2) = int_{-1}^{1} P_l1 P_k P_l2 dx,
    checked against sympy's exact polynomial integral (independent of 3j).

    Wrong answer rejected: the closed form 2 (l1 k l2;000)^2 with the
    factor 2 dropped, or the (2g+1)! denominator replaced by (2g)!.
    """
    from geovac.hyperspherical_angular import gaunt_integral
    x = sp.Symbol("x")
    worst = 0.0
    for l1 in range(4):
        for k in range(7):
            for l2 in range(4):
                ref = float(sp.integrate(sp.legendre(l1, x) * sp.legendre(k, x)
                                         * sp.legendre(l2, x), (x, -1, 1)))
                worst = max(worst, abs(gaunt_integral(l1, k, l2) - ref))
    assert worst <= TOL, worst


def test_gaunt_lm_two_center_eri() -> None:
    """two_center_eri.gaunt_LM(l1,m1,l2,m2,L,M) = <Y_LM | conj(Y_l1m1) Y_l2m2>
    = int conj(Y_LM) conj(Y_l1m1) Y_l2m2 dOmega.  Reference built from
    Clebsch-Gordan coefficients (not from sympy.gaunt, which the module
    itself calls), using conj(Y_l1m1) = (-1)^m1 Y_l1,-m1 and
    int conj(Y_LM) Y_a,ma Y_b,mb = sqrt((2a+1)(2b+1)/(4pi(2L+1)))
        <a 0 b 0|L 0><a ma b mb|L M>.

    Wrong answer rejected: dropping either conjugation phase ((-1)^m1 or
    (-1)^M), which flips the sign of every odd-m1 (or odd-M) entry.
    """
    from geovac.two_center_eri import gaunt_LM
    lmax = 2
    worst = 0.0
    n = 0
    for l1 in range(lmax + 1):
        for l2 in range(lmax + 1):
            for L in range(abs(l1 - l2), l1 + l2 + 1):
                for m1 in range(-l1, l1 + 1):
                    for m2 in range(-l2, l2 + 1):
                        M = m2 - m1
                        if abs(M) > L:
                            continue
                        ref = ((-1) ** (m1 % 2)
                               * sp.sqrt(Rational((2 * l1 + 1) * (2 * l2 + 1), 2 * L + 1) / (4 * sp.pi))
                               * clebsch_gordan(l1, l2, L, 0, 0, 0)
                               * clebsch_gordan(l1, l2, L, -m1, m2, M))
                        worst = max(worst, abs(float(gaunt_LM(l1, m1, l2, m2, L, M)) - float(ref)))
                        n += 1
    assert n > 50
    assert worst <= TOL, worst


# ---------------------------------------------------------------------------
# Guard 2: Fock-graph edge Laplacian L1, two builders
# ---------------------------------------------------------------------------

@pytest.mark.parametrize("n_max", [2, 3, 4])
def test_fock_graph_L1_two_builders_agree(n_max: int) -> None:
    """graph_qed_photon.build_fock_graph(n_max).L1 and
    fock_graph_hodge.FockGraphHodge(n_max).edge_laplacian_numpy have the
    same edge count and the same sorted spectrum to 1e-10.

    Wrong answer rejected: a builder that drifts in its edge set (e.g. one
    side reading a weighted adjacency that zeroes or adds an edge) or in
    the n_max it builds.  NOT covered: the edge-orientation / incidence-sign
    convention.  The Fock graph is bipartite, so the signless |B|^T|B| is
    isospectral with B^T B and no spectral test can see a sign drift
    (fire-tested 2026-11-26: that plant stays green, as it must).
    """
    from geovac.fock_graph_hodge import FockGraphHodge
    from geovac.graph_qed_photon import build_fock_graph, compute_L1

    data = build_fock_graph(n_max)
    L1_a = np.array(data.L1.tolist(), dtype=float)
    L1_c, edges_c = compute_L1(n_max)
    hodge = FockGraphHodge(n_max)
    L1_b = np.asarray(hodge.edge_laplacian_numpy, dtype=float)

    assert data.E == hodge.n_edges == len(edges_c)
    assert L1_a.shape == L1_b.shape == (data.E, data.E)
    ev_a = np.sort(np.linalg.eigvalsh(L1_a))
    ev_b = np.sort(np.linalg.eigvalsh(L1_b))
    ev_c = np.sort(np.linalg.eigvalsh(np.array(L1_c.tolist(), dtype=float)))
    assert np.max(np.abs(ev_a - ev_b)) <= 1e-10
    assert np.max(np.abs(ev_a - ev_c)) <= 1e-10


# ---------------------------------------------------------------------------
# Guard 3: photon channel count, two implementations
# ---------------------------------------------------------------------------

def test_photon_channels_match_so4_channel_count() -> None:
    """len(get_photon_channels(n1, n2, q, ((n1+1)/2, n1/2), ((n2+1)/2, n2/2)))
    == so4_channel_count(n1, n2, q) for n1, n2 in 0..7, q in 0..16.

    These are the external pairs qed_anomalous_moment actually passes
    (both states in the same-sign ((n+1)/2, n/2) rep; see
    tree_level_probe_coupling and compute_vertex_3pt_single_level).

    Wrong answer rejected: the pre-2026-11-07 count that paired the + rep
    of n1 with the - rep (n2/2, (n2+1)/2) of n2 (its q-sum was
    2 min - 1 - delta, not 2 min); a dropped parity rule; or q = 0 allowed.
    Also asserts the documented q-sum 2*min(n1, n2) for both, so a change
    that breaks both copies the same way is still caught.
    """
    from geovac.qed_anomalous_moment import get_photon_channels
    from geovac.qed_vertex import so4_channel_count

    nonzero = 0
    for n1 in range(8):
        for n2 in range(8):
            jsL, jsR = Rational(n1 + 1, 2), Rational(n1, 2)
            jtL, jtR = Rational(n2 + 1, 2), Rational(n2, 2)
            qsum_a = qsum_b = 0
            for q in range(0, 17):
                a = len(get_photon_channels(n1, n2, q, jsL, jsR, jtL, jtR))
                b = so4_channel_count(n1, n2, q)
                assert a == b, (n1, n2, q, a, b)
                qsum_a += a
                qsum_b += b
                nonzero += a > 0
            assert qsum_a == qsum_b == 2 * min(n1, n2), (n1, n2, qsum_a, qsum_b)
    assert nonzero > 50


# ---------------------------------------------------------------------------
# Guard 4: Dirac basis on S^3, three implementations
# ---------------------------------------------------------------------------

@pytest.mark.parametrize("n_max", [1, 2, 3, 4])
def test_dirac_basis_three_implementations_agree(n_max: int) -> None:
    """Per level n_fock = 1..n_max and per chirality, the state counts and
    |lambda| agree across dirac_s3, full_dirac_operator_system.full_dirac_basis
    and spectral_triple.FockSpectralTriple (kappa = 0 diagonal part).

    Conventions: dirac_s3 defaults to the CH index n_ch = n_fock - 1 with
    |lambda| = n_ch + 3/2; the other two use n_fock with |lambda| = n_fock + 1/2.

    Wrong answer rejected: an off-by-one in the CH/Fock translation (e.g.
    |lambda| = n_fock + 3/2, or degeneracy 2(n_fock+1)(n_fock+2)), a basis
    that loses the l = n_fock - 1 shell or one chirality, or a spectral
    triple whose diagonal uses n_fock + 3/2.
    """
    from geovac import dirac_s3
    from geovac.full_dirac_operator_system import full_dirac_basis
    from geovac.spectral_triple import FockSpectralTriple

    # dirac_s3, both conventions
    s3_count: Counter = Counter()
    s3_labels: Counter = Counter()
    s3_abs: Dict[int, sp.Expr] = {}
    for n_fock in range(1, n_max + 1):
        n_ch = n_fock - 1
        assert dirac_s3.dirac_eigenvalue_abs(n_ch) == Rational(2 * n_ch + 3, 2)
        assert (dirac_s3.dirac_eigenvalue_abs(n_fock, convention="fock")
                == dirac_s3.dirac_eigenvalue_abs(n_ch, convention="ch"))
        assert (dirac_s3.dirac_degeneracy(n_fock, convention="fock")
                == dirac_s3.dirac_degeneracy(n_ch) == 2 * (n_ch + 1) * (n_ch + 2))
        s3_abs[n_fock] = dirac_s3.dirac_eigenvalue_abs(n_ch)
        for lab in dirac_s3.spinor_labels_at_n(n_ch):
            assert lab.n_fock == n_fock
            s3_count[(n_fock, lab.chirality)] += 1
            s3_labels[(n_fock, lab.l, lab.m, lab.chirality)] += 1
        for chi in (+1, -1):
            assert s3_count[(n_fock, chi)] == dirac_s3.dirac_degeneracy(n_ch, sector="weyl")

    # full_dirac_operator_system
    fb = full_dirac_basis(n_max)
    fb_count = Counter((b.n_fock, b.chirality) for b in fb)
    fb_labels = Counter((b.n_fock, b.l, b.two_m_j, b.chirality) for b in fb)
    assert fb_count == s3_count
    assert fb_labels == s3_labels
    assert sum(fb_count.values()) == dirac_s3.count_spinor_labels(n_max - 1)

    # spectral_triple: diagonal part at kappa = 0
    st = FockSpectralTriple(n_max=n_max, kappa=0)
    lam = st.diagonal_part
    chis = st._lattice.chirality
    st_count: Counter = Counter()
    for i, lab in enumerate(st.labels):
        chi = int(chis[i])
        st_count[(lab.n_fock, chi)] += 1
        assert lam[i, i] == chi * s3_abs[lab.n_fock], (i, lab, lam[i, i])
    assert st_count == s3_count
    assert st.dim_H == len(fb)
