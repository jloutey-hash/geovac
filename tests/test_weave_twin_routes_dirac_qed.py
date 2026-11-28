"""Second routes from /weave geovac (2026-11-26), groups C and F.

docs/weave/2026-11-26_geovac.md lists two openings:

C. alpha^4 fine structure as a SYMBOLIC check against the exact Dirac level.
   Route A: geovac.dirac_ci.dirac_h1_diagonal, which sets
            h1 = -Z^2/(2 n^2) + fine_structure.fine_structure_total(n, kappa).
   Route B: the exact Dirac-Coulomb level, written out in this file (no geovac
            import), E = c^2 {[1 + (Z alpha)^2/(n - |kappa| + gamma)^2]^(-1/2) - 1},
            gamma = sqrt(kappa^2 - (Z alpha)^2), c = 1/alpha (Hartree), expanded by
            sympy.series.  "Order alpha^4" means (Z alpha)^4 m c^2, i.e. the
            alpha^2 term in Hartree.
   (tests/test_weave_second_routes.py pair 4 does the same series at n <= 3 against
   fine_structure_total directly; this file extends it to n = 4 and checks the
   dirac_ci wiring, which that test does not touch.)

F. Paper 28's F_2 tables (tab:g_minus_2, tab:mode_dependence).
   dirac_vertex.vertex_correction_* and qed_self_energy.vertex_correction_spectral
   are NOT a second route: they are the two-point, probe-free, m_j-blind sum
   Lambda(n_ext) of Paper 28 eq:vertex_correction, whose m_j-resolved form has
   B = 0 (eq:B_zero_two_point).  They share no intermediate with F_2 = B/V_mag and
   cannot reproduce any F_2 number.  The two are one object (guarded below).
   The second route used instead is an independent implementation of Paper 28's
   definitions (eq:three_point_vertex, eq:4CG_vertex, eq:B_three_point,
   eq:F2_def): own Racah-formula Clebsch-Gordan coefficients (floats; the module
   uses sympy.physics.wigner), and matrix algebra in the uncoupled
   |m_L, m_R> basis (vertex = coupled bra . T_g . coupled ket; the probe
   insertion as sum_j Q_j P Q_j) instead of the module's nested label loops.
   It shares the DEFINITION with qed_anomalous_moment, not the code.  It checks
   the implementation and the printed numbers, not the physics of the definition
   (whose normalization Paper 28 itself labels owed work).

Fire-tested with debug/qa/fire_test.py; the plants are named in each docstring.
"""
from __future__ import annotations

import math
from fractions import Fraction as Fr
from functools import lru_cache
from typing import Dict, List, Tuple

import numpy as np
import pytest
import sympy as sp

ALPHA_CODATA = 7.2973525693e-3          # CODATA 2018, as Paper 28's ratio column
SCHWINGER = ALPHA_CODATA / (2 * math.pi)


# =============================================================================
# Route C: alpha^4 fine structure vs the exact Dirac-Coulomb level
# =============================================================================

def _labels(n_max: int) -> List[Tuple[int, int]]:
    out = []
    for n in range(1, n_max + 1):
        for l in range(n):
            for kappa in [-(l + 1)] + ([l] if l >= 1 else []):
                out.append((n, kappa))
    return out


_A = sp.Symbol("a", positive=True)
_Z = sp.Symbol("Z", positive=True)


@lru_cache(maxsize=None)
def _exact_series_alpha2_coeff(n: int, kappa: int) -> sp.Expr:
    """Series of the exact Dirac level (Hartree) in alpha through alpha^2.
    Returns (E_0, E_2) with E = E_0 + E_2 alpha^2 + O(alpha^4)."""
    x = _Z * _A
    gam = sp.sqrt(kappa ** 2 - x ** 2)
    E = ((1 + x ** 2 / (n - abs(kappa) + gam) ** 2) ** sp.Rational(-1, 2) - 1) / _A ** 2
    ser = sp.expand(sp.series(E, _A, 0, 4).removeO())
    return sp.simplify(ser.coeff(_A, 0)), sp.simplify(ser.coeff(_A, 2))


def test_C_alpha4_fine_structure_is_series_of_exact_dirac() -> None:
    """SYMBOLIC, exact: for every (n, kappa) with n <= 4, Z symbolic, the exact
    Dirac level expanded through alpha^2 (Hartree) equals
    -Z^2/(2 n^2) + fine_structure_total(n, kappa) identically, and the series
    has no odd powers.
    Rejects: a wrong spin-orbit, Darwin or mass-velocity coefficient (plant:
    Darwin denominator 2 n^3 -> 3 n^3 in fine_structure.py: fires; plant: MV
    bracket -3/4 -> -1/2: fires)."""
    from geovac.fine_structure import fine_structure_total
    for n, kappa in _labels(4):
        e0, e2 = _exact_series_alpha2_coeff(n, kappa)
        assert sp.simplify(e0 + _Z ** 2 / (2 * n ** 2)) == 0, (n, kappa, e0)
        fs = sp.expand(fine_structure_total(n, kappa, Z=_Z, alpha=_A))
        assert sp.simplify(fs - e2 * _A ** 2) == 0, (n, kappa, fs, e2)


@pytest.mark.parametrize("alpha_num,Zs", [
    pytest.param(ALPHA_CODATA, (2,), marks=pytest.mark.slow),
    (0.05, (1, 2, 3)),
])
def test_C_dirac_ci_h1_is_the_alpha4_truncation(alpha_num: float, Zs: Tuple[int, ...]) -> None:
    """dirac_ci.dirac_h1_diagonal(Z, n_max=4) (Z = 2 at CODATA alpha; Z = 1, 2, 3
    at alpha = 0.05; the CODATA case is marked slow: ~40 s inside dirac_ci): (i) the label set is
    every (n, kappa) with n <= 4, each with multiplicity 2|kappa| (the m_j);
    (ii) each h1 equals E_0 + E_2 alpha^2 of the exact-Dirac series (route B
    above), with the fine-structure part h1 + Z^2/2n^2 matching E_2 alpha^2 to
    1e-10 relative plus 1e-15 absolute (float cancellation in h1 + Z^2/2n^2).  alpha = 0.05 magnifies the fine-structure part ~50x.
    Rejects: a mis-wired one-body term (plant 'h1[idx] = e_nr + e_fs' ->
    'h1[idx] = e_nr + 1.001 * e_fs' in dirac_ci.py: fires), or a kappa/n
    label mix-up between DiracLabel and fine_structure_total."""
    from geovac.dirac_ci import dirac_h1_diagonal, _build_spinor_labels
    labels = _build_spinor_labels(4)
    counts: Dict[Tuple[int, int], int] = {}
    for lab in labels:
        counts[(lab.n_fock, lab.kappa)] = counts.get((lab.n_fock, lab.kappa), 0) + 1
    assert counts == {(n, k): 2 * abs(k) for n, k in _labels(4)}
    for Z in Zs:
        h1 = dirac_h1_diagonal(Z, 4, alpha_num=alpha_num)
        assert len(h1) == len(labels)
        for idx, lab in enumerate(labels):
            n, kappa = lab.n_fock, lab.kappa
            _, e2 = _exact_series_alpha2_coeff(n, kappa)
            fs_ref = float(e2.subs(_Z, Z)) * alpha_num ** 2
            fs_got = h1[idx] + Z ** 2 / (2.0 * n ** 2)
            assert abs(fs_got - fs_ref) <= 1e-10 * abs(fs_ref) + 1e-15, (Z, n, kappa, fs_got, fs_ref)


# =============================================================================
# Route F: independent implementation of Paper 28's F_2 definition
# =============================================================================

@lru_cache(maxsize=None)
def _cg(j1: Fr, j2: Fr, j: Fr, m1: Fr, m2: Fr, m: Fr) -> float:
    """<j1 m1 j2 m2 | j m>, Racah formula, Condon-Shortley phase, floats."""
    if m1 + m2 != m or not (abs(j1 - j2) <= j <= j1 + j2):
        return 0.0
    if abs(m1) > j1 or abs(m2) > j2 or abs(m) > j:
        return 0.0
    f = math.factorial
    I = int
    pre = math.sqrt((2 * j + 1) * f(I(j1 + j2 - j)) * f(I(j1 - j2 + j)) * f(I(-j1 + j2 + j))
                    / f(I(j1 + j2 + j + 1)))
    pre *= math.sqrt(f(I(j1 + m1)) * f(I(j1 - m1)) * f(I(j2 + m2)) * f(I(j2 - m2))
                     * f(I(j + m)) * f(I(j - m)))
    s = 0.0
    k = 0
    while True:
        a = [k, j1 + j2 - j - k, j1 - m1 - k, j2 + m2 - k, j - j2 + m1 + k, j - j1 - m2 + k]
        if a[1] < 0 or a[2] < 0 or a[3] < 0:
            break
        if min(a) >= 0:
            d = 1
            for x in a:
                d *= f(I(x))
            s += (-1) ** k / d
        k += 1
    return pre * s


def _mrange(j: Fr) -> List[Fr]:
    return [-j + i for i in range(int(2 * j) + 1)]


@lru_cache(maxsize=None)
def _basis(n: int) -> Tuple[Fr, Fr, Tuple[Tuple[Fr, Fr], ...]]:
    """Dirac level n (CH): (j_L, j_R) = ((n+1)/2, n/2), uncoupled basis."""
    jL, jR = Fr(n + 1, 2), Fr(n, 2)
    return jL, jR, tuple((mL, mR) for mL in _mrange(jL) for mR in _mrange(jR))


@lru_cache(maxsize=None)
def _coupled(n: int, j: Fr, m: Fr) -> np.ndarray:
    jL, jR, idx = _basis(n)
    return np.array([_cg(jL, jR, j, mL, mR, m) for mL, mR in idx])


@lru_cache(maxsize=None)
def _T(ns: int, nt: int, jgL: Fr, jgR: Fr, mgL: Fr, mgR: Fr) -> np.ndarray:
    """Photon-polarization vertex in the uncoupled basis (target x source):
    the two SU(2) coupling CGs of Paper 28 eq:4CG_vertex."""
    sL, sR, si = _basis(ns)
    tL, tR, ti = _basis(nt)
    pos = {k: i for i, k in enumerate(ti)}
    M = np.zeros((len(ti), len(si)))
    for c, (mL1, mR1) in enumerate(si):
        k = (mL1 + mgL, mR1 + mgR)
        if k in pos:
            M[pos[k], c] = _cg(sL, jgL, tL, mL1, mgL, k[0]) * _cg(sR, jgR, tR, mR1, mgR, k[1])
    return M


def _allowed(a: int, b: int, q: int) -> bool:
    return q >= 1 and abs(a - b) <= q <= a + b and (a + b + q) % 2 == 1


def _channels(q: int) -> List[Tuple[Fr, Fr]]:
    return [(Fr(q + 1, 2), Fr(q - 1, 2)), (Fr(q - 1, 2), Fr(q + 1, 2))]


def _mu(q: int) -> int:
    return q * (q + 2)


@lru_cache(maxsize=None)
def _probe_sum(n: int, qp: int = 1) -> np.ndarray:
    """P = sum over probe channels and polarizations of T (n -> n)."""
    _, _, idx = _basis(n)
    P = np.zeros((len(idx), len(idx)))
    if _allowed(n, n, qp):
        for gL, gR in _channels(qp):
            for a in _mrange(gL):
                for b in _mrange(gR):
                    P = P + _T(n, n, gL, gR, a, b)
    return P


@lru_cache(maxsize=None)
def _probe_block(n: int, qp: int = 1) -> np.ndarray:
    """sum_j Q_j P Q_j: the probe keeps j_int (eq:three_point_vertex)."""
    jL, jR, _ = _basis(n)
    P = _probe_sum(n, qp)
    out = np.zeros_like(P)
    j = abs(jL - jR)
    while j <= jL + jR:
        U = np.array([_coupled(n, j, m) for m in _mrange(j)]).T
        Q = U @ U.T
        out += Q @ P @ Q
        j += 1
    return out


def _L3(n_ext: int, m: Fr, n_int: int, qp: int = 1) -> float:
    """One internal level of Gamma_probe(m_j) for j_ext = 1/2."""
    Pb = _probe_block(n_int, qp)
    if not Pb.any():
        return 0.0
    e = _coupled(n_ext, Fr(1, 2), m)
    lam4 = float(Fr(2 * n_int + 3, 2) ** 4)
    tot = 0.0
    for q in range(1, n_ext + n_int + 1):
        if not _allowed(n_ext, n_int, q):
            continue
        for c1 in _channels(q):
            for c2 in _channels(q):
                for a in _mrange(c1[0]):
                    for b in _mrange(c1[1]):
                        if abs(a) > c2[0] or abs(b) > c2[1]:
                            continue
                        T1 = _T(n_ext, n_int, c1[0], c1[1], a, b)
                        T3 = _T(n_int, n_ext, c2[0], c2[1], a, b)
                        tot += float(e @ T3 @ Pb @ T1 @ e) / (lam4 * _mu(q))
    return tot


def _dB(n_ext: int, n_int: int) -> float:
    return _L3(n_ext, Fr(1, 2), n_int) - _L3(n_ext, Fr(-1, 2), n_int)


def _vmag(n: int) -> float:
    P = _probe_sum(n)
    up, dn = _coupled(n, Fr(1, 2), Fr(1, 2)), _coupled(n, Fr(1, 2), Fr(-1, 2))
    return float(up @ P @ up - dn @ P @ dn)


def _rounds_to(x: float, printed: str) -> bool:
    """x rounds to the printed decimal string (half a unit of its last digit)."""
    mant, _, ex = printed.lower().partition("e")
    dec = len(mant.split(".")[1]) if "." in mant else 0
    half = 0.5 * 10.0 ** (-dec) * 10.0 ** (int(ex) if ex else 0)
    return abs(x - float(printed)) <= half * (1 + 1e-9)


def test_F_route_matches_qed_anomalous_moment_per_level() -> None:
    """Independent route vs qed_anomalous_moment.compute_vertex_3pt_single_level,
    each m_j separately, at (n_ext, n_int) = (1,0),(1,1),(1,2),(2,1),(2,2),(3,1),
    and V_mag at n_ext = 1..3; agreement to 1e-12 relative.
    Rejects: a propagator power error in the module (plant 'lam4 = lam ** 4' ->
    'lam4 = lam ** 3': fires), dropping the cross-channel loop-photon terms
    (plant 'for jgL2, jgR2 in chs2:' -> 'for jgL2, jgR2 in [c for c in chs2 if
    c == (jgL1, jgR1)]:': fires).  Not a wrong answer, so not used as a plant:
    restricting the probe to m_j' = m_j, whose off-diagonal terms contribute
    exactly zero to Gamma_probe (checked; the plant stays green, as it must)."""
    from sympy import Rational
    from geovac.qed_anomalous_moment import (
        compute_vertex_3pt_single_level, tree_level_probe_magnetic)
    for n_ext, n_int in [(1, 0), (1, 1), (1, 2), (2, 1), (2, 2), (3, 1)]:
        for m in (Fr(1, 2), Fr(-1, 2)):
            mod = float(compute_vertex_3pt_single_level(
                n_ext, Rational(1, 2), Rational(m.numerator, m.denominator), n_int))
            ind = _L3(n_ext, m, n_int)
            assert abs(mod - ind) <= 1e-12 * max(abs(mod), 1e-30), (n_ext, n_int, m, mod, ind)
            if n_int >= 1:
                assert mod != 0.0
    for n in (1, 2, 3):
        mod = float(tree_level_probe_magnetic(n, Rational(1, 2)))
        assert abs(mod - _vmag(n)) <= 1e-12 * abs(mod), (n, mod, _vmag(n))
    assert abs(_vmag(1) - 2 * (math.sqrt(2) / 3 - math.sqrt(3) / 9)) < 1e-14  # eq. after V_magnetic


# Paper 28 tab:g_minus_2, n_ext = 1: (n_int, Delta B, B_cumul, F2/[alpha/2pi])
_TAB_G2 = [
    (1, "6.96e-4", "6.96e-4", "1.074"),
    (2, "3.76e-6", "7.00e-4", "1.080"),
    (3, "2.85e-6", "7.02e-4", "1.084"),
    (4, "1.34e-7", "7.025e-4", "1.084"),
    (5, "1.25e-7", "7.027e-4", "1.084"),
    (6, "1.25e-8", "7.027e-4", "1.084"),
    (7, "1.36e-8", "7.027e-4", "1.084"),
    (8, "2.00e-9", "7.027e-4", "1.084"),
]


def test_F_paper28_table_g_minus_2() -> None:
    """Every printed entry of Paper 28 tab:g_minus_2 (n_ext = 1, n_int <= 8),
    to the printed precision, plus Delta B(n_int = 0) = 0 and V_mag = 0.5579.
    Rejects: the Hodge eigenvalue (q+1)^2 in place of mu_q = q(q+2) in the loop
    propagator (plant 'return q * (q + 2)' -> 'return (q + 1) ** 2' in this
    file: fires), and the n_int = 0 parity zero failing."""
    v = _vmag(1)
    assert _rounds_to(v, "0.5579")
    assert _dB(1, 0) == 0.0
    cum = 0.0
    for n_int, db_s, cum_s, ratio_s in _TAB_G2:
        db = _dB(1, n_int)
        cum += db
        assert _rounds_to(db, db_s), (n_int, db, db_s)
        assert _rounds_to(cum, cum_s), (n_int, cum, cum_s)
        assert _rounds_to(cum / v / SCHWINGER, ratio_s), (n_int, cum / v / SCHWINGER)


@pytest.mark.slow
def test_F_paper28_ratio_at_nmax12() -> None:
    """Paper 28 eq:F2_ratio at n_max = 12: B = 7.027e-4, ratio 1.084 (printed), and
    "stable at n_max = 8": every cutoff 8..12 rounds to 1.084 and lies within 1e-5
    relative of the n_max = 12 value.  At five figures the ratio is 1.0844 at
    n_max = 8 (1.084447) and 1.0845 from n_max = 9 on (1.084451 .. 1.084452), so
    Paper 28 wording corrected to match (2026-11-27).  (~10 s.)
    F_2 = B/V_mag itself is 1.25949e-3, which rounds to 1.2595e-3; Paper 28 printed
    1.2596e-3 (one unit in the fifth figure) until corrected 2026-11-27.  The
    guard pins the computed value.
    Rejects: as test_F_paper28_table_g_minus_2 (same plant fires)."""
    v = _vmag(1)
    cums = []
    cum = 0.0
    for n_int in range(13):
        cum += _dB(1, n_int)
        cums.append(cum)
    assert _rounds_to(cum, "7.027e-4")
    assert _rounds_to(cum / v / SCHWINGER, "1.084")
    assert _rounds_to(cum / v, "1.2595e-3")
    final = cum / v / SCHWINGER
    for c in cums[8:]:
        r = c / v / SCHWINGER
        assert _rounds_to(r, "1.084") and abs(r / final - 1) < 1e-5, r
    for c in cums[9:]:
        assert _rounds_to(c / v / SCHWINGER, "1.0845"), c / v / SCHWINGER


# Paper 28 tab:mode_dependence (n_max = 5): (n_ext, V_mag, B, ratio)
_TAB_MODE = [
    (2, "0.3893", "2.772e-4", "0.613"),
    (3, "0.3001", "1.290e-4", "0.370"),   # Paper 28 printed 1.296e-4 until 2026-11-27
    (4, "0.2445", "6.940e-5", "0.244"),
    (5, "0.2064", "4.139e-5", "0.173"),
]


@pytest.mark.slow
def test_F_paper28_table_mode_dependence() -> None:
    """Paper 28 tab:mode_dependence rows n_ext = 2..5 at n_max = 5 (the caption's
    cutoff), to printed precision.  (~5 s with the caches warm, ~60 s cold.)
    One printed entry disagreed: n_ext = 3, B was printed 1.296e-4 (corrected 2026-11-27), while this
    route (and the module, per-level agreement above) gives 1.2902e-4 at n_max = 5
    and 1.2913e-4 at n_max = 9; the row's own ratio 0.370 implies
    B = 0.370 x 0.3001 x alpha/2pi = 1.290e-4, and 1.296e-4 would give 0.372.
    The guard pins the computed value.
    Rejects: as test_F_paper28_table_g_minus_2 (same plant fires)."""
    for n_ext, v_s, b_s, r_s in _TAB_MODE:
        v = _vmag(n_ext)
        B = sum(_dB(n_ext, n_int) for n_int in range(6))
        assert _rounds_to(v, v_s), (n_ext, v)
        assert _rounds_to(B, b_s), (n_ext, B)
        assert _rounds_to(B / v / SCHWINGER, r_s), (n_ext, B / v / SCHWINGER)


def test_F_two_point_vertex_is_mj_independent() -> None:
    """Paper 28 eq:B_zero_two_point, the reason dirac_vertex / qed_self_energy
    cannot be an F_2 route: the polarization-summed two-point function built
    from the same four-CG vertices, with no probe, is the same for m_j = +1/2
    and -1/2 (to 1e-14 relative) and nonzero, at n_ext = 1, 2, n_int <= 3.
    Rejects: a vertex that breaks SU(2)_L x SU(2)_R covariance (plant in this
    file 'M[pos[k], c] = _cg(sL' -> 'M[pos[k], c] = (1 + mL1 / 10) * _cg(sL':
    fires)."""
    for n_ext in (1, 2):
        for n_int in range(4):
            vals = []
            for m in (Fr(1, 2), Fr(-1, 2)):
                e = _coupled(n_ext, Fr(1, 2), m)
                tot = 0.0
                for q in range(1, n_ext + n_int + 1):
                    if not _allowed(n_ext, n_int, q):
                        continue
                    for c1 in _channels(q):
                        for c2 in _channels(q):
                            for a in _mrange(c1[0]):
                                for b in _mrange(c1[1]):
                                    if abs(a) > c2[0] or abs(b) > c2[1]:
                                        continue
                                    T1 = _T(n_ext, n_int, c1[0], c1[1], a, b)
                                    T3 = _T(n_int, n_ext, c2[0], c2[1], a, b)
                                    tot += float(e @ T3 @ T1 @ e) / _mu(q)
                vals.append(tot)
            if any(_allowed(n_ext, n_int, q) for q in range(1, n_ext + n_int + 1)):
                assert vals[0] != 0.0, (n_ext, n_int)
            assert abs(vals[0] - vals[1]) <= 1e-14 * max(abs(vals[0]), 1e-30), (n_ext, n_int, vals)


def test_F_dirac_vertex_is_qed_self_energy_two_point_sum() -> None:
    """dirac_vertex.vertex_correction_shell_summed and
    qed_self_energy.vertex_correction_spectral are one object (Paper 28
    eq:vertex_correction): equal to 1e-14 at n_ext = 1, 2, n_max = 4, and the
    state-resolved loop agrees for one lattice state at n_fock = 2.
    Rejects: a drift between the two copies (plant in dirac_vertex.py
    'g_int = mpmath.mpf(2) * (n_int + 1) * (n_int + 2)' ->
    'g_int = mpmath.mpf(2) * (n_int + 1) * (n_int + 3)': fires)."""
    from geovac.dirac_vertex import (
        vertex_correction_shell_summed, vertex_correction_state_resolved)
    from geovac.qed_self_energy import vertex_correction_spectral
    from geovac.dirac_lattice import DiracLattice
    for n_ext in (1, 2):
        a = float(vertex_correction_shell_summed(n_ext, 4))
        b = float(vertex_correction_spectral(n_ext, 4))
        assert a > 0 and abs(a - b) <= 1e-14 * b, (n_ext, a, b)
    lat = DiracLattice(n_max=3, mode="s3")
    idx = next(i for i, lab in enumerate(lat.labels) if lab.n_fock == 2)
    sr = float(vertex_correction_state_resolved(lat, idx))
    ss = float(vertex_correction_spectral(1, 2))
    assert abs(sr - ss) <= 1e-14 * ss, (sr, ss)
