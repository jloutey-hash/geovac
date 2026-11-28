"""Second routes for three integral twins of the 2026-11-26 /weave of geovac
(docs/weave/2026-11-26_geovac.md, group A and "Recommended order" item 3).

tests/test_weave_second_routes.py already covers: shibuya_wulfman's on-axis element and multi-zeta path
against geovac.two_center_one_electron; sturmian_solver's R^k and the transcorrelated Coulomb kernel against
hypergeometric_slater; the Neumann exchange integral K and aabb_value's J against closed forms.
tests/test_casimir_ci.py already checks casimir_ci's exact R^k table against compute_rk_float.
tests/test_weave_twin_routes.py covers cross_block_h1 vs shibuya_wulfman. None of that is repeated here.
What is added, with what was found (measured 2026-11-27):

1. shibuya_wulfman, two paths no test had compared element-wise with an independent route.
   (a) compute_cross_center_vne_element_lam (bra and ket at different exponents) vs
       two_center_one_electron.VB with Z = lam * n per orbital: agreement <= 1.4e-16 Ha.
   (b) compute_cross_center_vne(direction=...) (the off-axis path balanced_coupled uses) vs an
       independent angular route: sum_L rad_L (4 pi/(2L+1)) sum_M Y_LM(n) <Y_i|Y_LM|Y_j>, with real
       harmonics built here from scipy's sph_harm_y and the Gaunt integrals by product quadrature on the
       sphere (exact for these degrees). The radial rad_L is shibuya_wulfman's own split-region integral,
       which test_weave_second_routes checks against the exact route on the axis; this test is about
       the rotation. The independent route reproduces the z-axis matrix to 1.2e-15.
       FOUND: for a nucleus in the xz-plane (phi = 0 or pi) the two agree to 1e-15; off that plane they
       disagree by up to 0.17 Ha (max |V| 0.55 Ha). The direction path returns, to 1e-15, the matrix for
       the nucleus at the MIRROR image (n_x, -n_y, n_z): in _build_rotation_matrix_real_sh the phase
       exp(-1j*m1*phi) has the wrong sign for its U convention (flipping it gives agreement to 8e-16,
       checked in memory, production NOT edited). Marked xfail(strict=True).
       Consequence, reasoned not measured: if this V_ne is the only geometry-dependent term of a
       Hamiltonian, every off-centre nucleus is mirrored consistently, the result is the Hamiltonian of
       the mirrored molecule (related by p_y-like sign flips), and energies, Pauli counts and 1-norms
       are unchanged. Planar molecules in the xz-plane (LiH, BeH2, H2O, H2S as set up in
       balanced_coupled) are unaffected; PH3, SiH4, GeH4 there have y != 0. No paper reports a balanced
       build of a non-planar molecule (grep of papers/, 2026-11-27).

2. Slater R^k copies vs hypergeometric_slater.compute_rk_float (exact; k_orb = 1, R^k(Z) = Z R^k(1)).
   (a) lattice_index._compute_rk_integrals (2000-point rectangle-rule Y^k), all 794 integrals at Z = 2,
       n_max = 3, recomputed with the disk cache redirected: worst |err| 1.9e-4 Ha, on (1s1s|1s1s)
       (1.250192 vs 5Z/8), the documented grid tolerance.
   (b) composed_qubit._compute_rk_integrals_block (casimir table + float evaluator): every integral at
       n_max = 3 to 1e-12 vs the exact engine, and key-by-key against lattice_index's grid integrals to
       the grid tolerance -- the two modules use the same 9-tuple key convention (electron 1 carries
       orbitals 1 and 3), and this is the test that the convention is the same, not just the values.
   (c) inter_fiber_coupling.slater_fk_integral (feeds the BeH2 inter-fiber exchange and composed_water,
       Paper 17). FOUND: both cumulative sums include the grid point r_i, so the diagonal is counted
       twice -- the defect fixed in sturmian_solver on 2026-11-26. On the module's own midpoint grid
       (dr = 10/300, monopole_inter_fiber_energy defaults) F^0(1s,1s) is +2.0 % high; the error halves
       with dr (2.0e-2, 1.0e-2, 5.0e-3 at n_r = 300, 600, 1200), first order, while the same sums with
       the diagonal weighted 1/2 give 1.1e-4, 2.4e-5, 6.0e-6. Marked xfail(strict=True).
   (d) casimir_ci._compute_rk_numerical: same doubled diagonal, +0.03 to +0.45 % at 20000 points. It has
       no caller in geovac/ (dead code; tests/test_casimir_ci.py checks it to 0.005 absolute, which the
       bias passes). Marked xfail(strict=True).

3. Paper 12's Neumann V_ee route vs two_center_eri.aabb_value on (AA|BB) integrals for H2-like pairs.
   neumann_vee's primitive (_vee_unsym_cached: Jacobian split, C_l eta moments, X_l xi double integrals,
   the same contraction compute_vee_matrix_neumann performs) takes densities xi^p eta^q e^{-alpha xi}.
   A one-centre density on A or B carries e^{-/+ beta eta} in addition, so it is Taylor-expanded in eta
   here (24 terms; truncation < 1e-17 for beta <= 3), which is what lets the Neumann route reach J at
   all (test_weave_second_routes could only test K). Densities from two_center_one_electron.orbital
   (exact polynomials in xi, eta). Agreement <= 7.8e-16 on (1s1s|1s1s) at R = 1.4 and 3.0,
   (2s2p0|2p0 2p0) at R = 2.0, and the heteronuclear (1s1s|2s2p0), Z_A = 1, Z_B = 2, R = 1.5.

Guard written as its own step (CLAUDE.md sec. 9); plants listed per test, fire-tested with
debug/qa/fire_test.py. For the xfail(strict) tests the plant is the fix, which makes them XPASS and fail.
"""
from __future__ import annotations

import warnings
from fractions import Fraction
from functools import lru_cache
from math import factorial
from typing import Dict, List, Tuple

import numpy as np
import pytest
import sympy as sp

from geovac import shibuya_wulfman as sw
from geovac import two_center_one_electron as tc1


def _num(expr: sp.Expr, R: float) -> float:
    return float(sp.N(expr.subs(tc1.R, sp.nsimplify(R)), 30))


# ============================================================================ twin 1
T1_TOL = 1e-12   # both routes closed form; measured <= 1.4e-16 (lam), 1.2e-15 (rotation)

# (lam_bra, n1, l1), (lam_ket, n2, l2), m, R, Z_nuc
T1_LAM_CASES = [
    ((Fraction(3, 2), 1, 0), (Fraction(4, 5), 2, 1), 0, 2.0, 1.3),
    ((Fraction(1), 1, 0), (Fraction(5, 2), 1, 0), 0, 1.4, 1.0),
    ((Fraction(7, 10), 2, 1), (Fraction(6, 5), 3, 2), 1, 1.7, 2.0),
    ((Fraction(2), 3, 0), (Fraction(9, 10), 2, 1), 0, 2.5, 1.0),
]


@pytest.mark.parametrize("case", T1_LAM_CASES)
def test_t1_lam_mismatched_exponents_match_exact(case) -> None:
    """<psi^{lam_a}|-Z_B/r_B|psi^{lam_b}>, bra and ket at different exponents, both on centre A.

    Rejects: the mismatched path using one exponent for both orbitals (plant in shibuya_wulfman
    '_hydrogenic_poly_coeffs_lam(lam_b, n2, l2)' -> '_hydrogenic_poly_coeffs_lam(lam_a, n2, l2)':
    fires), and a normalization of the lam radial that is right only at lam = Z/n.
    """
    (la, n1, l1), (lb, n2, l2), m, R, ZB = case
    v = sw.compute_cross_center_vne_element_lam(float(la), float(lb), n1, l1, m, n2, l2, m,
                                                ZB, R, L_max=l1 + l2)
    ex = -ZB * _num(tc1.VB(("A", la * n1, n1, l1, m), ("A", lb * n2, n2, l2, m)), R)
    assert abs(v - ex) < T1_TOL, (case, v, ex)


def _real_Y(l: int, m: int, th, ph):
    """Real harmonics, the standard convention shibuya_wulfman documents: m > 0 ~ cos(m phi),
    m < 0 ~ sin(|m| phi); (l=1: m = -1, 0, 1 is y, z, x)."""
    from scipy.special import sph_harm_y
    if m == 0:
        return np.real(sph_harm_y(l, 0, th, ph))
    Y = sph_harm_y(l, abs(m), th, ph)
    return np.sqrt(2) * (-1) ** m * (np.real(Y) if m > 0 else np.imag(Y))


_GX, _GW = np.polynomial.legendre.leggauss(16)
_TT, _PP = np.meshgrid(np.arccos(_GX), np.arange(32) * 2 * np.pi / 32, indexing="ij")
_WW = np.outer(_GW, np.full(32, 2 * np.pi / 32))


@lru_cache(maxsize=None)
def _real_gaunt(l1: int, m1: int, L: int, M: int, l2: int, m2: int) -> float:
    """int Y_{l1 m1} Y_{L M} Y_{l2 m2} dOmega, real harmonics; Gauss-Legendre x uniform phi,
    exact for total degree <= 31 in cos(theta) and |m| sums < 32."""
    return float(np.sum(_WW * _real_Y(l1, m1, _TT, _PP) * _real_Y(L, M, _TT, _PP)
                        * _real_Y(l2, m2, _TT, _PP)))


def _vne_direction_reference(Z: float, states, ZB: float, R: float, n_hat) -> np.ndarray:
    th, ph = np.arccos(n_hat[2]), np.arctan2(n_hat[1], n_hat[0])
    V = np.zeros((len(states), len(states)))
    for i, (n1, l1, m1) in enumerate(states):
        for j, (n2, l2, m2) in enumerate(states):
            s = 0.0
            for L in range(abs(l1 - l2), l1 + l2 + 1, 2):
                rad = sw._radial_split_integral(Z, n1, l1, n2, l2, L, R)
                ang = 4 * np.pi / (2 * L + 1) * sum(
                    _real_Y(L, M, th, ph) * _real_gaunt(l1, m1, L, M, l2, m2)
                    for M in range(-L, L + 1))
                s += rad * ang
            V[i, j] = -ZB * s
    return V


T1_STATES = [(n, l, m) for n in (1, 2, 3) for l in range(n) for m in range(-l, l + 1)]
T1_Z, T1_ZB, T1_R = 2.0, 1.0, 1.8


def _unit(th: float, ph: float) -> Tuple[float, float, float]:
    return (np.sin(th) * np.cos(ph), np.sin(th) * np.sin(ph), np.cos(th))


def test_t1_reference_reproduces_axis() -> None:
    """The reference route on the z axis equals shibuya_wulfman's on-axis matrix (itself checked
    against the exact two-centre route). Rejects a reference with a wrong real-harmonic or Gaunt
    convention (plant '4 * np.pi / (2 * L + 1)' -> '4 * np.pi / (2 * L + 3)': fires)."""
    Vz = sw.compute_cross_center_vne(T1_Z, T1_STATES, T1_ZB, T1_R, L_max=4)
    Vref = _vne_direction_reference(T1_Z, T1_STATES, T1_ZB, T1_R, (0.0, 0.0, 1.0))
    assert np.abs(Vref - Vz).max() < T1_TOL


@pytest.mark.parametrize("th,ph", [(1.0, 0.0), (2.2, np.pi)])
def test_t1_direction_in_xz_plane_matches_reference(th: float, ph: float) -> None:
    """Off-axis nucleus in the xz-plane (the H2O / H2S geometry of balanced_coupled), all l <= 2
    blocks of n <= 3. Rejects the inverse rotation (plant 'return D @ vne_z @ D.T' ->
    'return D.T @ vne_z @ D': fires) and any error in the theta part of the rotation."""
    n_hat = _unit(th, ph)
    Vsw = sw.compute_cross_center_vne(T1_Z, T1_STATES, T1_ZB, T1_R, L_max=4, direction=n_hat)
    Vref = _vne_direction_reference(T1_Z, T1_STATES, T1_ZB, T1_R, n_hat)
    assert np.abs(Vref).max() > 0.5
    assert np.abs(Vsw - Vref).max() < T1_TOL, np.abs(Vsw - Vref).max()


@pytest.mark.parametrize("th,ph", [(1.0, 0.7), (2.3, -2.1)])
def test_t1_direction_off_xz_plane_matches_reference(th: float, ph: float) -> None:
    """Generic direction (phi not 0 or pi). Was xfail(strict) until the 2026-11-27 fix of the phase
    sign in _build_rotation_matrix_real_sh (it returned V for the mirror nucleus (n_x, -n_y, n_z),
    0.15-0.17 Ha element error). Rejects the old sign (plant 'np.exp(1j * m1 * phi)' ->
    'np.exp(-1j * m1 * phi)')."""
    n_hat = _unit(th, ph)
    Vsw = sw.compute_cross_center_vne(T1_Z, T1_STATES, T1_ZB, T1_R, L_max=4, direction=n_hat)
    Vref = _vne_direction_reference(T1_Z, T1_STATES, T1_ZB, T1_R, n_hat)
    assert np.abs(Vsw - Vref).max() < T1_TOL, np.abs(Vsw - Vref).max()


# ============================================================================ twin 2
T2_GRID_TOL = 3e-4   # Ha; the corpus's documented grid-R^k tolerance (tests/test_weave_twin_routes.py
                     # pair 5; test_paper8_sturmian_he_table 5e-4); measured worst 1.92e-4
T2_EXACT_TOL = 1e-12


def _exact_rk(key: Tuple[int, ...], Z: float) -> float:
    """Lattice-index / composed key (n1,l1,n2,l2,n3,l3,n4,l4,k), electron 1 carrying 1 and 3."""
    from geovac.hypergeometric_slater import compute_rk_float
    n1, l1, n2, l2, n3, l3, n4, l4, k = key
    return Z * compute_rk_float(n1, l1, n3, l3, n2, l2, n4, l4, k)


@lru_cache(maxsize=1)
def _li_rk_fresh() -> Dict[Tuple[int, ...], float]:
    """LatticeIndex grid R^k at Z = 2, n_max = 3, recomputed (disk cache redirected to a temp file)."""
    import os
    import tempfile
    from geovac.lattice_index import LatticeIndex
    tmp = tempfile.mkdtemp(prefix="weave3_rk_")
    orig_rk, orig_f0 = LatticeIndex._rk_cache_path, LatticeIndex._slater_f0_cache_path
    LatticeIndex._rk_cache_path = staticmethod(lambda Z, n: os.path.join(tmp, f"rk_{Z}_{n}.npz"))
    LatticeIndex._slater_f0_cache_path = staticmethod(lambda Z, n: os.path.join(tmp, f"f0_{Z}_{n}.npz"))
    try:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            li = LatticeIndex(n_electrons=2, max_n=3, nuclear_charge=2,
                              vee_method="slater_full", h1_method="exact")
            return dict(li._compute_rk_integrals())
    finally:
        LatticeIndex._rk_cache_path, LatticeIndex._slater_f0_cache_path = orig_rk, orig_f0


@pytest.mark.slow   # the fresh 2000-point Y^k loop takes ~3 min; the default run reads a disk cache
def test_t2_lattice_index_grid_rk_matches_exact() -> None:
    """All 794 LatticeIndex R^k at Z = 2, n_max = 3 vs the exact engine.

    Rejects: a Y^k potential that double-counts the diagonal point or drops it (plant in lattice_index
    'inner = np.sum(f_r[:i + 1]' -> 'inner = np.sum(f_r[:i + 2]': fires), and a key convention with
    electrons swapped between positions 2 and 3.
    """
    rk = _li_rk_fresh()
    assert len(rk) == 794
    worst = max(abs(v - _exact_rk(key, 2.0)) for key, v in rk.items())
    assert worst < T2_GRID_TOL, worst


def _composed_block(Z: float) -> Dict[Tuple[int, ...], float]:
    from geovac.composed_qubit import _compute_rk_integrals_block
    states = [(n, l, m) for n in (1, 2, 3) for l in range(n) for m in range(-l, l + 1)]
    return _compute_rk_integrals_block(Z, states)


def test_t2_composed_block_matches_exact() -> None:
    """composed_qubit R^k block (casimir exact table, then the float evaluator), Z = 3, n_max = 3.

    Rejects: the table lookup with the key reordered (plant in composed_qubit
    'get_rk4(n1, l1, n3, l3, n2, l2, n4, l4, k)' -> 'get_rk4(n1, l1, n2, l2, n3, l3, n4, l4, k)': fires),
    and a Z scaling other than linear.
    """
    blk = _composed_block(3.0)
    assert len(blk) == 794
    worst = max(abs(v - _exact_rk(key, 3.0)) for key, v in blk.items())
    assert worst < T2_EXACT_TOL, worst


@pytest.mark.slow   # shares the fresh LatticeIndex computation above
def test_t2_composed_block_matches_lattice_index_keywise() -> None:
    """The two modules' 9-tuple keys mean the same integral: composed (exact) vs LatticeIndex (grid)
    key by key at Z = 2, same key set. Rejects: a convention mismatch between the two dicts, which
    neither module's own tests can see (plant in this file "blk = _composed_block(2.0)" ->
    "blk = _composed_block(2.002)": fires)."""
    blk = _composed_block(2.0)
    rk = _li_rk_fresh()
    assert set(blk) == set(rk)
    worst = max(abs(blk[key] - rk[key]) for key in rk)
    assert worst < T2_GRID_TOL, worst


T2_IFC_TOL = 5e-4   # relative; the same sums with the diagonal weighted 1/2 give 2.4e-5 and 1.2e-4 here
T2_IFC_CASES = [(1, 0, 1, 0, 1.0), (1, 0, 2, 0, 3.0)]   # (na, la, nb, lb, Z), F^0


@pytest.mark.parametrize("case", T2_IFC_CASES)
def test_t2_inter_fiber_slater_fk_matches_exact(case) -> None:
    """F^0 of hydrogenic densities on the module's midpoint grid (n_r = 600, r_max = 10).

    Was xfail(strict) until the 2026-11-27 fix (diagonal point weighted 1/2 in each cumulative sum;
    it had been counted in both, +1.0 % here, +2.0 % at the default n_r = 300). Rejects the doubled
    diagonal (plant in inter_fiber_coupling 'Q_B = (np.cumsum(P_B) - 0.5 * P_B) * dr' ->
    'Q_B = np.cumsum(P_B) * dr' and the same for T_B).
    """
    from geovac.composed_qubit import _radial_wf_grid
    from geovac.inter_fiber_coupling import slater_fk_integral
    na, la, nb, lb, Z = case
    n_r, r_max = 600, 10.0
    dr = r_max / n_r
    r = (np.arange(n_r) + 0.5) * dr
    PA = _radial_wf_grid(Z, na, la, r) ** 2 * r ** 2
    PB = _radial_wf_grid(Z, nb, lb, r) ** 2 * r ** 2
    got = slater_fk_integral(r, PA, PB, 0)
    ex = _exact_rk((na, la, nb, lb, na, la, nb, lb, 0), Z)
    assert abs(got - ex) / ex < T2_IFC_TOL, (case, got, ex)


T2_CC_CASES = [(1, 0, 1, 0, 1, 0, 1, 0, 0), (1, 0, 2, 0, 1, 0, 2, 0, 0), (4, 3, 4, 3, 4, 3, 4, 3, 6)]
T2_CC_TOL = 1e-4   # relative; 20000-point grid, a once-counted trapezoid is far below this


def test_t2_casimir_numerical_rk_matches_exact() -> None:
    """casimir_ci grid fallback, argument order (n1,l1,n3,l3,n2,l2,n4,l4,k) as compute_rk_float.

    Was xfail(strict) until the 2026-11-27 fix (it counted the diagonal point in both cumulative
    sums, +0.03 to +0.45 %). Rejects the doubled diagonal (plant in casimir_ci
    'Q = np.cumsum(q_w) - 0.5 * q_w' -> 'Q = np.cumsum(q_w)').
    """
    from geovac.casimir_ci import _compute_rk_numerical
    from geovac.hypergeometric_slater import compute_rk_float
    _compute_rk_numerical.cache_clear()
    for c in T2_CC_CASES:
        ex = compute_rk_float(*c)
        got = _compute_rk_numerical(*c)
        assert abs(got - ex) / abs(ex) < T2_CC_TOL, (c, got, ex)


# ============================================================================ twin 3
T3_NT = 24        # eta Taylor terms; remainder beta^25/25! e^beta < 1e-16 for beta <= 3
T3_TOL = 1e-12    # both routes closed form in float64; measured <= 7.8e-16


def _density(o1, o2, R: float):
    """conj(a) b for two orbitals on one centre: ({(i, j): coeff of xi^i eta^j}, alpha, beta) with
    density = poly * exp(-alpha xi - beta eta)."""
    P1, a1, c1 = tc1.orbital(o1)
    P2, a2, c2 = tc1.orbital(o2)
    assert c1 == c2 and o1[4] == o2[4] == 0
    poly = sp.Poly(sp.expand((P1 * P2).subs(tc1.R, sp.nsimplify(R))), tc1.xi, tc1.eta)
    rate = float(a1 + a2) * R / 2
    return {mono: float(c) for mono, c in poly.terms()}, rate, (rate if c1 == "A" else -rate)


def _neumann_aabb(o1, o2, o3, o4, R: float) -> float:
    from geovac import neumann_vee as nv
    d1, al1, b1 = _density(o1, o2, R)
    d2, al2, b2 = _density(o3, o4, R)
    assert abs(al1 - al2) < 1e-14   # the sigma Neumann primitive takes one xi exponent

    def taylor(d, b):
        out: Dict[Tuple[int, int], float] = {}
        for (i, j), c in d.items():
            for q in range(T3_NT + 1):
                out[(i, j + q)] = out.get((i, j + q), 0.0) + c * (-b) ** q / factorial(q)
        return out

    e1, e2 = taylor(d1, b1), taylor(d2, b2)
    qmax = max(j for (_, j) in list(e1) + list(e2)) + 2
    pmax = max(i for (i, _) in list(e1) + list(e2)) + 2
    L = qmax
    Cl = nv.compute_Cl_table(qmax, L)
    p_need = pmax + L + 2
    X = nv._precompute_Xl_table(L, pmax, al1, nv.compute_Al_table(L, p_need, al1),
                                nv.compute_Bl_table(L, p_need, al1),
                                nv.compute_Bl_table(L, p_need + pmax + L + 1, 2 * al1))
    pref = np.pi ** 2 * R ** 5 / 8.0
    return sum(c1 * c2 * nv._vee_unsym_cached(p1, p2, q1, q2, L, Cl, X, pref)
               for (p1, q1), c1 in e1.items() for (p2, q2), c2 in e2.items())


T3_CASES = [
    (("A", 1, 1, 0, 0), ("A", 1, 1, 0, 0), ("B", 1, 1, 0, 0), ("B", 1, 1, 0, 0), 1.4),
    (("A", 1, 1, 0, 0), ("A", 1, 1, 0, 0), ("B", 1, 1, 0, 0), ("B", 1, 1, 0, 0), 3.0),
    (("A", 1, 2, 0, 0), ("A", 1, 2, 1, 0), ("B", 1, 2, 1, 0), ("B", 1, 2, 1, 0), 2.0),
    (("A", 1, 1, 0, 0), ("A", 1, 1, 0, 0), ("B", 2, 2, 0, 0), ("B", 2, 2, 1, 0), 1.5),
]


@pytest.mark.parametrize("case", T3_CASES)
def test_t3_neumann_aabb_matches_two_center_eri(case) -> None:
    """(ab|cd), a,b on A and c,d on B, sigma pairs: Neumann (eta-Taylor densities through
    neumann_vee's primitive) vs two_center_eri.aabb_value.

    Rejects: a truncated Neumann sum (plant in this file 'L = qmax' -> 'L = 2': fires), a wrong eta
    moment in neumann_vee (plant 'C[0, p] = 2.0 / (p + 1)' -> 'C[0, p] = 2.0 / (p + 1.001)': fires),
    and a wrong-sign 2p0 or a wrong centre in aabb_value.
    """
    from geovac.two_center_eri import aabb_value
    o1, o2, o3, o4, R = case
    v_neu = _neumann_aabb(o1, o2, o3, o4, R)
    v_ex = aabb_value(Fraction(o1[1]), o1[2:], o2[2:], Fraction(o3[1]), o3[2:], o4[2:], R)
    assert abs(v_ex) > 1e-2
    assert abs(v_neu - v_ex) < T3_TOL, (case, v_neu, v_ex)
