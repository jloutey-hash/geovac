"""Second-route cross-checks from /weave geovac (2026-11-26), item 3.

Each test computes one number by two independent modules, in each module's own
convention, and states the wrong answer it rejects.  Source of the pairs:
docs/weave/2026-11-26_geovac.md, "Recommended order" item 3.

Pairs and what each route is:

1. Cross-centre nuclear attraction <a|-Z_B/r_B|b>, a and b on one centre.
   Route A: geovac.shibuya_wulfman (multipole expansion, split-region incomplete
   gamma radials, real spherical harmonics, terminating at L = l1 + l2).
   Route B: geovac.two_center_one_electron (prolate spheroidal coordinates,
   Mulliken A/B auxiliaries, exact sympy, complex Y_lm).  No shared code.
   Also the multi-zeta path of compute_cross_center_vne, using nodeless STO
   primitives (n_STO = l + 1), each of which IS the hydrogenic (n = l+1) orbital
   at Z = zeta (l+1), so route B reaches it as a sum over primitive pairs.

2. Slater R^k radial integrals.
   Exact: geovac.hypergeometric_slater.get_rk_float (k_orb = 1; R^k(Z) = Z R^k(1)).
   (a) geovac.sturmian_solver._slater_rk / _slater_rk_fast (500-point uniform grid).
       DISAGREED by 3-31 % (a doubled diagonal grid point); found here, fixed 2026-11-26.
   (b) the L = 0 Coulomb kernel of geovac.transcorrelated_sturmian (u = r12
       substitution), on Coulomb-Sturmian s radials at shared decay k.  The
       Sturmian R_{n0}(r; k) is the normalized hydrogenic ns orbital at Z = n k,
       so the diagonal (nn|nn) is (n k) R^0(ns ns; ns ns) at Z = 1.

3. H2 two-centre Coulomb-class integrals, zeta = 1, R = 1.4 (and two more points).
   geovac.neumann_vee (Paper 12 Neumann route, James-Coolidge basis
   e^{-alpha(xi1+xi2)} xi^j eta^l) can only represent densities that are a
   polynomial in eta times e^{-c xi}.  The (AA|BB) density 1s_A^2 = e^{-zeta R
   (xi + eta)} is NOT of that form, so the Neumann module cannot compute
   J = aabb_value(1s1s|1s1s) at all.  The object it CAN compute is the overlap
   density 1s_A 1s_B = (zeta^3/pi) e^{-zeta R xi}, i.e. the exchange integral
   K = (1s_A 1s_B | 1s_A 1s_B).  So pair 3 is tested on K:
   Neumann (j=k=l=m=0, alpha = zeta R/2) vs two_center_eri.exchange_value
   (exact_xi=True closed form) vs Sugiura's 1927 closed form (a third,
   literature route).  J itself is checked aabb_value vs its textbook closed form.

4. Fine structure: geovac.fine_structure.fine_structure_total (alpha^4 Breit-Pauli
   sum SO + Darwin + MV) vs the exact Dirac-Coulomb level
   E = [(n_r + gamma)/N_D - 1]/alpha^2, N_D from
   geovac.dirac_matrix_elements.dirac_principal_quantum_number.  Note that
   fine_structure._dirac_formula / verify_dirac_formula are the alpha^4 FORMULA,
   not the exact level, so they cannot serve as the second route.

5. Paper 28's F2: NOT TESTED.  qed_anomalous_moment's F2 = B / V_tree is the
   m_j-odd (magnetic) part of a three-point vertex with a probe photon;
   dirac_vertex.vertex_correction_* and qed_self_energy.vertex_correction_spectral
   are the m_j-independent scalar two-insertion spectral sum with no probe, which
   qed_anomalous_moment's own docstring shows has B = 0 (Wigner-Eckart).  They are
   different objects; no convention maps one onto the other.
"""
from __future__ import annotations

from fractions import Fraction
from typing import List, Tuple

import mpmath
import numpy as np
import pytest
import sympy as sp
from scipy.special import exp1

from geovac import shibuya_wulfman as sw
from geovac import two_center_one_electron as tc1


def _num(expr: sp.Expr, R: float) -> float:
    """Evaluate a two_center_one_electron expression at numeric R."""
    return float(sp.N(expr.subs(tc1.R, sp.nsimplify(R)), 30))


# =============================================================================
# Pair 1: shibuya_wulfman cross-centre V_ne vs exact two_center_one_electron
# =============================================================================

# (Z_orb, n1, l1, n2, l2, m, R, Z_nuc).  Several have l1 + l2 >= 2, so a
# multipole sum truncated below l1 + l2 changes the value.
P1_CASES: List[Tuple[int, int, int, int, int, int, float, int]] = [
    (1, 1, 0, 1, 0, 0, 1.4, 1),
    (2, 2, 1, 2, 1, 1, 2.0, 3),
    (1, 2, 0, 2, 1, 0, 1.6, 2),
    (3, 3, 2, 2, 0, 0, 1.2, 1),
    (2, 3, 1, 2, 1, -1, 2.5, 1),
    (2, 3, 2, 3, 2, 2, 1.8, 1),
]
P1_TOL = 1e-12    # measured agreement <= 5e-16 (Ha)


@pytest.mark.parametrize("case", P1_CASES)
def test_p1_cross_center_vne_matches_exact(case) -> None:
    """Rejects: a truncated multipole sum (L_max < l1 + l2), a wrong angular
    phase or Gaunt factor, or a radial normalization error in shibuya_wulfman.
    Nucleus at +R zhat from the orbital centre (nuc_parity = +1)."""
    Z, n1, l1, n2, l2, m, R, ZB = case
    v_sw = sw.compute_cross_center_vne_element(
        float(Z), n1, l1, m, n2, l2, m, float(ZB), R, L_max=l1 + l2)
    v_ex = -ZB * _num(tc1.VB(("A", Fraction(Z), n1, l1, m),
                             ("A", Fraction(Z), n2, l2, m)), R)
    assert abs(v_sw - v_ex) < P1_TOL, (case, v_sw, v_ex)


@pytest.mark.parametrize("case", P1_CASES[1:4])
def test_p1_cross_center_vne_parity_minus(case) -> None:
    """nuc_parity = -1 (nucleus at -R zhat from the orbital centre).  Exact route:
    orbitals on centre B (at +R zhat), nucleus at A (origin).
    Rejects: a missing or misplaced (-1)^L parity factor."""
    Z, n1, l1, n2, l2, m, R, ZB = case
    v_sw = sw.compute_cross_center_vne_element(
        float(Z), n1, l1, m, n2, l2, m, float(ZB), R, L_max=l1 + l2,
        nuc_parity=-1)
    v_ex = -ZB * _num(tc1.VA(("B", Fraction(Z), n1, l1, m),
                             ("B", Fraction(Z), n2, l2, m)), R)
    assert abs(v_sw - v_ex) < P1_TOL, (case, v_sw, v_ex)


def test_p1_multizeta_path_matches_exact() -> None:
    """compute_cross_center_vne(multi_zeta_basis=...) vs the exact route.

    Primitives are nodeless (n_STO = l + 1), so each normalized STO equals the
    hydrogenic (n = l+1, Z = zeta (l+1)) orbital and route B reaches every
    primitive pair.  Coefficients are arbitrary (not normalized): the matrix
    element is bilinear in them.
    Rejects: a wrong STO normalization, a dropped cross-exponent pair (i != j),
    or the multi-zeta dispatch silently falling back to the hydrogenic baseline.
    """
    from geovac.multi_zeta_orbitals import STO, MultiZetaOrbital

    zs = [Fraction(13, 10), Fraction(27, 10)]
    cs_ = [0.8, 0.35]
    zp = [Fraction(4, 5), Fraction(19, 10)]
    cp = [0.6, 0.5]
    mz_s = MultiZetaOrbital(1, 0, 2, tuple(STO(1, float(z)) for z in zs), tuple(cs_))
    mz_p = MultiZetaOrbital(2, 1, 6, tuple(STO(2, float(z)) for z in zp), tuple(cp))
    states = [(1, 0, 0), (2, 1, 0), (2, 1, 1)]
    R, ZB = 1.7, 2.0
    V = sw.compute_cross_center_vne(1.0, states, ZB, R, L_max=2,
                                    multi_zeta_basis={(1, 0): mz_s, (2, 1): mz_p})

    def prims(l: int):
        if l == 0:
            return [(c, z * 1, 1) for c, z in zip(cs_, zs)]       # Z = zeta * 1, n = 1
        return [(c, z * 2, 2) for c, z in zip(cp, zp)]            # Z = zeta * 2, n = 2

    def exact(s1, s2) -> float:
        (_, l1, m1), (_, l2, m2) = s1, s2
        if m1 != m2:
            return 0.0
        tot = 0.0
        for ci, Zi, ni in prims(l1):
            for cj, Zj, nj in prims(l2):
                tot += ci * cj * _num(tc1.VB(("A", Zi, ni, l1, m1),
                                             ("A", Zj, nj, l2, m2)), R)
        return -ZB * tot

    for i, s1 in enumerate(states):
        for j, s2 in enumerate(states):
            ex = exact(s1, s2)
            assert abs(V[i, j] - ex) < P1_TOL, (s1, s2, V[i, j], ex)
    # the s-p0 coupling must be present (nonzero): a test of a nonzero number
    assert abs(V[0, 1]) > 1e-3


# =============================================================================
# Pair 2: Slater R^k copies vs hypergeometric_slater (exact)
# =============================================================================

# (n1,l1,n3,l3 | n2,l2,n4,l4 | k, Z): electron 1 carries (n1,l1),(n3,l3).
P2_CASES = [
    ((1, 0, 1, 0, 1, 0, 1, 0, 0), 2.0),
    ((2, 1, 2, 1, 2, 1, 2, 1, 2), 1.0),
    ((1, 0, 2, 0, 1, 0, 2, 0, 0), 3.0),
    ((2, 0, 2, 1, 1, 0, 2, 1, 1), 1.5),
    ((3, 2, 3, 2, 2, 1, 2, 1, 2), 1.0),
]
RK_GRID_TOL = 1e-3   # relative; what a radial integral feeding a CI should meet


@pytest.mark.parametrize("fn_name", ["_slater_rk", "_slater_rk_fast"])
def test_p2_sturmian_solver_rk_matches_exact(fn_name: str) -> None:
    """Rejects: any R^k copy off the exact value by more than 0.1 %, and in particular the pre-2026-11-26 grid that
    counted the diagonal point twice (+3 to +31 %, e.g. R^0(1s1s;1s1s) at Z = 2 gave 1.32596 against 1.25). Found by
    this test as an xfail; fixed in geovac/sturmian_solver._slater_rk_trapezoid."""
    from geovac import sturmian_solver
    from geovac.hypergeometric_slater import get_rk_float
    fn = getattr(sturmian_solver, fn_name)
    worst = 0.0
    for (n1, l1, n3, l3, n2, l2, n4, l4, k), Z in P2_CASES:
        ex = Z * get_rk_float(n1, l1, n3, l3, n2, l2, n4, l4, k)
        got = fn(n1, l1, Z, n2, l2, Z, n3, l3, Z, n4, l4, Z, k)
        worst = max(worst, abs(got - ex) / abs(ex))
    assert worst < RK_GRID_TOL, f"{fn_name}: worst relative error {worst:.3e}"


TC_NG = 400
TC_NX = 200
TC_TOL = 1e-4   # relative; measured 6e-5 at Ng = 400 (4.7e-6 at the Ng = 1400 default)


@pytest.mark.parametrize("k", [1.0, 1.7])
def test_p2_tc_coulomb_kernel_matches_exact(k: float) -> None:
    """transcorrelated_sturmian L = 0 Coulomb kernel, contracted with
    Coulomb-Sturmian s densities, vs exact (n k) R^0(ns ns; ns ns; Z=1).
    Rejects: a kernel other than 1/max(r1, r2) (e.g. 1/min, 1/(r1+r2)), a
    dropped 1/(2 r1 r2) Jacobian, or a Sturmian radial normalized wrongly."""
    from geovac import transcorrelated_sturmian as ts
    from geovac.hypergeometric_slater import get_rk_float
    r, wr = ts.make_grid(k, Ng=TC_NG)
    K = ts.build_coul_kernel(r, nx=TC_NX)
    _, _, Rtab, W = ts.build_one_body(3, r, wr, k, 3.0)
    for n in (1, 2, 3):
        D = Rtab[n][0] ** 2 * W
        got = float(D @ K @ D)
        ex = (n * k) * get_rk_float(n, 0, n, 0, n, 0, n, 0, 0)
        assert abs(got - ex) / ex < TC_TOL, (k, n, got, ex)


# =============================================================================
# Pair 3: H2 Neumann route vs exact two-centre ERI engine (zeta = 1, R = 1.4)
# =============================================================================

P3_POINTS = [(1, 1.4), (1, 2.0), (Fraction(6, 5), 1.4)]
P3_TOL = 1e-12   # measured <= 3e-16


def _sugiura_K(zeta: float, R: float) -> float:
    """Sugiura (1927) closed form of (1s_A 1s_B | 1s_A 1s_B), Ei convention
    written with E1(x) = -Ei(-x)."""
    w = zeta * R
    S = np.exp(-w) * (1 + w + w * w / 3)
    Sp = np.exp(w) * (1 - w + w * w / 3)
    g = float(mpmath.euler)
    return (zeta / 5) * (-np.exp(-2 * w) * (-25 / 8 + 23 * w / 4 + 3 * w ** 2 + w ** 3 / 3)
                         + (6 / w) * (S ** 2 * (g + np.log(w)) - Sp ** 2 * exp1(4 * w)
                                      + 2 * S * Sp * exp1(2 * w)))


@pytest.mark.parametrize("pt", P3_POINTS)
def test_p3_neumann_exchange_matches_exact(pt) -> None:
    """Neumann V_ee of the single James-Coolidge function e^{-alpha(xi1+xi2)},
    alpha = zeta R / 2, is 4 (pi/zeta^3)^2 K (two symmetrized terms in bra and
    ket).  Rejects: a wrong Neumann prefactor (pi^2 R^5/8), a dropped Jacobian
    term, a wrong Q_l / P_l ordering, or a wrong alpha_tot doubling."""
    from geovac.hylleraas import HylleraasBasisFunction
    from geovac.neumann_vee import compute_vee_matrix_neumann
    from geovac.two_center_eri import exchange_value
    zeta, R = pt
    zf = float(zeta)
    bf = HylleraasBasisFunction(0, 0, 0, 0, 0, alpha=zf * R / 2)
    V = compute_vee_matrix_neumann([bf], R)[0, 0]
    K_neu = (zf ** 3 / np.pi) ** 2 * V / 4
    Zf = Fraction(zeta)
    K_ex = exchange_value(Zf, (1, 0, 0), (1, 0, 0), Zf, (1, 0, 0), (1, 0, 0), R,
                          exact_xi=True)
    K_sug = _sugiura_K(zf, R)
    assert abs(K_neu - K_ex) < P3_TOL, (pt, K_neu, K_ex)
    assert abs(K_neu - K_sug) < P3_TOL, (pt, K_neu, K_sug)


@pytest.mark.parametrize("pt", P3_POINTS)
def test_p3_aabb_coulomb_matches_closed_form(pt) -> None:
    """J = (1s_A 1s_A | 1s_B 1s_B): aabb_value vs the textbook closed form
    1/R - e^{-2w}(1/R + 11 zeta/8 + 3 w zeta/4 + w^2 zeta/6), w = zeta R.
    (The Neumann module cannot represent this density; see the module docstring.)
    Rejects: an aabb_value multipole or normalization error."""
    from geovac.two_center_eri import aabb_value
    zeta, R = pt
    zf, w = float(zeta), float(zeta) * R
    J = aabb_value(Fraction(zeta), (1, 0, 0), (1, 0, 0), Fraction(zeta), (1, 0, 0),
                   (1, 0, 0), R)
    J_cf = 1 / R - np.exp(-2 * w) * (1 / R + 11 * zf / 8 + 3 * w * zf / 4 + w * w * zf / 6)
    assert abs(J - J_cf) < P3_TOL, (pt, J, J_cf)


# =============================================================================
# Pair 4: alpha^4 fine structure vs the exact Dirac-Coulomb level
# =============================================================================

def _labels(n_max: int):
    for n in range(1, n_max + 1):
        for l in range(n):
            for kappa in [-(l + 1)] + ([l] if l >= 1 else []):
                yield n, kappa


def _exact_dirac(n: int, kappa: int, Z, a):
    """Exact Dirac-Coulomb binding energy in Hartree (c = 1/alpha)."""
    from geovac.dirac_matrix_elements import dirac_principal_quantum_number
    ND = dirac_principal_quantum_number(n, kappa, Z=Z, alpha=a)
    gam = sp.sqrt(kappa ** 2 - (Z * a) ** 2)
    return ((n - abs(kappa) + gam) / ND - 1) / a ** 2


def test_p4_fine_structure_is_alpha4_term_of_exact_dirac() -> None:
    """SYMBOLIC: series of the exact Dirac level through alpha^2 (in Hartree,
    i.e. through (Z alpha)^4 mc^2) equals -Z^2/2n^2 + fine_structure_total, for
    every (n, kappa) with n <= 3, Z symbolic.
    Rejects: any wrong SO, Darwin or mass-velocity coefficient (e.g. Darwin
    dropped, or MV's -3/4 changed)."""
    from geovac.dirac_matrix_elements import Z_sym
    from geovac.fine_structure import fine_structure_total
    a = sp.Symbol("a", positive=True)
    for n, kappa in _labels(3):
        E = _exact_dirac(n, kappa, Z_sym, a)
        ser = sp.series(E, a, 0, 4).removeO()
        fs = fine_structure_total(n, kappa, Z=Z_sym, alpha=a)
        diff = sp.simplify(ser - (-Z_sym ** 2 / (2 * n ** 2) + fs))
        assert diff == 0, (n, kappa, diff)


def test_p4_residual_scales_as_alpha6() -> None:
    """NUMERIC, Z = 1..3, n <= 3: D(alpha) = E_exact - (E_NR + E_FS) scales as
    alpha^4 in Hartree ((Z alpha)^6 mc^2): D(alpha)/D(alpha/2) = 16 to 0.5 %, and
    D / alpha^4 matches the textbook coefficient
    -Z^6/(8 n^3) [1/|k|^3 + 3/(n k^2) - 6/(n^2 |k|) + 5/(2 n^3)] to 0.5 %.
    Rejects: an E_FS wrong at alpha^2 (residual would scale as alpha^2, ratio 4)."""
    from geovac.fine_structure import fine_structure_total
    mpmath.mp.dps = 60
    alpha = sp.Rational(72973525693, 10 ** 13)
    for Z in (1, 2, 3):
        for n, kappa in _labels(3):
            def D(a):
                E = _exact_dirac(n, kappa, sp.Integer(Z), a)
                fs = fine_structure_total(n, kappa, Z=sp.Integer(Z), alpha=a)
                return sp.N(E - (-sp.Rational(Z ** 2, 2 * n ** 2) + fs), 50)
            d1, d2 = D(alpha), D(alpha / 2)
            ratio = float(d1 / d2)
            assert abs(ratio / 16 - 1) < 5e-3, (Z, n, kappa, ratio)
            k = abs(kappa)
            c6 = -sp.Rational(Z ** 6, 8 * n ** 3) * (
                sp.Rational(1, k ** 3) + sp.Rational(3, n * k ** 2)
                - sp.Rational(6, n ** 2 * k) + sp.Rational(5, 2 * n ** 3))
            coef = float(d1 / alpha ** 4)
            assert abs(coef / float(c6) - 1) < 5e-3, (Z, n, kappa, coef, float(c6))
