"""Cross-checks between twin implementations named by the 2026-11-26 /weave of geovac
(docs/weave/2026-11-26_geovac.md, groups B and C).

Each pair computes the same object by two routes that had no element-wise comparison. Every test
names the wrong answer it rejects. Guard written as its own step (CLAUDE.md sec. 9) and fire-tested
with debug/qa/fire_test.py; the plants are listed in each docstring.

Pairs and what was found when they were written (measured 2026-11-26):

1. prolate_general_m (float64) vs prolate_recondition (mpmath), H2 basis j,l <= 1, mu <= 1 (16
   functions), R = 1.4, alpha = 1: S and H1 agree to 8e-16 of scale, V_ee to 2.8e-12 of scale (the
   float route does the ordered xi integral by graded-panel quadrature), the one-electron pieces
   _ov / _vne / _kin to 6e-15.
2. hylleraas_eckart closed forms vs recurrence: NOT independent -- closed_forms' production path
   (I_HE_cosh_polynomial) delegates to the recurrence on a cache miss, and its disk cache uses the
   recurrence encoding. The independent routes are (a) a B-series of the single-alpha factorial
   master, I_HE^cosh(L,M,N) = sum_k B^{2k}/(2k)! I(L, M+k, N; alpha), written here, and (b) the
   sympy oracle I_HE_cosh_symbolic on one cell. Agreement 5.5e-15 relative on 75 cells x 2 points.
3. cross_block_h1 vs shibuya_wulfman: the same object only for BOTH orbitals on one centre and the
   nucleus on the axis (cross_block_h1's primitive vne_ss_axial with z_A = z_B); its genuinely
   two-centre orbital pairs have no SW twin. The 2-D Gauss-Legendre quadrature converges to the SW
   closed form (|diff| <= 7e-6 Ha at 800 x 1600 points). At the module's DEFAULT grid (80 x 100,
   box 20) the error is 0.3-12% relative, and 1250x at a tiny 1s-2s element for Z = 3, R = 3.
4. level4_sigma_channel vs level4_multichannel at l_max = 0: same single-channel problem; the
   sigma module averages the nuclear term over theta by 32-point Gauss-Legendre, the multichannel
   module uses the exact k = 0 multipole 1/max(s, rho). The charge functions agree to 1e-13 away
   from the kink cos(alpha) = rho (where the theta average converges only ~1/n_quad); the
   adiabatic curve agrees to 1.5e-5 Ha at n_quad = 512 and is 4.3e-3 Ha off at the sigma module's
   default n_quad = 32.
5. casimir_ci (h1_method='exact', the physical one-body operator) vs LatticeIndex(slater_full,
   exact) for He: E differs by 1.83e-4 Ha at n_max = 2, 3 and 4 alike. The offset is LatticeIndex's
   2000-point grid R^k: its (1s1s|1s1s) is 1.250192 against the exact 5Z/8 = 1.25. Within the
   corpus's documented grid tolerance (tests/test_casimir_ci.py records 1.6e-4 between the grid
   and exact integral routes; tests/test_paper8_sturmian_he_table.py uses 5e-4), so not an xfail,
   but 1e-6 agreement is NOT available from LatticeIndex.
"""
from __future__ import annotations

import warnings
from fractions import Fraction
from functools import lru_cache

import mpmath as mp
import numpy as np
import pytest


# ============================================================================ pair 1
R_P1 = 1.4
ALPHA_P1 = 1.0
Z_PG = 1.0          # nuclear charge passed to the float route (the mp route hard-codes 1)
L_NEUMANN_PG = 16   # float route's Neumann cutoff (capped internally at the proven termination)


@lru_cache(maxsize=1)
def _p1_matrices():
    from geovac import neumann_vee_general_m as ngm
    from geovac import prolate_general_m as pg
    from geovac import prolate_recondition as pr
    with mp.workdps(30):
        idx = pr._product_index(1, 1, 1)
        fns = [pr.ProductFn(j, l, k, m, mu, ALPHA_P1) for (j, l, k, m, mu) in idx]
        A = ngm._mono_moments(2 * ALPHA_P1, 40)
        S_mp, H_mp = pr.one_body_mp(fns, ALPHA_P1, R_P1, A)
        V_mp = pr.vee_mp(fns, ALPHA_P1, R_P1, 16)
        f64 = lambda M: np.array(M.tolist(), dtype=float)  # noqa: E731
        S_mp, H_mp, V_mp = f64(S_mp), f64(H_mp), f64(V_mp)
    mom = pg.Moments(2 * ALPHA_P1, 40)
    S, H = pg.one_body(fns, R_P1, Z_PG, mom)
    V = pg.vee_matrix(fns, R_P1, pg.XiGrid(ALPHA_P1), l_neumann=L_NEUMANN_PG)
    return (S, S_mp), (H, H_mp), (V, V_mp)


def _scale_rel(a: np.ndarray, b: np.ndarray) -> float:
    return float(np.abs(a - b).max() / np.abs(b).max())


def test_p1_one_body_float_matches_mpmath():
    """S and H1 = T + V_ne, element by element, float64 vs mpmath, 16-function H2 basis.

    Rejects: a float route whose nuclear-attraction prefactor or charge differs from the mp route
    (plant Z_PG = 1.0 -> 1.001: fires), and any convention drift in the shared basis interface.
    """
    (S, S_mp), (H, H_mp), _ = _p1_matrices()
    assert S.shape == (16, 16)
    assert _scale_rel(S, S_mp) < 1e-13, _scale_rel(S, S_mp)
    assert _scale_rel(H, H_mp) < 1e-13, _scale_rel(H, H_mp)


def test_p1_vee_float_matches_mpmath():
    """V_ee (general-m Neumann sum, mu <= 1), float quadrature vs mpmath moment recurrence.

    Measured 2.8e-12 of scale. Rejects: a truncated Neumann sum on the float side
    (plant L_NEUMANN_PG = 16 -> 2: fires), and the mu-coupling (m != 0) terms dropped on either side.
    """
    _, _, (V, V_mp) = _p1_matrices()
    assert np.abs(V_mp).max() > 1.0  # non-trivial matrix
    assert _scale_rel(V, V_mp) < 1e-11, _scale_rel(V, V_mp)


def test_p1_one_electron_pieces_match():
    """_ov, _vne, _kin of the two modules on every (p, q, mu) / (ja, la, jb, lb, mu) up to 5/2/2.

    Rejects: a sign or factor error in one copy of the kinetic polynomial algebra, including the
    azimuthal mu^2 term (plant 'azi_scale = 1.0' -> '1.0001' scales the float azimuthal term: fires).
    """
    from geovac import neumann_vee_general_m as ngm
    from geovac import prolate_general_m as pg
    from geovac import prolate_recondition as pr
    azi_scale = 1.0
    mom = pg.Moments(2 * ALPHA_P1, 40)
    with mp.workdps(30):
        A = ngm._mono_moments(2 * ALPHA_P1, 40)
        worst = 0.0
        for p in range(6):
            for q in range(6):
                for mu in range(3):
                    for fa, fb in ((pg._ov, pr._ov), (pg._vne, pr._vne)):
                        a, b = fa(p, q, mu, mom), float(fb(p, q, mu, A))
                        worst = max(worst, abs(a - b) / max(abs(b), 1e-300))
        for ja in range(3):
            for la in range(3):
                for jb in range(3):
                    for lb in range(3):
                        for mu in range(3):
                            g, z = pg._kin(ja, la, jb, lb, mu, ALPHA_P1, mom)
                            G, Zm = pr._kin(ja, la, jb, lb, mu, ALPHA_P1, A)
                            G, Zm = float(G), float(Zm)
                            worst = max(worst, abs(g - G) / max(abs(G), 1e-12),
                                        abs(azi_scale * z - Zm) / max(abs(Zm), 1e-12))
    assert worst < 1e-13, worst


# ============================================================================ pair 2
AB_POINTS = [(1.5, 0.5), (1.2, 1.0)]


def _single_alpha_master(L: int, M: int, N: int, a: mp.mpf) -> mp.mpf:
    """I(L,M,N; alpha) = 4 (N+4M+6) (L+N+2M+5)! / [(2M+1)(2M+3)(N+2M+3)(N+2M+5)] (2 alpha)^-(L+N+2M+6)."""
    num = 4 * (N + 4 * M + 6) * mp.factorial(L + N + 2 * M + 5)
    den = (2 * M + 1) * (2 * M + 3) * (N + 2 * M + 3) * (N + 2 * M + 5)
    return mp.mpf(num) / den / (2 * a) ** (L + N + 2 * M + 6)


def _cosh_master_series(L: int, M: int, N: int, a: float, B: float) -> mp.mpf:
    """Expand cosh(B t) = sum B^{2k} t^{2k} / (2k)!; each term is the B = 0 master at M + k."""
    a, B = mp.mpf(a), mp.mpf(B)
    tot = mp.mpf(0)
    for k in range(400):
        t = B ** (2 * k) / mp.factorial(2 * k) * _single_alpha_master(L, M + k, N, a)
        tot += t
        if k > 5 and abs(t) < mp.mpf(10) ** -35 * abs(tot):
            return tot
    raise RuntimeError("series did not converge")


def test_p2_cosh_master_recurrence_and_closed_forms_match_series():
    """I_HE^cosh(L,M,N; alpha,B), L <= 4, M <= 2, N <= 4, at two (alpha, B): recurrence (float and
    exact Fraction evaluation) and closed_forms.I_HE_cosh_numeric against an independent B-series.

    Rejects: a recurrence that loses the cosh(B t) weight, i.e. returns the single-alpha master
    (plant 'evaluate(a, B)' -> 'evaluate(a, 0.0)': fires), or any coefficient error >= 1e-12.
    """
    from geovac import hylleraas_eckart_closed_forms as cf
    from geovac import hylleraas_eckart_recurrence as rc
    worst = 0.0
    with mp.workdps(40):
        for a, B in AB_POINTS:
            for L in range(5):
                for M in range(3):
                    for N in range(5):
                        ref = _cosh_master_series(L, M, N, a, B)
                        form = rc.I_HE_cosh_polynomial_recurrence(L, M, N)
                        v_rec = form.evaluate(a, B)
                        v_cf = cf.I_HE_cosh_numeric(L, M, N, a, B)
                        ve = form.evaluate_exact(Fraction(a), Fraction(B))
                        v_ex = mp.mpf(ve.numerator) / ve.denominator
                        for v in (v_rec, v_cf, v_ex):
                            worst = max(worst, float(abs(v - ref) / ref))
    assert worst < 1e-12, worst


def test_p2_sympy_oracle_one_cell():
    """The sympy oracle (the closed-form module's own independent route) on (1,1,1) at (1.5, 0.5)
    against the recurrence. Rejects the same wrong answers on the one cell sympy closes quickly
    (~3 s); plant 'evaluate(1.5, 0.5)' -> 'evaluate(1.5, 0.0)': fires."""
    from geovac import hylleraas_eckart_closed_forms as cf
    from geovac import hylleraas_eckart_recurrence as rc
    ex = cf.I_HE_cosh_symbolic(1, 1, 1)
    v_sym = float(ex.subs({cf._ALPHA: 1.5, cf._B: 0.5}))
    v_rec = rc.I_HE_cosh_polynomial_recurrence(1, 1, 1).evaluate(1.5, 0.5)
    assert abs(v_rec - v_sym) / abs(v_sym) < 1e-12, (v_rec, v_sym)


# ============================================================================ pair 3
P3_CASES = [(Z, n1, n2, R) for Z in (1.0, 3.0) for (n1, n2) in ((1, 1), (1, 2), (2, 2))
            for R in (1.4, 3.0)]
P3_N_FINE = 800


def _p3_pair(Z: float, n1: int, n2: int, R: float, N: int) -> tuple:
    from geovac import cross_block_h1 as cb
    from geovac import shibuya_wulfman as sw
    Z_ORB_QUAD = Z
    exact = sw.compute_cross_center_vne_element(Z, n1, 0, 0, n2, 0, 0, 1.0, R, L_max=4)
    fa = cb.make_orbital_callable(n1, 0, Z_ORB_QUAD)
    fb = cb.make_orbital_callable(n2, 0, Z_ORB_QUAD)
    box = 30.0 if Z < 2 else 12.0
    quad = cb.vne_ss_axial(fa, 0.0, fb, 0.0, R, 1.0, N, 2 * N, box, box)
    return exact, quad


@pytest.mark.parametrize("Z,n1,n2,R", P3_CASES)
def test_p3_cross_block_quadrature_converges_to_shibuya_wulfman(Z, n1, n2, R):
    """<ns_A | -Z_C/|r - R_C| | n's_A>, nucleus C on the axis at distance R: cross_block_h1's 2-D
    Gauss-Legendre primitive at 800 x 1600 points vs shibuya_wulfman's split-region closed form.

    Measured |diff| <= 6.7e-6 Ha, and the error falls by >= 9x from 100 to 800 points. Rejects:
    the two modules using different orbital exponents or normalizations (plant
    'Z_ORB_QUAD = Z' -> 'Z_ORB_QUAD = 1.01 * Z': fires), and a quadrature that converges to
    something else (plant 'P3_N_FINE = 800' -> 'P3_N_FINE = 100': fires the 2e-5 bound).
    """
    exact, quad = _p3_pair(Z, n1, n2, R, P3_N_FINE)
    assert abs(quad - exact) < 2e-5, (quad, exact)
    _, coarse = _p3_pair(Z, n1, n2, R, 100)
    assert abs(quad - exact) * 9 < abs(coarse - exact) + 1e-9, (quad, coarse, exact)


# ============================================================================ pair 4
R_P4 = 1.4
P4_LMAX = 0


def test_p4_charge_function_sigma_equals_multichannel_l0():
    """C_mol^{00}(alpha; rho): sigma module's theta-averaged potential (n_quad = 512) vs the
    multichannel l_max = 0 couplings (exact k = 0 multipole nuclear term + k = 0 Gaunt e-e term).

    60-point alpha grid, rho = 0.6. Away from the kinks cos(alpha) = rho, sin(alpha) = rho (50 of
    60 points, margin 0.05) the two agree to 1.0e-13; at the kink the Gauss-Legendre theta average
    converges only ~1/n_quad (4.4e-2, 1.1e-2, 2.3e-3, 2.7e-4 at n_quad = 32, 128, 512, 2048).
    Rejects: a missing 1/2 in the theta average or a different e-e monopole, and the sigma
    default's quadrature error off the kink (plant 'n_quad=512)' -> 'n_quad=32)': 3.0e-4, fires).
    """
    from geovac import level4_multichannel as mc
    from geovac import level4_sigma_channel as sc
    h = (np.pi / 2) / 61
    a = (np.arange(60) + 1) * h
    rho = 0.6
    C_sig = sc.compute_Cmol_00(a, rho, 1.0, n_quad=512)
    C_mc = (mc.compute_nuclear_coupling(0, 0, 0, 0, 0, 0, a, rho, 1.0)
            + mc._ee_coupling(0, 0, 0, 0, a, 0))
    d = np.abs(C_sig - C_mc)
    away = (np.abs(np.cos(a) - rho) > 0.05) & (np.abs(np.sin(a) - rho) > 0.05)
    assert away.sum() == 50
    assert d[away].max() < 1e-10, d[away].max()
    assert d.max() < 5e-3, d.max()


def test_p4_adiabatic_curve_sigma_equals_multichannel_l0():
    """U(R_e; R = 1.4) at four R_e: sigma solver (n_quad = 512) vs multichannel l_max = 0, both on
    the same 200-point alpha grid. Measured 1.5e-5 Ha; 4.3e-3 Ha at the sigma default n_quad = 32.

    Rejects: the multichannel solver at l_max = 0 not being the single sigma channel (plant
    'P4_LMAX = 0' -> 'P4_LMAX = 2' adds the (0,2)/(2,0)/(2,2) channels: fires).
    """
    from geovac import level4_multichannel as mc
    from geovac import level4_sigma_channel as sc
    Re = np.array([0.5, 1.0, 2.5, 4.0])
    U_sig = sc.compute_adiabatic_curve(R_P4, Re, 1.0, 200, 512)
    U_mc = mc.compute_adiabatic_curve_mc(R_P4, Re, l_max=P4_LMAX, Z=1.0, n_alpha=200)
    assert np.abs(U_sig - U_mc).max() < 5e-5, (U_sig, U_mc)


# ============================================================================ pair 5
P5_TOL = 3e-4   # documented grid-R^k tolerance; see module docstring


def _p5_energies(n_max: int) -> tuple:
    from geovac import casimir_ci as cc
    from geovac.lattice_index import LatticeIndex
    H = cc.build_graph_native_fci(2, n_max, h1_method='exact')
    e_c = float(np.linalg.eigvalsh(H)[0])
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        li = LatticeIndex(n_electrons=2, max_n=n_max, nuclear_charge=2,
                          vee_method="slater_full", h1_method="exact")
        r = li.compute_ground_state()
    e_l = float(np.ravel(r[0] if isinstance(r, tuple) else r)[0])
    return e_c, e_l


def test_p5_casimir_physical_h1_matches_lattice_index():
    """He ground state, n_max = 2 and 3: casimir_ci with the physical one-body operator vs
    LatticeIndex determinant FCI with exact h1 and full Slater V_ee.

    Measured E_casimir - E_LI = -1.827e-4 (n=2), -1.841e-4 (n=3). Rejects: the hop-augmented model
    on the casimir side (plant "h1_method='exact')" -> "h1_method='hybrid')": 56 mHa, fires), and
    a structural difference between the two CIs (a missing configuration class would make the
    offset grow with n_max; it is constant to 2e-6).
    """
    d = {}
    for n in (2, 3):
        e_c, e_l = _p5_energies(n)
        d[n] = e_c - e_l
        assert abs(d[n]) < P5_TOL, (n, e_c, e_l)
    assert abs(d[3] - d[2]) < 1e-5, d


def test_p5_offset_is_lattice_index_grid_integral():
    """Attribute the pair-5 offset: casimir's (1s1s|1s1s) is the exact 5Z/8 and its 1s^2 diagonal
    is -Z^2 + 5Z/8 = -2.75; LatticeIndex's grid value is 1.9e-4 high, the size of the energy offset.

    Rejects: an offset owned by the casimir side (plant '5 * 2 / 8' -> '5 * 2 / 8 + 2e-4': fires).
    """
    from geovac import casimir_ci as cc
    from geovac.lattice_index import LatticeIndex
    assert cc.two_electron_integral(1, 0, 0, 1, 0, 0, 1, 0, 0, 1, 0, 0, 2.0) == pytest.approx(
        5 * 2 / 8, abs=1e-14)
    H = cc.build_graph_native_fci(2, 2, h1_method='exact')
    assert H[0, 0] == pytest.approx(-4.0 + 1.25, abs=1e-14)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        li = LatticeIndex(n_electrons=2, max_n=2, nuclear_charge=2,
                          vee_method="slater_full", h1_method="exact")
    assert li.lattice.states[0] == (1, 0, 0)
    grid_err = li._eri[(0, 0, 0, 0)] - 1.25
    assert 1e-4 < grid_err < 3e-4, grid_err
