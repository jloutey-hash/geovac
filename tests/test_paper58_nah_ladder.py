"""Paper 58 Table II backing: the NaH determinant ladder.

Closes the last achievable OWED row. All-electron 12-electron NaH,
Na{1s,2s,2p x3,3s} + H{1s}, evaluated through geovac.noci_engine.

Two things this pins and one it does not:

  PINS the ladder energies at a stored grid point (R = 3.5 a0) to the six
  decimals recorded by the exploratory driver, the monotone improvement of the
  ladder, the fixed-R compactness against the paper's >=85% gate, and the
  Loewdin truncation damage at equal determinant count.

  PINS the provenance claim that makes Table II a prediction rather than a fit:
  the orbital exponents were optimized on the ISOLATED Na atom, so E(Na) at
  those exponents must reproduce -161.0845 Ha. If someone re-tunes the zetas
  against molecular data, this leg fails.

  RE-DERIVES the Table II well minimum (test_paper58_nah_well_minimum_reproduces,
  below): the three-determinant fragment-native PES minimizes at R_eq = 3.736 a0
  with D_e = 1.071 eV, reproducing the driver on its coarse 0.25-a0 grid. The
  fixed-geometry ladder here is where the binding mechanism lives.

Note on the reference D_e: the experimental comparison value 1.961 eV is the
primary spectroscopic determination of Huang et al., J. Chem. Phys. 133, 044301
(2010) (15815 cm^-1); Table II's percentage figures are quoted against it.
"""

from __future__ import annotations

import numpy as np
import pytest

pytest.importorskip("scipy", reason="engine needs scipy.special.hyp1f1")

from geovac import noci_engine as E  # noqa: E402

UP, DN = 0, 1
NA1S, NA2S, NA2PX, NA2PY, NA2PZ, NA3S, H1S = range(7)

# Exponents from the isolated-Na variational scan (CR-like); H fixed at 1.0.
# The molecular curve is therefore a fragment prediction, not a fit.
ZETA_NA = {"1s": 10.63, "2s": 3.3, "2p": 3.44, "3s": 0.836}
ZETA_H = 1.0
E_NA_REF = -161.08450909615843
E_H_REF = -0.4998280455961666

R_PIN = 3.5
Z_NA, Z_H_NUC = 11.0, 1.0

# Stored driver values at R = 3.5, total energies (electronic + V_NN).
STORED = {
    "cov (2 dets)": -161.606206,
    "cov+ionH (3 dets)": -161.622716,
    "all 4 dets": -161.623275,
    "FCI (91 dets)": -161.627326,
    "Loewdin cov (2 dets)": -161.518738,
    "Loewdin cov+ionH (3 dets)": -161.588999,
}
STORED_OVERLAPS = {"S_3s_H": 0.423888, "S_2pz_H": 0.045627}


def _shapes():
    sh = {"1s": E.STO6G_1S, "2s": E.STO3G_2S}
    for kind, (l, n_r) in (("2p", (1, 2)), ("3s", (0, 3))):
        a, dco, _q = E.fit_sto_shape(l, n_r)
        sh[kind] = (a, dco)
    return sh


def _na_orbitals(center, z, sh):
    a1, d1 = sh["1s"]
    a2, d2 = sh["2s"]
    ap, dp = sh["2p"]
    a3, d3 = sh["3s"]
    return [
        E.BasisFn(center, (0, 0, 0), a1 * z["1s"] ** 2, d1),
        E.BasisFn(center, (0, 0, 0), a2 * z["2s"] ** 2, d2),
        E.BasisFn(center, (1, 0, 0), ap * z["2p"] ** 2, dp),
        E.BasisFn(center, (0, 1, 0), ap * z["2p"] ** 2, dp),
        E.BasisFn(center, (0, 0, 1), ap * z["2p"] ** 2, dp),
        E.BasisFn(center, (0, 0, 0), a3 * z["3s"] ** 2, d3),
    ]


def _h_orbital(center, zeta, sh):
    a1, d1 = sh["1s"]
    return E.BasisFn(center, (0, 0, 0), a1 * zeta ** 2, d1)


def _ladders():
    core = [(o, sp) for o in (NA1S, NA2S, NA2PX, NA2PY, NA2PZ) for sp in (UP, DN)]
    cov_a = core + [(NA3S, UP), (H1S, DN)]
    cov_b = core + [(H1S, UP), (NA3S, DN)]
    ion_h = core + [(H1S, UP), (H1S, DN)]        # Na+ H-
    ion_na = core + [(NA3S, UP), (NA3S, DN)]     # Na- H+
    return {
        "cov (2 dets)": [cov_a, cov_b],
        "cov+ionH (3 dets)": [cov_a, cov_b, ion_h],
        "all 4 dets": [cov_a, cov_b, ion_h, ion_na],
    }


def _nah_integrals(R, sh):
    orig = np.array([0.0, 0.0, 0.0])
    hpos = np.array([0.0, 0.0, float(R)])
    orbs = _na_orbitals(orig, ZETA_NA, sh) + [_h_orbital(hpos, ZETA_H, sh)]
    s, h, g = E.integral_set_md(orbs, [(orig, Z_NA), (hpos, Z_H_NUC)])
    vnn = Z_NA * Z_H_NUC / float(R)
    return s, h, g, vnn


@pytest.mark.slow
def test_paper58_nah_zetas_are_atom_only():
    """Provenance: the exponents reproduce the ISOLATED-atom energies.

    This is what makes Table II a prediction. If the zetas were ever re-tuned
    against molecular data, E(Na) would drift and this leg would fail.
    """
    sh = _shapes()
    orig = np.array([0.0, 0.0, 0.0])

    orbs = _na_orbitals(orig, ZETA_NA, sh)
    s, h, g = E.integral_set_md(orbs, [(orig, Z_NA)])
    ht, gt = E.transform_integrals(E.lowdin_orbitals(s), h, g)
    e_na = E.fci_ground(ht, gt, 11)
    assert abs(e_na - E_NA_REF) < 1e-6, (
        f"E(Na) = {e_na:.8f} vs stored {E_NA_REF:.8f}; the isolated-atom "
        "exponent provenance of Table II has changed"
    )

    chi = _h_orbital(orig, ZETA_H, sh)
    s1, h1, _ = E.integral_set_md([chi], [(orig, 1.0)])
    e_h = h1[0, 0] / s1[0, 0]
    assert abs(e_h - E_H_REF) < 1e-6, f"E(H) = {e_h:.8f} vs {E_H_REF:.8f}"


@pytest.mark.slow
def test_paper58_nah_ladder_reproduces_stored_row():
    """Table II ladder at R = 3.5 a0, pinned to the stored six decimals."""
    sh = _shapes()
    s, h, g, vnn = _nah_integrals(R_PIN, sh)

    assert abs(s[NA3S, H1S] - STORED_OVERLAPS["S_3s_H"]) < 1e-5
    assert abs(s[NA2PZ, H1S] - STORED_OVERLAPS["S_2pz_H"]) < 1e-5

    got = {}
    for label, dets in _ladders().items():
        e, _cond = E.noci_ground_gensc(dets, s, h, g)
        got[label] = e + vnn

    ht, gt = E.transform_integrals(E.lowdin_orbitals(s), h, g)
    got["FCI (91 dets)"] = E.fci_ground(ht, gt, 12) + vnn

    s_id = np.eye(7)
    for src, dst in (("cov (2 dets)", "Loewdin cov (2 dets)"),
                     ("cov+ionH (3 dets)", "Loewdin cov+ionH (3 dets)")):
        e, _ = E.noci_ground_gensc(_ladders()[src], s_id, ht, gt)
        got[dst] = e + vnn

    for label, want in STORED.items():
        assert abs(got[label] - want) < 1e-5, (
            f"{label}: {got[label]:.6f} vs stored {want:.6f}"
        )

    # Monotone improvement down the ladder, and FCI is the variational floor.
    assert (got["cov (2 dets)"] > got["cov+ionH (3 dets)"]
            > got["all 4 dets"] > got["FCI (91 dets)"]), (
        f"ladder not monotone: {got}"
    )


@pytest.mark.slow
def test_paper58_nah_compactness_and_truncation_damage():
    """Fixed-R form of the two Table II readings.

    (a) compactness: three fragment-native determinants recover >=85% of the
        in-basis FCI binding (the paper's pre-registered G4 gate);
    (b) truncation damage: the same three on Loewdin orbitals recover far less,
        and the two-determinant Loewdin case is worst.
    Binding is measured against the isolated-atom dissociation reference, so no
    experimental value enters.
    """
    sh = _shapes()
    s, h, g, vnn = _nah_integrals(R_PIN, sh)
    e_diss = E_NA_REF + E_H_REF

    ladders = _ladders()
    e3, _ = E.noci_ground_gensc(ladders["cov+ionH (3 dets)"], s, h, g)
    e3 += vnn
    ht, gt = E.transform_integrals(E.lowdin_orbitals(s), h, g)
    e_fci = E.fci_ground(ht, gt, 12) + vnn

    s_id = np.eye(7)
    l3, _ = E.noci_ground_gensc(ladders["cov+ionH (3 dets)"], s_id, ht, gt)
    l3 += vnn
    l2, _ = E.noci_ground_gensc(ladders["cov (2 dets)"], s_id, ht, gt)
    l2 += vnn

    bind_fci = e_diss - e_fci
    assert bind_fci > 0, f"in-basis FCI does not bind at R={R_PIN}"

    frac3 = (e_diss - e3) / bind_fci
    assert frac3 >= 0.85, (
        f"3-determinant compactness {100 * frac3:.1f}% below the paper's 85% "
        "gate at fixed R"
    )

    frac_l3 = (e_diss - l3) / bind_fci
    frac_l2 = (e_diss - l2) / bind_fci
    assert frac_l3 < 0.5 * frac3, (
        f"Loewdin 3-det retains {100 * frac_l3:.1f}% vs non-orthogonal "
        f"{100 * frac3:.1f}%; the truncation-damage reading fails at 12e"
    )
    assert frac_l2 < frac_l3, (
        f"Loewdin 2-det ({100 * frac_l2:.1f}%) should be worse than "
        f"Loewdin 3-det ({100 * frac_l3:.1f}%)"
    )


@pytest.mark.slow
def test_paper58_nah_well_minimum_reproduces():
    """Table II WELL MINIMUM: R_eq = 3.736 a0, D_e = 1.071 eV.

    Closes the last OWED headline number of Paper 58 (previously backed only by
    the exploratory driver debug/noci_nah_probe.py). Reproduces the driver's
    documented method: the three-determinant fragment-native PES on a coarse
    0.25-a0 grid, refined by a 3-point parabola through the grid minimum, which
    is where the paper's 3.736 comes from (argmin at R = 3.75).

    Grid resolution: a finer (0.02-a0) scan resolves the true minimum at
    R_eq ~ 3.72 a0. The 0.016-a0 gap is a coarse-grid parabolic overestimate,
    negligible against the +4-5% minimal-basis error, and D_e is grid-insensitive
    (the well is flat: E_min moves by ~1e-5 Ha between the two grids). This test
    pins the paper's reproducible 3.736; a corrupted energy near the minimum
    (the failure mode this migration guards) would drift R_eq or D_e off it.
    """
    sh = _shapes()
    e_diss = E_NA_REF + E_H_REF
    dets3 = _ladders()["cov+ionH (3 dets)"]

    grid = np.arange(2.0, 6.01, 0.25)
    energies = []
    for R in grid:
        s, h, g, vnn = _nah_integrals(float(R), sh)
        e3, _ = E.noci_ground_gensc(dets3, s, h, g)
        energies.append(e3 + vnn)
    energies = np.array(energies)

    i = int(energies.argmin())
    assert 0 < i < len(grid) - 1, "no interior minimum in the 3-det PES"
    assert grid[i] == pytest.approx(3.75), (
        f"coarse-grid argmin at R = {grid[i]:.2f}, not 3.75; the PES shape moved"
    )

    # 3-point parabola through the coarse-grid minimum (the driver's method)
    x0, x1, x2 = grid[i - 1], grid[i], grid[i + 1]
    y0, y1, y2 = energies[i - 1], energies[i], energies[i + 1]
    den = (x0 - x1) * (x0 - x2) * (x1 - x2)
    a = (x2 * (y1 - y0) + x1 * (y0 - y2) + x0 * (y2 - y1)) / den
    b = (x2 * x2 * (y0 - y1) + x1 * x1 * (y2 - y0) + x0 * x0 * (y1 - y2)) / den
    c = y1 - a * x1 * x1 - b * x1
    R_eq = -b / (2 * a)
    e_min = a * R_eq * R_eq + b * R_eq + c
    d_e_eV = (e_diss - e_min) * 27.211386245988

    assert R_eq == pytest.approx(3.736, abs=3e-3), (
        f"NaH R_eq = {R_eq:.4f} a0 vs Table II 3.736; the well-minimum headline "
        "number has drifted"
    )
    assert d_e_eV == pytest.approx(1.071, abs=5e-3), (
        f"NaH D_e = {d_e_eV:.4f} eV vs Table II 1.071"
    )


def _lsq_shapes(n_gauss):
    sh = {}
    for kind, (l, n_r) in (("1s", (0, 1)), ("2s", (0, 2)), ("2p", (1, 2)), ("3s", (0, 3))):
        a, dco, _q = E.fit_sto_shape(l, n_r, n_gauss=n_gauss)
        sh[kind] = (a, dco)
    return sh


def _parabola_min(grid, y):
    i = int(np.argmin(y))
    assert 0 < i < len(y) - 1, "no interior minimum"
    x0, x1, x2 = grid[i - 1], grid[i], grid[i + 1]
    y0, y1, y2 = y[i - 1], y[i], y[i + 1]
    den = (x0 - x1) * (x0 - x2) * (x1 - x2)
    a = (x2 * (y1 - y0) + x1 * (y0 - y2) + x0 * (y2 - y1)) / den
    b = (x2 * x2 * (y0 - y1) + x1 * x1 * (y2 - y0) + x0 * x0 * (y1 - y2)) / den
    c = y1 - a * x1 * x1 - b * x1
    r = -b / (2 * a)
    return r, a * r * r + b * r + c


def _converged_row(n_gauss):
    sh = _lsq_shapes(n_gauss)
    o0 = np.zeros(3)
    s, h, g = E.integral_set_md(_na_orbitals(o0, ZETA_NA, sh), [(o0, Z_NA)])
    ht, gt = E.transform_integrals(E.lowdin_orbitals(s), h, g)
    e_na = float(E.fci_ground(ht, gt, 11))
    chi = _h_orbital(o0, ZETA_H, sh)
    s1, h1, _ = E.integral_set_md([chi], [(o0, 1.0)])
    e_diss = e_na + float(h1[0, 0] / s1[0, 0])
    grid = np.arange(3.25, 4.51, 0.25)
    d3 = _ladders()["cov+ionH (3 dets)"]
    y3, yl, yf = [], [], []
    for R in grid:
        s, h, g, vnn = _nah_integrals(float(R), sh)
        y3.append(E.noci_ground_gensc(d3, s, h, g)[0] + vnn)
        ht, gt = E.transform_integrals(E.lowdin_orbitals(s), h, g)
        yl.append(E.noci_ground_gensc(d3, np.eye(7), ht, gt)[0] + vnn)
        yf.append(E.fci_ground(ht, gt, 12) + vnn)
    ev = 27.211386245988
    r3, m3 = _parabola_min(grid, np.array(y3))
    _rl, ml = _parabola_min(grid, np.array(yl))
    _rf, mf = _parabola_min(grid, np.array(yf))
    dfci = (e_diss - mf) * ev
    return {"E_Na": e_na, "R3": r3, "D3": (e_diss - m3) * ev, "Dl": (e_diss - ml) * ev,
            "Dfci": dfci}


@pytest.mark.slow
def test_paper58_nah_shape_sensitivity_is_percent_level():
    """Paper 58 sec:nah [MEASURED] shape-sensitivity sentence: with least-squares
    Gaussian fits of EVERY Slater shape (8 and 12 Gaussians, mutually agreeing)
    E(Na) = -161.119 Ha, the 3-det row is 3.744 a0 / 1.082 eV / 92.0%, the
    Loewdin 3-det row 0.163 eV / 13.9%, and the FCI binding is unchanged (1.175).

    Wrong answers rejected: "the 35 mHa gap to Clementi is the exponents" (E_Na
    would stay near -161.0845); "the fit choice is immaterial" (the Loewdin row
    would stay at 0.136); "the shift is fit-depth noise" (8 vs 12 would disagree).
    """
    r8, r12 = _converged_row(8), _converged_row(12)
    for k in ("D3", "Dl", "Dfci"):
        assert abs(r8[k] - r12[k]) < 1e-3, (k, r8[k], r12[k])
    assert r12["E_Na"] == pytest.approx(-161.119, abs=1.5e-3)
    assert r12["R3"] == pytest.approx(3.744, abs=2e-3)
    assert r12["D3"] == pytest.approx(1.082, abs=2e-3)
    assert 100 * r12["D3"] / r12["Dfci"] == pytest.approx(92.0, abs=0.15)
    assert r12["Dl"] == pytest.approx(0.163, abs=2e-3)
    assert 100 * r12["Dl"] / r12["Dfci"] == pytest.approx(13.9, abs=0.15)
    assert r12["Dfci"] == pytest.approx(1.175, abs=1e-3)


@pytest.mark.slow
def test_paper58_nah_fci_well_minimum_reproduces():
    """Table II FCI row: R_eq = 3.595 a0, i.e. +0.8% of experiment (3.5667 a0).

    Same method as the three-determinant well minimum above (the table's
    Slater-shape expansions, 0.25-a0 grid, 3-point parabola through the grid
    minimum), applied to the in-basis FCI on Loewdin-orthogonalized integrals.
    Wrong answers rejected: the three-determinant minimum 3.736 standing in
    for the FCI one; an FCI minimum at the experimental bond length (+0.0%);
    a PES whose grid minimum is not at R = 3.5.
    """
    sh = _shapes()
    grid = np.arange(2.0, 6.01, 0.25)
    ys = []
    for R in grid:
        s, h, g, vnn = _nah_integrals(float(R), sh)
        ht, gt = E.transform_integrals(E.lowdin_orbitals(s), h, g)
        ys.append(E.fci_ground(ht, gt, 12) + vnn)
    ys = np.array(ys)
    assert grid[int(ys.argmin())] == pytest.approx(3.5), "FCI grid minimum moved"
    r_eq, _e_min = _parabola_min(grid, ys)
    assert r_eq == pytest.approx(3.595, abs=3e-3), f"FCI R_eq = {r_eq:.4f} vs Table II 3.595"
    pct = 100.0 * (r_eq / 3.5667 - 1.0)
    assert round(pct, 1) == 0.8, f"FCI R_eq is {pct:+.2f}% of experiment, paper prints +0.8%"


@pytest.mark.slow
def test_paper58_nah_abstract_numbers_at_printed_precision():
    """Abstract + Table II at the precision PRINTED: three-determinant R_eq is
    +4.8% of experiment (3.5667 a0), its D_e is 91.1% of the in-basis FCI D_e
    (1.175 eV), and 55% of the experimental 1.961 eV (sec:nah).

    The well-minimum test above pins R_eq and D_e only to +-3e-3 a0 / +-5e-3 eV,
    which admits +4.7% and 90.7-91.6%; this one checks the printed digits.
    Both rows use the table's method (0.25-a0 grid, 3-point parabola, the
    atom-only dissociation reference E_NA_REF + E_H_REF).
    Wrong answers rejected: +4.7% (R_eq 3.733); 91.5% (an FCI D_e of 1.170);
    the ratio taken against the 3-det D_e itself (100%); 54% of experiment.
    """
    sh = _shapes()
    grid = np.arange(2.0, 6.01, 0.25)
    dets3 = _ladders()["cov+ionH (3 dets)"]
    y3, yf = [], []
    for R in grid:
        s, h, g, vnn = _nah_integrals(float(R), sh)
        y3.append(E.noci_ground_gensc(dets3, s, h, g)[0] + vnn)
        ht, gt = E.transform_integrals(E.lowdin_orbitals(s), h, g)
        yf.append(E.fci_ground(ht, gt, 12) + vnn)
    ev = 27.211386245988
    e_diss = E_NA_REF + E_H_REF
    r3, m3 = _parabola_min(grid, np.array(y3))
    _rf, mf = _parabola_min(grid, np.array(yf))
    d3, dfci = (e_diss - m3) * ev, (e_diss - mf) * ev
    pct = 100.0 * (r3 / 3.5667 - 1.0)
    assert round(pct, 1) == 4.8, f"3-det R_eq {pct:+.3f}% of experiment; abstract prints +4.8%"
    assert round(dfci, 3) == 1.175, f"FCI D_e {dfci:.4f} eV; Table II prints 1.175"
    assert round(d3, 3) == 1.071, f"3-det D_e {d3:.4f} eV; Table II prints 1.071"
    frac = 100.0 * d3 / dfci
    assert round(frac, 1) == 91.1, f"3-det D_e is {frac:.3f}% of FCI; abstract prints 91.1%"
    assert round(100.0 * d3 / 1.961) == 55, f"3-det D_e {100*d3/1.961:.2f}% of 1.961 eV; text prints 55%"
