"""Paper 58 Sec. I.A polyatomic-extension SCOPE numbers, recomputed by the engine.

Paper 58 (Scope paragraph after the three-generation description) quotes a
genuine-integral basis ladder on BeH2 and H2O, run through geovac.noci_engine
(McMurchie-Davidson over Slater shapes fitted by 6 Gaussians):

  * RHF ladder, M = 7 -> 19:   BeH2 R_eq +7.4% -> +1.4%,  H2O +8.8% -> +2.5%
  * H2O bond angle at M = 19:  106.3 deg (experiment 104.508)
  * minimal-basis FCI anchors: BeH2 +10.0%, H2O +14.9%

What this file recomputes:
  - L0 (M = 7) RHF and FCI endpoints with the exploratory driver's full
    alternating r/angle relaxation (coarse then fine 5-point scans + 3-point
    parabola). Cheap; reproduces the driver's protocol exactly.
  - M = 19 endpoints with a SHORT fit around the stored driver minimum:
    BeH2 a 3-point r parabola at the driver's fine spacing (0.05 bohr);
    H2O a 3-point r parabola at the stored angle, then a 3-point angle
    parabola (spacing 2.5 deg) at the refitted r. The full M = 19 relaxation
    (21 points for H2O, ~20 s each) is over budget and stays driver-only; the
    short fit pins the same minimum to the paper's printed (one-decimal)
    precision; the second decimals in the claim matrix (1.40, 2.46, 106.27)
    depend on the parabola bracket and stay driver-only.

Driver-only: the intermediate rungs L1, L2 (not quoted in the paper), the
n_gauss = 6 vs 10 control, and BeH2 D_e (not quoted). The composed-builder
side of the comparison (~18%, 19.4%; composed solvers, not FCI) is Paper 17's and is not
recomputed here.
"""

from __future__ import annotations

import numpy as np
import pytest

pytest.importorskip("scipy", reason="engine needs scipy.special.hyp1f1")

from geovac import noci_engine as GE  # noqa: E402

BOHR = 0.529177210903
EXP = {"BeH2": (1.3264 / BOHR, 180.0), "H2O": (0.95784 / BOHR, 104.508)}  # H2O: experimental r_e; BeH2: computed r_e (1.3264 A)
P3 = ((1, 0, 0), (0, 1, 0), (0, 0, 1))
N_ELEC = {"BeH2": 6, "H2O": 10}
Z_HEAVY = {"BeH2": 4.0, "H2O": 8.0}
HEAVY = {"BeH2": "Be", "H2O": "O"}
N_GAUSS = 6

L0 = {"BeH2": {"Be": [("1s", 3.68), ("2s", 0.96), ("2p", 0.96)], "H": [("1s", 1.00)]},
      "H2O": {"O": [("1s", 7.66), ("2s", 2.25), ("2p", 2.23)], "H": [("1s", 1.00)]}}
H_TOP = [("1s", 1.00), ("2s", 0.80), ("2p", 1.00)]
L3 = {"BeH2": {"Be": L0["BeH2"]["Be"] + [("3s", 0.60), ("3p", 0.60)], "H": H_TOP},
      "H2O": {"O": L0["H2O"]["O"] + [("3s", 1.20), ("3p", 1.20)], "H": H_TOP}}

# Stored driver minima at M = 19 (the short fits are centred here).
M19_STORED = {"BeH2": (2.541726, 180.0), "H2O": (1.854543, 106.267676)}


@pytest.fixture(scope="module")
def sh():
    out = {}
    for kind, (l, n_r) in (("1s", (0, 1)), ("2s", (0, 2)), ("2p", (1, 2)),
                           ("3s", (0, 3)), ("3p", (1, 3))):
        a, d, _ = GE.fit_sto_shape(l, n_r, n_gauss=N_GAUSS)
        out[kind] = (a, d)
    return out


def _add(orbs, c, spec, sh):
    for kind, z in spec:
        for lmn in (P3 if kind.endswith("p") else ((0, 0, 0),)):
            orbs.append(GE.sto_shape_basis(c, kind, z, sh, lmn))


def _rhf(S, h, g, n_elec, max_iter=200, tol=1e-10, damp=0.35):
    n_occ = n_elec // 2
    X = GE.lowdin_orbitals(S)
    D = np.zeros_like(h)
    e_old = 0.0
    for _ in range(max_iter):
        J = np.einsum("rs,pqrs->pq", D, g, optimize=True)
        K = np.einsum("rs,prqs->pq", D, g, optimize=True)
        F = h + J - 0.5 * K
        e_new = 0.5 * np.sum(D * (h + F))
        _, C = np.linalg.eigh(X.T @ F @ X)
        C = X @ C
        Dn = 2.0 * (C[:, :n_occ] @ C[:, :n_occ].T)
        if abs(e_new - e_old) < tol and np.abs(Dn - D).max() < 1e-9:
            return e_new
        D = damp * D + (1.0 - damp) * Dn
        e_old = e_new
    raise AssertionError("RHF did not converge")


def total(system, rung, r, ang, sh, method="rhf"):
    half = np.radians(ang) / 2.0
    A = np.zeros(3)
    H1 = np.array([r * np.sin(half), 0.0, r * np.cos(half)])
    H2 = np.array([-r * np.sin(half), 0.0, r * np.cos(half)])
    orbs = []
    _add(orbs, A, rung[HEAVY[system]], sh)
    _add(orbs, H1, rung["H"], sh)
    _add(orbs, H2, rung["H"], sh)
    nuc = [(A, Z_HEAVY[system]), (H1, 1.0), (H2, 1.0)]
    S, h, g = GE.integral_set_md(orbs, nuc)
    if method == "rhf":
        e = _rhf(S, h, g, N_ELEC[system])
    else:
        X = GE.lowdin_orbitals(S)
        e = GE.fci_ground(*GE.transform_integrals(X, h, g), N_ELEC[system])
    vnn = sum(nuc[i][1] * nuc[j][1] / np.linalg.norm(nuc[i][0] - nuc[j][0])
              for i in range(3) for j in range(i + 1, 3))
    return e + vnn, len(orbs)


def _parab(xs, ys):
    c = np.polyfit(xs, ys, 2)
    assert c[0] > 0, "fit is not a minimum"
    return float(-c[1] / (2 * c[0]))


def _scan(f, centre, width, n):
    xs = np.linspace(centre - width, centre + width, n)
    ys = [f(x) for x in xs]
    k = int(np.argmin(ys))
    assert 0 < k < n - 1, "scan minimum on the edge"
    return _parab(xs[k - 1:k + 2], ys[k - 1:k + 2])


def relax(system, rung, sh, method):
    """The driver's protocol: alternating r / angle, coarse then fine."""
    r, a = EXP[system][0] * 1.1, EXP[system][1]
    for wr, wa in ((0.40, 20.0), (0.10, 5.0)):
        r = _scan(lambda x: total(system, rung, x, a, sh, method)[0], r, wr, 5)
        if system == "H2O":
            a = _scan(lambda x: total(system, rung, r, x, sh, method)[0], a, wa, 5)
    return r, a


def err_pct(system, r):
    return 100.0 * (r - EXP[system][0]) / EXP[system][0]


@pytest.mark.slow
def test_paper58_scope_minimal_basis_rhf_and_fci(sh):
    """L0 (M = 7): RHF +7.38% / +8.77%; FCI anchors +10.0% / +14.9%."""
    assert total("BeH2", L0["BeH2"], 2.6, 180.0, sh)[1] == 7
    r, _ = relax("BeH2", L0["BeH2"], sh, "rhf")
    assert round(err_pct("BeH2", r), 2) == 7.38
    r, _ = relax("H2O", L0["H2O"], sh, "rhf")
    assert round(err_pct("H2O", r), 2) == 8.77
    r, _ = relax("BeH2", L0["BeH2"], sh, "fci")
    assert round(err_pct("BeH2", r), 1) == 10.0
    r, _ = relax("H2O", L0["H2O"], sh, "fci")
    assert round(err_pct("H2O", r), 1) == 14.9


@pytest.mark.slow
def test_paper58_scope_beh2_top_rung(sh):
    """M = 19 BeH2 R_eq error, paper +1.4%."""
    r0 = M19_STORED["BeH2"][0]
    xs = r0 + 0.05 * np.array([-1.0, 0.0, 1.0])
    runs = [total("BeH2", L3["BeH2"], x, 180.0, sh) for x in xs]
    assert runs[1][1] == 19
    ys = [e for e, _ in runs]
    assert ys[1] < min(ys[0], ys[2])
    # Paper prints +1.4 (one decimal). The centred bracket gives 1.41; the
    # driver's grid bracket gave 1.404 -- the second decimal is fit-protocol.
    assert abs(err_pct("BeH2", _parab(xs, ys)) - 1.4) < 0.1   # printed +1.4; window, not rounding


@pytest.mark.slow
def test_paper58_scope_h2o_top_rung(sh):
    """M = 19 H2O R_eq error, paper +2.5%; bond angle, paper 106.3 deg."""
    r0, a0 = M19_STORED["H2O"]
    xs = r0 + 0.05 * np.array([-1.0, 0.0, 1.0])
    ys = [total("H2O", L3["H2O"], x, a0, sh)[0] for x in xs]
    assert ys[1] < min(ys[0], ys[2])
    r = _parab(xs, ys)
    # Paper prints +2.5; centred bracket 2.48, driver bracket 2.458.
    assert abs(err_pct("H2O", r) - 2.5) < 0.1   # printed +2.5
    angs = a0 + 2.5 * np.array([-1.0, 0.0, 1.0])
    ys = [total("H2O", L3["H2O"], r, x, sh)[0] for x in angs]
    assert ys[1] < min(ys[0], ys[2])
    assert abs(_parab(angs, ys) - 106.3) < 0.1   # printed 106.3 deg
