"""Paper 60 sec:manyelectron, "Avery and Avery's molecular-Sturmian form, measured": on H2 the entrywise 1-norm of
Avery's molecular generalized-Sturmian secular matrix T grows more slowly than the configuration count K over
K = 2..31, at two bond lengths and two basis sizes; T0 is not diagonal in the truncated basis.

Records docs/predictions/2026-11-26_avery_molecular_h2.md and ..._robust.md (registered before computing).
Builder geovac/avery_molecular_sturmian.py.  Written as a separate guard step (2026-11-26); no debug/ import.
Stored rows tests/data/paper60_mh_ladder.json.

Wrong answers rejected:
(1) a broken ERI engine: the Neumann/grid route must reproduce (aa|aa) = 5/8 and the closed-form (aa|bb) for 1s
    Slater functions at R = 1.4 to 1e-9, and a mixed-scale l = 1 integral against geovac/two_center_eri's exact
    closed form to 1e-9 (an l-cutoff too small, or a wrong Q_L, fails these);
(2) stored rows that the builder does not reproduce: the n_orb = 2 row (fast) and the n_orb = 2..6 rows (slow),
    energy and 1-norm, to 1e-7;
(3) "the 1-norm grows at least linearly": recomputed rows K = 2..13 (slow) must fit an exponent below 1 with every
    local slope below 1; the stored rows of all three setups over K = 2..31 likewise (a dense matrix of O(1)
    entries would give 2, a diagonal one 1);
(4) "Avery's diagonal T0 holds in the truncated basis": the stored off-diagonal ratio must exceed 0.05 at the
    top of every setup, and recomputed at n_orb = 6 must exceed 0.02;
(5) an unsolved setup: every stored energy lies above the near-exact H2 value of its R.
Not shown: anything beyond K = 31, other molecules, a qubit encoding or a loading cost.
"""
import json
from fractions import Fraction
from pathlib import Path

import numpy as np
import pytest

from geovac.avery_molecular_sturmian import MolecularSturmianH2, grid_pair
from geovac.sturmian_sigma_basis import radial
from scipy.special import eval_legendre

DATA = json.loads((Path(__file__).parent / "data" / "paper60_mh_ladder.json").read_text())
E_EXACT = {"R1.4_nb3": -1.888761, "R2.0_nb3": -1.638133, "R1.4_nb4": -1.888761}


def _richardson(R, f):
    gc, gf = grid_pair(R)
    return (4 * f(gf) - f(gc)) / 3


def test_eri_engine_reproduces_closed_forms():
    R = 1.4
    s = lambda g, c: np.exp(-(g.ra if c == "A" else g.rb)) / np.sqrt(np.pi)
    aaaa = _richardson(R, lambda g: g.eri(s(g, "A") ** 2, s(g, "A") ** 2))
    aabb = _richardson(R, lambda g: g.eri(s(g, "A") ** 2, s(g, "B") ** 2))
    exact = 1 / R - np.exp(-2 * R) * (1 / R + 11 / 8 + 3 * R / 4 + R * R / 6)
    assert abs(aaaa - 0.625) < 1e-9
    assert abs(aabb - exact) < 1e-9


def test_eri_engine_matches_exact_mixed_scale_integral():
    from geovac.two_center_eri import aabb_value
    R, ZA, ZB = 1.4, Fraction(6, 5), Fraction(7, 10)
    exact = aabb_value(ZA, (1, 0, 0), (2, 1, 0), ZB, (1, 0, 0), (2, 0, 0), R, prec=30)

    def f(g):
        def orb(Z, n, l, r, c):
            return radial(n, l, float(Z) / n, r) * np.sqrt((2 * l + 1) / (4 * np.pi)) * eval_legendre(l, c)
        rho1 = orb(ZA, 1, 0, g.ra, g.ca) * orb(ZA, 2, 1, g.ra, g.ca)
        rho2 = orb(ZB, 1, 0, g.rb, g.cb) * orb(ZB, 2, 0, g.rb, g.cb)
        return g.eri(rho1, rho2)
    assert abs(_richardson(R, f) - exact) < 1e-9


def test_first_rung_reproduces_stored_row():
    row = DATA["setups"]["R1.4_nb3"][0]
    r = MolecularSturmianH2(1.4, 3).solve(row["n_orb"], grid_pair(1.4), E0=-1.86)
    assert r["K"] == row["K"]
    assert abs(r["E"] - row["E"]) < 1e-7 and abs(r["norm1"] - row["norm1"]) < 1e-7


def _fit(K, N):
    K, N = np.asarray(K, float), np.asarray(N, float)
    slope = np.polyfit(np.log(K), np.log(N), 1)[0]
    local = np.log(N[1:] / N[:-1]) / np.log(K[1:] / K[:-1])
    return slope, local


@pytest.mark.parametrize("key", sorted(DATA["setups"]))
def test_stored_ladders_are_sublinear_above_exact_and_t0_not_diagonal(key):
    rows = DATA["setups"][key]
    slope, local = _fit([r["K"] for r in rows], [r["norm1"] for r in rows])
    assert slope < 0.9 and np.all(local < 1.0), (key, slope, local)
    assert rows[-1]["K"] >= 30
    assert all(r["E"] > E_EXACT[key] for r in rows)
    assert rows[-1]["t0_off_ratio"] > 0.05


@pytest.mark.parametrize("key", sorted(DATA["faithful"]))
def test_faithful_form_keeps_the_slow_growth_and_its_metric_is_small(key):
    """Avery's eq. 12.48 in the truncated basis is T B = p N B.  Rejects (6) "the identity form hides a large
    metric": ||N^-1 T||_1 must fit below 0.9 over the same K with every local slope below 1, stay within 2% of
    ||T||_1 at the top, and cond(N) at the top must be below 1.3; and (7) "the metric does not shrink with the
    basis": cond(N) at ten functions per centre must be below that at six, and the faithful energy shift at ten
    must stay below 0.2 mHa while at six it exceeds 1 mHa."""
    rows = DATA["faithful"][key]
    slope, local = _fit([r["K"] for r in rows], [r["norm1_NinvT"] for r in rows])
    assert slope < 0.9 and np.all(local < 1.0), (key, slope, local)
    top = rows[-1]
    assert abs(top["norm1_NinvT"] / top["norm1_T"] - 1) < 0.02
    assert top["condN"] < 1.3
    if key == "R1.4_nb4":
        assert top["condN"] < DATA["faithful"]["R1.4_nb3"][-1]["condN"]
        assert max(abs(r["dE_mHa"]) for r in rows if "dE_mHa" in r) < 0.2
    if key == "R1.4_nb3":
        assert max(abs(r["dE_mHa"]) for r in rows if "dE_mHa" in r) > 1.0


def test_faithful_metric_recomputed_at_one_rung():
    """The stored metric figures are reproduced from the builder at n_orb = 3 (K = 4): N = T0 diag(beta) / p."""
    from scipy.linalg import svdvals
    row = DATA["faithful"]["R1.4_nb3"][1]
    E = DATA["setups"]["R1.4_nb3"][1]["E"]
    mh = MolecularSturmianH2(1.4, 3)
    T0, Tp, betas = mh.secular(mh.configs(3), E, grid_pair(1.4))
    p = np.sqrt(-2 * E)
    N = T0 @ np.diag(betas) / p
    s = svdvals(N)
    assert abs(s.max() / s.min() - row["condN"]) < 1e-6
    assert abs(np.abs(np.linalg.solve(N, T0 + Tp)).sum() - row["norm1_NinvT"]) < 1e-6


@pytest.mark.slow
def test_recomputed_ladder_is_sublinear():
    mh, g = MolecularSturmianH2(1.4, 3), grid_pair(1.4)
    stored = {r["n_orb"]: r for r in DATA["setups"]["R1.4_nb3"]}
    K, N = [], []
    for n in range(2, 7):
        r = mh.solve(n, g, E0=stored[n]["E"] + 0.01)
        assert abs(r["E"] - stored[n]["E"]) < 1e-7 and abs(r["norm1"] - stored[n]["norm1"]) < 1e-7
        K.append(r["K"]); N.append(r["norm1"])
        if n == 6:
            assert r["t0_off_ratio"] > 0.02
    slope, local = _fit(K, N)
    assert slope < 1.0 and np.all(local < 1.0), (slope, local)
