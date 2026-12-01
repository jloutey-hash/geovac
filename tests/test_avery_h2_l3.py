"""Guards for records docs/predictions/2026-11-27_avery_h2_L3.md and ..._L3_span.md (H2, sigma-only, identity form):
r = lambda_T * p / lambda_H with lambda_T the ENTRYWISE sum ||T||_1, n_orb = 2..10, for setups P (R=1.4, N_b=3),
B (N_b=4), C (N_b=5) and A (R=2.0, N_b=3).

RETIRED as a cost comparison (record 2026-11-30_avery_symmetric_cost): the entrywise sum is not the same kind of
norm as the Pauli lambda_H. The live verdict (Avery's form cheaper per estimate at every n_orb, no crossing) is
guarded by tests/test_avery_symmetric_cost.py. This file still backs the lambda_H ladder, the lambda_H exponents
and Paper 60's history sentence about the earlier records' entrywise crossing.

Wrong answers excluded:
  * r without the p = sqrt(-2E) factor (the table pins r(10) and the crossing, which move);
  * a lambda_H that includes the identity term, or a moved JW lambda_H (live recomputation pins n_orb = 2..4 on both
    JW routes; the table pins the ladder);
  * a crossing claimed one step early/late (r(6) > 1 > r(7) in P etc.), or r not falling at every step;
  * span dependence reversed (r(10) must rise P < B < C and the entrywise crossing must move out; retired model);
  * a drifted Avery-side energy or ||T||_1 (slow live check of N_b = 3, n_orb = 2).
The table tier checks the table's internal consistency from frozen inputs; the live tiers check the physics.
"""
import json
import math
from pathlib import Path

import numpy as np
import pytest

from geovac.avery_lih_cost import fermion_dict, lam_count_route1, lam_route2, qubit_route1, qubit_route2
from geovac.sturmian_sigma_ci import SigmaSturmianBasis, canonical, fci_ms0, transform

DATA = json.loads((Path(__file__).resolve().parent / "data" / "avery_h2_l3.json").read_text())["setups"]
ORBS = list(range(2, 11))
R10 = {"P": 0.534, "B": 0.673, "C": 0.738, "A": 0.524}
# last n_orb with r > 1 (crossing lies between it and the next)
LAST_ABOVE = {"P": 6, "A": 7, "B": 7, "C": 8}
EXP_LAMH = {"P": 2.80, "B": 2.66, "C": 2.59}


def r_series(lab):
    return [d["norm1"] * math.sqrt(-2 * d["E_avery"]) / d["lambda_H"] for d in DATA[lab]["rows"]]


def crossing_last_above(r):
    return max(n for n, x in zip(ORBS, r) if x > 1)


@pytest.mark.parametrize("lab", list(DATA))
def test_table_r_falls_and_crosses(lab):
    assert [d["n_orb"] for d in DATA[lab]["rows"]] == ORBS
    r = r_series(lab)
    assert all(b < a for a, b in zip(r, r[1:]))                  # falls at every step
    assert r[0] > 4 and r[-1] < 1
    assert crossing_last_above(r) == LAST_ABOVE[lab]
    assert abs(r[-1] - R10[lab]) < 5e-4                          # r(10), p factor included
    # the p factor matters: without it r(10) is far from the record
    r_nop = DATA[lab]["rows"][-1]["norm1"] / DATA[lab]["rows"][-1]["lambda_H"]
    assert abs(r_nop - R10[lab]) > 0.1


def test_table_span_dependence():
    r10 = {k: r_series(k)[-1] for k in "PBC"}
    assert r10["P"] < r10["B"] < r10["C"]                         # r(10) rises with N_b
    cross = {k: crossing_last_above(r_series(k)) for k in "PBC"}
    assert cross["P"] < cross["B"] < cross["C"]                   # entrywise crossing recedes (RETIRED model)
    assert cross["B"] - cross["P"] == 1 and cross["C"] - cross["B"] == 1


@pytest.mark.parametrize("lab,e", list(EXP_LAMH.items()))
def test_table_lambda_H_exponent(lab, e):
    lh = [d["lambda_H"] for d in DATA[lab]["rows"]]
    assert all(b > a for a, b in zip(lh, lh[1:]))
    assert abs(np.polyfit(np.log(ORBS), np.log(lh), 1)[0] - e) < 0.006


@pytest.fixture(scope="module")
def std_P():
    d = DATA["P"]
    bas = SigmaSturmianBasis(d["R"], d["k"], d["nb"], 1.0, 1.0)
    S, h, eri = bas.integrals()
    X, _, _ = canonical(S, 1e-8)
    hx, ex = transform(h, eri, X)
    _, U = np.linalg.eigh(hx)
    return hx, ex, U


@pytest.mark.parametrize("no", [2, 3, 4])
def test_live_standard_lambda_H_P(std_P, no):
    hx, ex, U = std_P
    h2, e2 = transform(hx, ex, U[:, :no])
    acc = fermion_dict(h2, e2)
    q1 = qubit_route1(acc)
    lam1, npauli, _ = lam_count_route1(q1)
    lam2 = lam_route2(qubit_route2(acc))
    row = DATA["P"]["rows"][no - 2]
    assert abs(lam1 - row["lambda_H"]) < 1e-10 * lam1             # moved lambda_H
    assert abs(lam2 - row["lambda_H"]) < 1e-10 * lam1             # second JW route
    assert npauli == DATA["P"]["pauli_count"][str(no)]
    assert abs(fci_ms0(h2, e2, 1)["E"] - row["E_std"]) < 1e-9
    assert () in q1.terms and abs(q1.terms[()]) > 0.1             # identity exists, so excluding it matters
    assert abs(lam1 + abs(q1.terms[()]) - row["lambda_H"]) > 0.1


@pytest.mark.slow
def test_live_avery_P_n2():
    """Avery side (about 10 s): E and ||T||_1 of MolecularSturmianH2 at R = 1.4, N_b = 3, n_orb = 2."""
    from geovac.avery_molecular_sturmian import MolecularSturmianH2, grid_pair
    mh, g = MolecularSturmianH2(1.4, 3), grid_pair(1.4)
    r = mh.solve(2, g, -1.888761 + 0.03)
    row = DATA["P"]["rows"][0]
    assert abs(r["E"] - row["E_avery"]) < 1e-8
    assert abs(r["norm1"] - row["norm1"]) < 1e-8
    p = math.sqrt(-2 * r["E"])
    assert abs(r["norm1"] * p / row["lambda_H"] - 4.4626) < 1e-3
