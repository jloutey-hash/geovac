"""Guards for record docs/predictions/2026-11-27_avery_lih_L3.md (functions in geovac/avery_lih_cost.py):
Avery's secular-matrix cost lambda_T p against the standard JW Hamiltonian's lambda_H on the same sigma space, with
lambda_T the ENTRYWISE sum: the r pinned here (13.6 at n_orb = 3) is the RETIRED cost model (record
2026-11-30_avery_symmetric_cost; the live ratio is tests/test_avery_symmetric_cost.py). Paper 60 cites this file
for the JW-versus-CI energy match and the two-route lambda_H only.

Wrong answers excluded:
  * a JW Hamiltonian with a wrong two-body factor, sign or spin mapping (its N = 4, S_z = 0 lowest eigenvalue
    disagrees with the independent determinant FCI of geovac.sturmian_sigma_ci);
  * a lambda_H that differs between OpenFermion's JW and an independent Majorana JW (route error, or
    OpenFermion's small-term drop), or that includes the identity term;
  * an r = lambda_T p / lambda_H at n_orb = 3 built with p from the TOTAL energy (12.8, not 13.6), with the
    faithful form's ||T||_1 swapped for ||N^-1 T||_1 in the wrong place, or with a moved lambda_H (pin).
"""
import json
from pathlib import Path

import numpy as np
import pytest

import geovac.avery_lih_cost as L3
from geovac.sturmian_sigma_ci import fci_ms0

L2_JSON = Path(__file__).resolve().parent / "data" / "avery_lih" / "lih_L2.json"   # sha-pinned copy of record L2


def _random_integrals(n, seed):
    rng = np.random.default_rng(seed)
    h = rng.standard_normal((n, n)); h = h + h.T
    A = rng.standard_normal((n, n, n, n))
    e = A + A.transpose(1, 0, 2, 3); e = e + e.transpose(0, 1, 3, 2); e = e + e.transpose(2, 3, 0, 1)
    return h, 0.3 * e


@pytest.mark.parametrize("seed", [5, 6])
def test_controls_cheap_random(seed):
    """L3a/L3b at cheap size on random 8-fold-symmetric integrals (4 e in 3 orbitals, 6 qubits)."""
    h, e = _random_integrals(3, seed)
    acc = L3.fermion_dict(h, e)
    q1 = L3.qubit_route1(acc)
    lam1, _, _ = L3.lam_count_route1(q1)
    lam2 = L3.lam_route2(L3.qubit_route2(acc))
    assert abs(lam1 - lam2) < 1e-10 * lam1
    # term by term: OpenFermion's ((q, 'X'|'Y'|'Z'), ...) keys mapped to (x, z) masks
    tot = L3.qubit_route2(acc)
    m1 = {}
    for key, v in q1.terms.items():
        x = sum(1 << q for q, P in key if P in "XY")
        z = sum(1 << q for q, P in key if P in "ZY")
        m1[(x, z)] = v.real
    for kk in set(m1) | set(tot):
        assert abs(m1.get(kk, 0.0) - tot.get(kk, 0.0)) < 1e-12
    assert () in q1.terms and abs(q1.terms[()]) > 0.1         # identity is present, so excluding it matters
    assert abs(lam1 - sum(abs(v) for v in q1.terms.values())) > 0.1
    E_jw = L3.sector_lowest(q1, 3)
    E_ci = fci_ms0(h, e, 2)["E"]
    assert abs(E_jw - E_ci) < 1e-9


@pytest.fixture(scope="module")
def lih_n3():
    return L3.standard_side(1.70, n_orbs=(3,), verbose=False)


def test_lih_controls_n3(lih_n3):
    row = lih_n3["rows"]["3"]
    assert abs(row["jw_minus_ci"]) < 1e-8                      # L3a at n_orb = 3
    assert row["L3b_rel"] < 1e-10                              # L3b
    assert abs(row["E_ci_total"] - (-7.4103512114)) < 1e-7     # measured -7.41035121140
    assert row["pauli_count"] == 117


def test_r_pin_n3(lih_n3):
    lam_H = lih_n3["rows"]["3"]["lambda_H"]
    assert abs(lam_H - 6.927093432725) < 1e-8
    av = L3.avery_side(json.loads(L2_JSON.read_text())["ladder"])["3"]
    r_id = av["identity"]["lambda_T_p"] / lam_H
    r_fa = av["faithful"]["lambda_T_p"] / lam_H
    assert abs(r_id - 13.6135589419) < 1e-6
    assert abs(r_fa - 13.6169242268) < 1e-6
    assert av["qubits"] == 3 and lih_n3["rows"]["3"]["qubits"] == 6
