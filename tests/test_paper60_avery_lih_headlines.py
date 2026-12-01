"""Paper 60 Sec. sec:manyelectron: the LiH headline numbers of records L2 and L3.

Records: docs/predictions/2026-11-27_avery_lih_L2.md and docs/predictions/2026-11-27_avery_lih_L3.md.  Data:
sha-pinned byte copies tests/data/avery_lih/lih_L2.json and lih_L3.json (manifest SHA256.json there).

WHAT IS LIVE AND WHAT IS RECORD-ONLY
------------------------------------
* RECORD-LEVEL (checks the derivation from stored data, NOT a recomputation of the ladder, which costs ~2 h):
  - L2's 1-norm exponent 0.970: least-squares slope of log ||T||_1 against log K over the stored K = 6, 20, 50,
    105 (identity form, ||T||_1; faithful form, ||N^-1 T||_1), exactly as record L2 states it;
  - L3's r = lambda_T p / lambda_H at n_orb = 5, 6 (49.95 / 64.20 identity, 50.01 / 64.24 faithful; RETIRED from
    the paper 2026-11-30, entrywise |T| against a Pauli-norm H) and its growth exponents lambda_T p ~ n_orb^4.02 identity / 4.03 faithful (record "4.02, both
    forms"; the paper no longer prints it) and lambda_H ~ n_orb^1.75, via
    geovac.avery_lih_cost.avery_side / score (the record's own code) on the stored ladder and stored lambda_H.
  The Avery-side inputs (||T||_1, ||N^-1 T||_1 and the energies giving p) are record-only throughout.
* LIVE: lambda_H at n_orb = 5 and 6, k = 1.70, recomputed from the integrals by both Jordan-Wigner routes
  (OpenFermion and the independent Majorana route) and matched to the stored values to 1e-10; r at n_orb = 5, 6
  is then re-formed with the LIVE lambda_H, so the standard half of r is live-backed.

Wrong answers excluded (each fire-tested 2026-11-27): an edited stored ladder entry or stored lambda_H (sha
manifest + frozen hashes; the derivation tests also move off the printed values); a wrong printed value; p from
the total energy; a lambda_H moved by more than 1e-10, or a wrong two-body factor (live recomputation).  Not
excluded: swapping the faithful form's ||N^-1 T||_1 for ||T||_1 in the L2 fit (both give 0.970).  The paper prints
only 0.970 and 1.75 of these (located in the .tex); the retired 50 / 64 are asserted absent only in their old \gvq
spelling, so a plain-text "50-64" reinstatement is caught by C16 p60-avery-lih-entrywise-50-64, not here.
"""
import hashlib
import json
from pathlib import Path

import pytest

import geovac.avery_lih_cost as C

ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / "tests" / "data" / "avery_lih"
PAPER = ROOT / "papers" / "group2_quantum_chemistry" / "paper_60_sturmian_secular_quantum.tex"
FROZEN_SHA = {
    "lih_L2.json": "64a847069bad0c96eb97cffb4b0b2c687ad1334b1a8a595f345599bb06187938",
    "lih_L3.json": "353f2f49bfba5610ded28cb7ed74eabe2b64af1ef76d5024ab834b68b19b118a",
}
K_LADDER = [6, 20, 50, 105]


def _load(name: str) -> dict:
    return json.loads((DATA / name).read_text())


@pytest.fixture(scope="module")
def L2() -> dict:
    return _load("lih_L2.json")["ladder"]


@pytest.fixture(scope="module")
def L3() -> dict:
    return _load("lih_L3.json")


@pytest.fixture(scope="module")
def paper() -> str:
    return PAPER.read_text(encoding="utf-8")


def test_copies_match_manifest():
    man = json.loads((DATA / "SHA256.json").read_text())["files"]
    assert set(man) == set(FROZEN_SHA)
    for name, sha in FROZEN_SHA.items():
        assert man[name]["sha256"] == sha
        assert hashlib.sha256((DATA / name).read_bytes()).hexdigest() == sha


def test_L2_onenorm_exponent_record_level(L2, paper):
    """Record-level: 0.970 = slope of log ||T||_1 vs log K over the stored K = 6..105, both forms."""
    assert [L2[n]["identity"]["K"] for n in "3456"] == K_LADDER
    a_id = C.fit(K_LADDER, [L2[n]["identity"]["norm1"] for n in "3456"])
    a_fa = C.fit(K_LADDER, [L2[n]["faithful"]["norm1_NinvT"] for n in "3456"])
    assert round(a_id, 3) == 0.970
    assert round(a_fa, 3) == 0.970
    assert a_id < 1 and a_fa < 1
    assert "{p60_avery_lih_onenorm_exponent}{0.970}" in paper
    assert "faithful $N^{-1}T$ also as $K^{0.970}$" in paper


def test_L3_r_and_exponents_record_level(L2, L3, paper):
    """Record-level: r at n_orb = 5, 6 and the n_orb exponents, from the stored ladder and stored lambda_H."""
    std = L3["standard"]["1.7"]
    av = C.avery_side(L2)
    sc = C.score(av, std)
    r_id, r_fa = sc["identity"]["r"], sc["faithful"]["r"]
    assert [round(x, 2) for x in r_id[2:]] == [49.95, 64.20]
    assert [round(x, 2) for x in r_fa[2:]] == [50.01, 64.24]
    assert round(min(r_id[2:] + r_fa[2:])) == 50 and round(max(r_id[2:] + r_fa[2:])) == 64
    assert sc["identity"]["verdict"] == sc["faithful"]["verdict"] == "STANDARD-CHEAPER"
    # record L3 prints "n_orb^4.02 (both forms)"; the faithful slope is 4.0258 (4.03 at two places); paper prints 4.0
    assert round(sc["identity"]["exp_lambdaTp_vs_norb"], 2) == 4.02
    assert round(sc["faithful"]["exp_lambdaTp_vs_norb"], 2) == 4.03
    for form in ("identity", "faithful"):
        e = sc[form]["exp_lambdaTp_vs_norb"]
        assert round(e, 1) == 4.0
        # the stored score is the same derivation (no silent drift between the record json and its code)
        assert all(abs(a - b) < 1e-12 for a, b in zip(sc[form]["r"], L3["score"]["1.7"][form]["r"]))
    assert round(sc["exp_lambdaH_vs_norb"], 2) == 1.75
    # 2026-11-30: the entrywise r (50-64) and lambda_T p ~ n_orb^4.0 are retired from the paper (asymmetric norms;
    # record 2026-11-30_avery_symmetric_cost). They stay pinned here as RECORD values; the paper now prints the
    # Pauli-norm ratios, guarded by tests/test_avery_symmetric_cost.py.
    assert "{p60_avery_lih_r_matched_low}{50}" not in paper and "{p60_avery_lih_r_matched_high}{64}" not in paper
    assert "{p60_avery_lih_lambdaH_exponent}{1.75}" in paper


@pytest.fixture(scope="module")
def live_std() -> dict:
    return C.standard_side(1.70, n_orbs=(5, 6), verbose=False)


def test_lambdaH_live_n5_n6(L2, L3, live_std):
    """LIVE: lambda_H at n_orb = 5, 6 (k = 1.70), both JW routes, against the stored values to 1e-10."""
    stored = L3["standard"]["1.7"]["rows"]
    av = C.avery_side(L2)
    for n, r_id_printed, r_fa_printed in (("5", 49.95, 50.01), ("6", 64.20, 64.24)):
        row = live_std["rows"][n]
        assert abs(row["lambda_H"] - stored[n]["lambda_H"]) < 1e-10
        assert abs(row["lambda_H_route2"] - stored[n]["lambda_H"]) < 1e-10
        assert row["pauli_count"] == stored[n]["pauli_count"]
        # r re-formed with the live standard half (the Avery half lambda_T p is record-only)
        assert round(av[n]["identity"]["lambda_T_p"] / row["lambda_H"], 2) == r_id_printed
        assert round(av[n]["faithful"]["lambda_T_p"] / row["lambda_H"], 2) == r_fa_printed
