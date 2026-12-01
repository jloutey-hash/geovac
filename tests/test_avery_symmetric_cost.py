"""Paper 60 Sec. sec:manyelectron: Avery's molecular-Sturmian form against the standard Hamiltonian, ONE norm on both
sides (record docs/predictions/2026-11-30_avery_symmetric_cost.md, registered before computing).

r_P = lambda_T^P p / lambda_H.  lambda_T^P = identity-excluded Pauli 1-norm of the estimated matrix (T, or N^-1 T for
the faithful form) zero-padded to 2^ceil(log2 K); lambda_H = identity-excluded Jordan-Wigner 1-norm of the standard
Hamiltonian on the same orbitals; p = sqrt(-2 E_electronic).

WHAT IS LIVE AND WHAT IS STORED
-------------------------------
* LiH: the rebuilt estimated matrices are stored, sha-pinned (tests/data/avery_symcost/*.npy). Their ENTRYWISE sum is
  matched to the independently stored ladder of record L2 (tests/data/avery_lih/lih_L2.json) to 1e-10 relative, and
  each top eigenvalue equals the stored p = sqrt(-2E) to 1e-9 relative (the matrix is the self-consistent one at its
  energy; data agree to 1e-11). Both are necessary checks, not a full tie; the pinned r literals add more. The Pauli norm, p,
  r_P and the floor are then computed HERE.
* H2: n_orb = 2 is rebuilt LIVE from geovac.avery_molecular_sturmian at the stored energy (fast); n_orb = 10 for
  setup P is rebuilt live under --slow. The r at n_orb = 10 for setups P, B, C comes from the stored score json.
* The Pauli 1-norm is computed by a Walsh-Hadamard route and checked against the brute Kronecker route.

Wrong answers excluded (fire-tested 2026-11-30): the entrywise sum in place of the Pauli norm (gives 50-64);
the identity term included; p dropped; mean-diagonal padding in place of zero padding; a wrong printed literal;
an edited stored matrix.

OUTER-SEARCH SCOPE (/qa paper_60 run 4): r prices ONE estimate at the self-consistent energy; T depends on E and the
outer search over E is unpriced. test_h2_outer_search_margin pins the paper's step counts: k steps cost k r, so the
advantage is undone after ceil(1/r) steps -- three at every H2 point with n_orb = 2-4 (more at n_orb = 5, so "below five"
is the boundary), 22 to 28 at n_orb = 10. The count word is pinned at all three loci (abstract, Caps, conclusion).
"""
import hashlib
import itertools
import json
import math
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / "tests" / "data" / "avery_symcost"
LIH = ROOT / "tests" / "data" / "avery_lih"
PAPER = ROOT / "papers" / "group2_quantum_chemistry" / "paper_60_sturmian_secular_quantum.tex"


def pad(M: np.ndarray, fill: float = 0.0) -> np.ndarray:
    K = M.shape[0]
    D = 2 ** max(1, math.ceil(math.log2(K)))
    P = np.eye(D, dtype=complex) * fill
    P[:K, :K] = M
    return P


def _wht(a: np.ndarray) -> np.ndarray:
    a = a.astype(complex).copy()
    n, h = a.shape[0], 1
    while h < n:
        a = a.reshape(-1, 2, h)
        a = np.stack((a[:, 0] + a[:, 1], a[:, 0] - a[:, 1]), axis=1).reshape(n)
        h *= 2
    return a


def pauli1(M: np.ndarray, include_identity: bool = False) -> float:
    D = M.shape[0]
    b = np.arange(D)
    tot = 0.0
    for x in range(D):
        c = np.abs(_wht(M[b, b ^ x])) / D
        if x == 0 and not include_identity:
            c[0] = 0.0
        tot += c.sum()
    return float(tot)


def pauli1_brute(M: np.ndarray) -> float:
    D = M.shape[0]
    q = int(round(math.log2(D)))
    I = np.eye(2); X = np.array([[0, 1], [1, 0]]); Y = np.array([[0, -1j], [1j, 0]]); Z = np.diag([1, -1])
    tot = 0.0
    for idx, ps in enumerate(itertools.product([I, X, Y, Z], repeat=q)):
        if idx == 0:
            continue
        P = ps[0]
        for p in ps[1:]:
            P = np.kron(P, p)
        tot += abs(np.trace(P @ M)) / D
    return float(tot)


def every_literal(paper: str, key: str) -> set:
    """All literals the paper prints under \\gvq{key}{...} (every locus, not just one)."""
    import re
    found = set(re.findall(r"\\gvq\{" + re.escape(key) + r"\}\{([^}]*)\}", paper))
    assert found, key
    return found


def r_P(M: np.ndarray, p: float, lamH: float) -> float:
    return pauli1(pad(M)) * p / lamH


@pytest.fixture(scope="module")
def paper() -> str:
    return PAPER.read_text(encoding="utf-8")


@pytest.fixture(scope="module")
def lih() -> dict:
    lad = json.loads((LIH / "lih_L2.json").read_text())["ladder"]
    std = json.loads((LIH / "lih_L3.json").read_text())["standard"]["1.7"]["rows"]
    out = {}
    for n in (3, 4, 5, 6):
        for form in ("identity", "faithful"):
            M = np.load(DATA / f"avery_symcost_lih_T_{n}_{form}.npy")
            E = lad[str(n)][form]["E"]
            ref = lad[str(n)][form]["norm1" if form == "identity" else "norm1_NinvT"]
            out[(n, form)] = dict(M=M, p=math.sqrt(-2 * E), lamH=std[str(n)]["lambda_H"], ref=ref)
    return out


def test_manifest():
    man = json.loads((DATA / "SHA256.json").read_text())["files"]
    assert len(man) == 12
    for name, rec in man.items():
        assert hashlib.sha256((DATA / name).read_bytes()).hexdigest() == rec["sha256"], name


@pytest.mark.parametrize("q", [2, 3, 4])
def test_wht_equals_brute(q):
    rng = np.random.default_rng(q)
    D = 2 ** q
    M = rng.normal(size=(D, D)) + 1j * rng.normal(size=(D, D))
    assert abs(pauli1(M) - pauli1_brute(M)) < 1e-10 * pauli1_brute(M)


def test_lih_matrices_tie_to_record(lih):
    for (n, form), d in lih.items():
        assert d["M"].shape == ({3: 6, 4: 20, 5: 50, 6: 105}[n],) * 2
        assert abs(np.abs(d["M"]).sum() - d["ref"]) < 1e-10 * d["ref"], (n, form)
        top = float(np.max(np.linalg.eigvals(d["M"]).real))
        assert abs(top - d["p"]) < 1e-9 * d["p"], (n, form, top, d["p"])


def test_lih_pauli_brute_n3(lih):
    d = lih[(3, "identity")]
    assert abs(pauli1(pad(d["M"])) - pauli1_brute(pad(d["M"]))) < 1e-10


def test_lih_verdict_and_matched_range(lih, paper):
    r = {k: r_P(d["M"], d["p"], d["lamH"]) for k, d in lih.items()}
    for form in ("identity", "faithful"):
        seq = [r[(n, form)] for n in (3, 4, 5, 6)]
        assert all(x > 1 for x in seq), seq                      # STANDARD-CHEAPER
        assert max(seq) / min(seq) < 1.1                         # flat
    assert round(r[(6, "identity")], 3) == 2.192                 # matched low  (C21 p60_avery_lih_r_matched_low)
    assert round(r[(5, "identity")], 3) == 2.281                 # matched high (C21 p60_avery_lih_r_matched_high)
    assert round(r[(6, "faithful")], 3) == 2.197
    assert [round(r[(n, "identity")], 2) for n in (3, 4, 5, 6)] == [2.14, 2.28, 2.28, 2.19]
    assert every_literal(paper, "p60_avery_lih_r_matched_low") == {f"{r[(6, 'identity')]:.2f}"}
    assert every_literal(paper, "p60_avery_lih_r_matched_high") == {f"{r[(5, 'identity')]:.2f}"}
    assert "$2.14$, $2.28$, $2.28$ and $2.19$" in paper


def test_lih_growth_exponent(lih, paper):
    x = [3, 4, 5, 6]
    y = [pauli1(pad(lih[(n, "identity")]["M"])) * lih[(n, "identity")]["p"] for n in x]
    e = float(np.polyfit(np.log(x), np.log(y), 1)[0])
    assert round(e, 2) == 1.79
    assert every_literal(paper, "p60_avery_lih_lambdaTPp_exponent") == {f"{e:.2f}"}


def test_lih_not_encoding_independent(lih, paper):
    """The floor (half the spectral spread of T) gives a ratio below 1: the verdict is Pauli-LCU specific."""
    fl = []
    for n in (3, 4, 5, 6):
        d = lih[(n, "identity")]
        w = np.linalg.eigvalsh(d["M"])
        fl.append((w[-1] - w[0]) / 2 * d["p"] / d["lamH"])
    assert all(f < 1 for f in fl)
    assert [round(f, 2) for f in (fl[-1], fl[0])] == [0.23, 0.51]
    mp = lih[(3, "identity")]
    mean = float(np.trace(mp["M"]) / mp["M"].shape[0])
    assert round(pauli1(pad(mp["M"], mean)) * mp["p"] / mp["lamH"], 2) == 0.89
    assert "only $0.23$ to $0.51$" in paper and "$0.89$ at $n_{\\rm orb}=3$" in paper


def test_h2_stored_scores(paper):
    r10 = {}
    for s in "PABC":
        d = json.loads((DATA / f"avery_symcost_h2_{s}.json").read_text())
        seq = [row["identity"]["r_P"] for row in d["rows"]]
        assert [row["n_orb"] for row in d["rows"]] == list(range(2, 11))
        assert all(x < 1 for x in seq), (s, seq)                  # AVERY-CHEAPER
        r10[s] = seq[-1]
    assert [round(r10[s], 3) for s in "PBC"] == [0.036, 0.043, 0.047]
    assert r10["P"] < r10["B"] < r10["C"]                         # rises slightly with the basis
    for s, nb in zip("PBC", (3, 4, 5)):
        assert every_literal(paper, f"p60_avery_h2_r10_nb{nb}") == {f"{r10[s]:.3f}"}


def test_h2_outer_search_margin(paper):
    """Paper: three outer-search steps undo the H2 advantage below five orbitals; at ten orbitals it takes 22."""
    small, five, r10 = [], [], []
    for s in "PABC":
        rows = json.loads((DATA / f"avery_symcost_h2_{s}.json").read_text())["rows"]
        small += [row["identity"]["r_P"] for row in rows if row["n_orb"] <= 4]
        five += [row["identity"]["r_P"] for row in rows if row["n_orb"] == 5]
        r10.append(rows[-1]["identity"]["r_P"])
    assert {math.ceil(1 / x) for x in small} == {3}
    assert min(math.ceil(1 / x) for x in five) > 3            # "below five orbitals" is the boundary
    assert (min(math.ceil(1 / x) for x in r10), max(math.ceil(1 / x) for x in r10)) == (22, 28)
    assert (round(min(small), 2), round(max(small), 2)) == (0.35, 0.49)
    flat = " ".join(paper.split())
    assert "three of its steps would undo the advantage below five orbitals" in flat           # abstract
    assert "three steps undo the advantage at $n_{\\rm orb}=2$--$4$ ($r=0.35$--$0.49$), while at " \
           "$n_{\\rm orb}=10$ it takes $22$ to $28$" in flat                                     # Caps
    assert "three of its steps undo the advantage below five orbitals" in flat                 # conclusion


def _h2_live(n: int) -> float:
    from geovac.avery_molecular_sturmian import MolecularSturmianH2, grid_pair
    l3 = json.loads((ROOT / "tests" / "data" / "avery_h2_l3.json").read_text())["setups"]["P"]
    row = [r for r in l3["rows"] if r["n_orb"] == n][0]
    mh, g = MolecularSturmianH2(l3["R"], l3["nb"]), grid_pair(l3["R"])
    T0, Tp, _ = mh.secular(mh.configs(n), row["E_avery"], g)
    T = T0 + Tp
    assert abs(np.abs(T).sum() - row["norm1"]) < 1e-8 * row["norm1"]
    return r_P(T, math.sqrt(-2 * row["E_avery"]), row["lambda_H"])


def test_h2_live_n2():
    d = json.loads((DATA / "avery_symcost_h2_P.json").read_text())["rows"][0]
    r = _h2_live(2)
    assert abs(r - d["identity"]["r_P"]) < 1e-10
    assert round(r, 3) == 0.495


@pytest.mark.slow
def test_h2_live_n10():
    assert round(_h2_live(10), 4) == 0.0361
