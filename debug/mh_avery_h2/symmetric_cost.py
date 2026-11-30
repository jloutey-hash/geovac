"""Record docs/predictions/2026-11-30_avery_symmetric_cost.md (committed 609412bc before this ran).

Avery secular matrix T rebuilt by one secular() call at the stored self-consistent energy; identity-excluded
Pauli 1-norm by a Walsh-Hadamard transform; compared with the stored identity-excluded JW 1-norm of H.

usage: python symmetric_cost.py controls | h2 <P|B|C|A> | lih <n_orb> [<n_orb> ...]
Output: debug/data/avery_symcost_<job>.json (one file per job, so jobs can run in parallel).
"""
import itertools
import json
import math
import sys
import time

import numpy as np

sys.path.insert(0, r"C:\Users\jlout\Desktop\Project_Geometric")
from geovac.avery_molecular_sturmian import MolecularSturmianH2, grid_pair  # noqa: E402

ROOT = r"C:\Users\jlout\Desktop\Project_Geometric"
H2_SETUPS = {"P": "R1.4_nb3", "A": "R2.0_nb3", "B": "R1.4_nb4", "C": "R1.4_nb5"}


# ----------------------------------------------------------------------------------------------- norms
def pad(M: np.ndarray, fill: float = 0.0) -> np.ndarray:
    K = M.shape[0]
    q = max(1, math.ceil(math.log2(K)))
    D = 2 ** q
    P = np.eye(D, dtype=complex) * fill
    P[:K, :K] = M
    return P


def fwht(a: np.ndarray) -> np.ndarray:
    a = a.astype(complex).copy()
    h = 1
    n = a.shape[0]
    while h < n:
        a = a.reshape(-1, 2, h)
        a = np.stack((a[:, 0] + a[:, 1], a[:, 0] - a[:, 1]), axis=1).reshape(n)
        h *= 2
    return a


def pauli_coeffs_abs(M: np.ndarray) -> np.ndarray:
    """|tr(P M)| / D for P = X^x Z^z (phase irrelevant), as a D x D array indexed [x, z]."""
    D = M.shape[0]
    b = np.arange(D)
    out = np.empty((D, D))
    for x in range(D):
        out[x] = np.abs(fwht(M[b, b ^ x])) / D
    return out


def pauli1_noid(M: np.ndarray) -> float:
    c = pauli_coeffs_abs(M)
    return float(c.sum() - c[0, 0])


def pauli1_brute(M: np.ndarray, noid: bool = True) -> float:
    D = M.shape[0]
    q = int(round(math.log2(D)))
    I = np.eye(2); X = np.array([[0, 1], [1, 0]]); Y = np.array([[0, -1j], [1j, 0]]); Z = np.diag([1, -1])
    tot = 0.0
    for idx, ps in enumerate(itertools.product([I, X, Y, Z], repeat=q)):
        if noid and idx == 0:
            continue
        P = ps[0]
        for p in ps[1:]:
            P = np.kron(P, p)
        tot += abs(np.trace(P @ M)) / D
    return float(tot)


def measures(M: np.ndarray, T: np.ndarray) -> dict:
    """M = estimated matrix (T or N^-1 T); T = the symmetric secular matrix (for the floor)."""
    w = np.linalg.eigvals(M)
    w = np.real(w[np.abs(np.imag(w)) < 1e-9])
    mean_diag = float(np.real(np.trace(M)) / M.shape[0])
    return dict(K=int(M.shape[0]), D=int(pad(M).shape[0]),
                entry=float(np.abs(M).sum()),
                pauli_zero_pad=pauli1_noid(pad(M, 0.0)),
                pauli_mean_pad=pauli1_noid(pad(M, mean_diag)),
                maxcol=float(np.abs(M).sum(0).max()),
                floor=float((w.max() - w.min()) / 2) if len(w) else None,
                top_eig=float(w.max()) if len(w) else None)


def ratios(m: dict, p: float, lamH: float) -> dict:
    return dict(r_entry=m["entry"] * p / lamH, r_P=m["pauli_zero_pad"] * p / lamH,
                r_P_meanpad=m["pauli_mean_pad"] * p / lamH, r_maxcol=m["maxcol"] * p / lamH,
                r_floor=(m["floor"] * p / lamH) if m["floor"] is not None else None)


def verdict(rs):
    if all(x < 1 for x in rs):
        return "AVERY-CHEAPER"
    if all(x > 1 for x in rs):
        return "STANDARD-CHEAPER"
    return "MIXED / CROSSING"


def dump(job: str, obj) -> None:
    json.dump(obj, open(f"{ROOT}\\debug\\data\\avery_symcost_{job}.json", "w"), indent=1)


# ----------------------------------------------------------------------------------------------- H2
def h2_data(setup: str):
    l3 = json.load(open(f"{ROOT}\\tests\\data\\avery_h2_l3.json"))["setups"][setup]
    name = H2_SETUPS[setup]
    lad = json.load(open(f"{ROOT}\\tests\\data\\paper60_mh_ladder.json"))
    if name == "R1.4_nb5":
        import glob
        fa = sorted((json.load(open(f)) for f in glob.glob(f"{ROOT}\\debug\\data\\h2_nb5_avery_*.json")),
                    key=lambda r: r["n_orb"])
    else:
        fa = lad["faithful"].get(name, [])
    fa = {r["n_orb"]: r for r in fa}
    return l3, fa


def h2_job(setup: str, norbs=None) -> dict:
    l3, fa = h2_data(setup)
    R, nb = l3["R"], l3["nb"]
    mh, g = MolecularSturmianH2(R, nb), grid_pair(R)
    rows = []
    for row in l3["rows"]:
        n = row["n_orb"]
        if norbs and n not in norbs:
            continue
        t = time.time()
        E = row["E_avery"]
        cfgs = mh.configs(n)
        T0, Tp, betas = mh.secular(cfgs, E, g)
        T = T0 + Tp
        p = math.sqrt(-2 * E)
        lamH = row["lambda_H"]
        m = measures(T, T)
        out = dict(n_orb=n, K=len(cfgs), E=E, p=p, lambda_H=lamH,
                   S1_identity_rel=abs(m["entry"] - row["norm1"]) / row["norm1"],
                   identity=dict(m, **ratios(m, p, lamH)))
        f = fa.get(n)
        if f is not None:
            N = T0 @ np.diag(betas) / p
            NinvT_idE = np.linalg.solve(N, T)
            ref = f.get("norm1_NinvT")
            out["S1_faithful_rel_at_identity_E"] = (abs(np.abs(NinvT_idE).sum() - ref) / ref) if ref else None
            if f.get("dE_mHa") is not None:
                Ef = E + 1e-3 * f["dE_mHa"]
                pf = math.sqrt(-2 * Ef)
                T0f, Tpf, bf = mh.secular(cfgs, Ef, g)
                Tf = T0f + Tpf
                Nf = T0f @ np.diag(bf) / pf
                Mf = np.linalg.solve(Nf, Tf)
                mf = measures(Mf, Tf)
                out["faithful"] = dict(mf, E=Ef, p=pf, **ratios(mf, pf, lamH))
        out["sec"] = time.time() - t
        rows.append(out)
        print(setup, n, json.dumps({k: (v if not isinstance(v, dict) else {kk: vv for kk, vv in v.items()
                                                                           if kk.startswith("r_")})
                                    for k, v in out.items()}), flush=True)
    res = dict(setup=setup, name=H2_SETUPS[setup], R=R, nb=nb, k=l3["k"], rows=rows)
    for form in ("identity", "faithful"):
        pts = [r[form]["r_P"] for r in rows if form in r]
        if pts:
            res[f"verdict_{form}"] = verdict(pts)
            res[f"r_P_{form}"] = pts
    return res


# ----------------------------------------------------------------------------------------------- LiH
def lih_job(norbs) -> dict:
    from geovac.avery_molecular_sturmian_n import AveryMolecularSturmianN
    R, ZA, ZB, NB = 3.015, 3.0, 1.0, 4
    lad = json.load(open(f"{ROOT}\\debug\\data\\lih_L2.json"))["ladder"]
    std = json.load(open(f"{ROOT}\\debug\\data\\lih_L3.json"))["standard"]
    nn = AveryMolecularSturmianN(R, nb=NB, ZA=ZA, ZB=ZB, n_el=4)
    gp = grid_pair(R)
    rows = []
    for n in norbs:
        cfgs = nn.configs(n)
        row = dict(n_orb=n, K=len(cfgs), lambda_H={k: std[k]["rows"][str(n)]["lambda_H"] for k in std})
        for form in ("identity", "faithful"):
            t = time.time()
            E = lad[str(n)][form]["E"]
            p = math.sqrt(-2 * E)
            T0, Tp, betas = nn.secular(cfgs, E, gp)
            T = T0 + Tp
            if form == "identity":
                M, ref = T, lad[str(n)][form]["norm1"]
            else:
                N = T0 @ np.diag(betas) / p
                M, ref = np.linalg.solve(N, T), lad[str(n)][form]["norm1_NinvT"]
            m = measures(M, T)
            row[form] = dict(m, E=E, p=p, S1_rel=abs(m["entry"] - ref) / ref,
                             by_k={k: ratios(m, p, lh) for k, lh in row["lambda_H"].items()},
                             sec=time.time() - t)
            np.save(f"{ROOT}\\debug\\data\\avery_symcost_lih_T_{n}_{form}.npy", M)
            print("LiH", n, form, json.dumps({kk: vv for kk, vv in row[form].items() if kk != "by_k"}),
                  json.dumps(row[form]["by_k"]), flush=True)
        rows.append(row)
        dump(f"lih_{n}", row)
    return dict(rows=rows)


# ----------------------------------------------------------------------------------------------- controls
def controls() -> dict:
    out = {"S2_random": [], "S2_h2P": []}
    rng = np.random.default_rng(20261130)
    for q in (3, 5):
        for _ in range(3):
            D = 2 ** q
            M = rng.normal(size=(D, D)) + 1j * rng.normal(size=(D, D))
            a, b = pauli1_noid(M), pauli1_brute(M)
            out["S2_random"].append(dict(q=q, wht=a, brute=b, rel=abs(a - b) / b))
    l3, _ = h2_data("P")
    mh, g = MolecularSturmianH2(l3["R"], l3["nb"]), grid_pair(l3["R"])
    for row in l3["rows"]:
        n = row["n_orb"]
        if n > 6:
            continue
        T0, Tp, _ = mh.secular(mh.configs(n), row["E_avery"], g)
        M = pad(T0 + Tp)
        a, b = pauli1_noid(M), pauli1_brute(M)
        out["S2_h2P"].append(dict(n_orb=n, wht=a, brute=b, rel=abs(a - b) / b))
    out["S2_max_rel"] = max(x["rel"] for x in out["S2_random"] + out["S2_h2P"])
    out["S2_held"] = out["S2_max_rel"] < 1e-10
    print(json.dumps(out, indent=1), flush=True)
    return out


if __name__ == "__main__":
    st = sys.argv[1]
    if st == "controls":
        dump("controls", controls())
    elif st == "h2":
        dump(f"h2_{sys.argv[2]}", h2_job(sys.argv[2]))
    elif st == "lih":
        lih_job([int(x) for x in sys.argv[2:]])
