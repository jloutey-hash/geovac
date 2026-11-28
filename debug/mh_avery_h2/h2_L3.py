"""Record docs/predictions/2026-11-27_avery_h2_L3.md: H2 Avery secular matrix vs standard JW Hamiltonian cost.

Avery side from tests/data/paper60_mh_ladder.json (no recomputation). Standard side: geovac.sturmian_sigma_ci
integrals, sub-space (i), JW via geovac.avery_lih_cost's two routes. Output debug/data/h2_L3_<setup>.json.
"""
import json
import math
import sys
import time

import numpy as np
from openfermion import get_sparse_operator

from geovac.avery_lih_cost import fermion_dict, fit, lam_count_route1, lam_route2, qubit_route1, qubit_route2
from geovac.sturmian_sigma_ci import SigmaSturmianBasis, canonical, fci_ms0, transform

SETUPS = {"R1.4_nb3": (1.4, 3), "R2.0_nb3": (2.0, 3), "R1.4_nb4": (1.4, 4), "R1.4_nb5": (1.4, 5)}
KGRID = [round(0.70 + 0.05 * i, 2) for i in range(19)]          # 0.70 .. 1.60
NORB = list(range(2, 11))
ONLY = sys.argv[1:] or list(SETUPS)


def sector2(qop, n_orb: int) -> float:
    """Lowest eigenvalue of the JW operator in N = 2, S_z = 0 (one alpha on even modes, one beta on odd)."""
    nq = 2 * n_orb
    H = get_sparse_operator(qop, n_qubits=nq).tocsr()
    idx = [s for s in range(2 ** nq)
           if sum((s >> (nq - 1 - q)) & 1 for q in range(0, nq, 2)) == 1
           and sum((s >> (nq - 1 - q)) & 1 for q in range(1, nq, 2)) == 1]
    Hs = H[idx][:, idx].toarray()
    return float(np.linalg.eigvalsh(0.5 * (Hs + Hs.conj().T).real)[0])


def subspace(R: float, nb: int, k: float):
    bas = SigmaSturmianBasis(R, k, nb, 1.0, 1.0)
    S, h, eri = bas.integrals()
    X, condS, ndrop = canonical(S, 1e-8)
    hx, ex = transform(h, eri, X)
    _, U = np.linalg.eigh(hx)
    return hx, ex, U, dict(condS=float(condS), n_dropped=int(ndrop), n_indep=int(X.shape[1]))


def e_fci(hx, ex, U, no: int) -> float:
    h2, e2 = transform(hx, ex, U[:, :no])
    return float(fci_ms0(h2, e2, 1)["E"])


def main() -> None:
    lad = json.load(open("tests/data/paper60_mh_ladder.json"))
    # span-edge record (2026-11-27_avery_h2_L3_span.md): N_b = 5 Avery side computed by avery_h2_nb5.py
    import glob
    rows5 = sorted((json.load(open(f)) for f in glob.glob("debug/data/h2_nb5_avery_*.json")), key=lambda r: r["n_orb"])
    lad["setups"]["R1.4_nb5"] = rows5
    lad["faithful"]["R1.4_nb5"] = rows5
    rescore = "--rescore" in ONLY
    for name in [x for x in ONLY if x != "--rescore"] or list(SETUPS):
        R, nb = SETUPS[name]
        t0 = time.time()
        if rescore:
            res = json.load(open(f"debug/data/h2_L3_{name}_std.json"))
            kbest, knb = res["k_best"], res["k_neighbour"]
            score(res, lad, name, kbest, knb, t0)
            continue
        cache, scan = {}, {}
        grid = list(KGRID)
        while True:
            for k in grid:
                if k not in cache:
                    cache[k] = subspace(R, nb, k)
                    hx, ex, U, meta = cache[k]
                    scan[k] = e_fci(hx, ex, U, min(10, meta["n_indep"]))
                    print(name, "scan", k, scan[k], meta, flush=True)
            kbest = min(scan, key=scan.get)
            if kbest == min(grid):
                grid = [round(kbest - 0.05 * i, 2) for i in range(1, 5)] + grid
            elif kbest == max(grid):
                grid = grid + [round(kbest + 0.05 * i, 2) for i in range(1, 5)]
            else:
                break
        knb = min((k for k in scan if k != kbest), key=lambda k: abs(k - kbest) + 1e-9 * scan[k])
        res = dict(R=R, nb=nb, k_scan={str(k): scan[k] for k in sorted(scan)}, k_best=kbest, k_neighbour=knb, std={})
        for k in (kbest, knb):
            hx, ex, U, meta = cache[k]
            rows = {}
            for no in NORB:
                h2, e2 = transform(hx, ex, U[:, :no])
                acc = fermion_dict(h2, e2)
                q1 = qubit_route1(acc)
                lam1, npauli, npauli0 = lam_count_route1(q1)
                lam2 = lam_route2(qubit_route2(acc))
                E = float(fci_ms0(h2, e2, 1)["E"])
                row = dict(n_orb=no, qubits=2 * no, lambda_H=lam1, lambda_H_route2=lam2,
                           L3b_rel=abs(lam1 - lam2) / lam1, pauli_count=npauli, pauli_count_tol0=npauli0,
                           E_ci=E)
                if name == "R1.4_nb3" and no <= 6:
                    row["E_jw_sector"] = sector2(q1, no)
                    row["jw_minus_ci"] = row["E_jw_sector"] - E
                rows[str(no)] = row
                print(name, k, row, flush=True)
            res["std"][str(k)] = dict(meta=meta, rows=rows)
        res["sec_std"] = time.time() - t0
        json.dump(res, open(f"debug/data/h2_L3_{name}_std.json", "w"), indent=1)
        if len(lad["setups"].get(name, [])) == len(NORB):
            score(res, lad, name, kbest, knb, t0)


def score(res, lad, name, kbest, knb, t0) -> None:
    if True:
        # Avery side and score at k_best (and the neighbour)
        A = {str(r["n_orb"]): r for r in lad["setups"][name]}
        F = {str(r["n_orb"]): r for r in lad["faithful"][name]}
        res["score"] = {}
        for k in (kbest, knb):
            rows = res["std"][str(k)]["rows"]
            sc = {}
            for form in ("identity", "faithful"):
                ns = NORB if form == "identity" else [n for n in NORB if F[str(n)].get("dE_mHa") is not None]
                pts = []
                for n in ns:
                    if form == "identity":
                        E, lam = A[str(n)]["E"], A[str(n)]["norm1"]
                    else:
                        E, lam = A[str(n)]["E"] + 1e-3 * F[str(n)]["dE_mHa"], F[str(n)]["norm1_NinvT"]
                    p = math.sqrt(-2 * E)
                    lH = rows[str(n)]["lambda_H"]
                    pts.append(dict(n_orb=n, K=A[str(n)]["K"], E_avery=E, E_std=rows[str(n)]["E_ci"],
                                    gap_mHa=1e3 * (E - rows[str(n)]["E_ci"]), lambda_T=lam, p=p,
                                    lambda_T_p=lam * p, lambda_H=lH, r=lam * p / lH,
                                    qubits_avery=math.ceil(math.log2(A[str(n)]["K"])), qubits_std=2 * n))
                r = [q["r"] for q in pts]
                rises = any(b > a for a, b in zip(r, r[1:]))
                falls = any(b < a for a, b in zip(r, r[1:]))
                if all(x < 1 for x in r) and not rises:
                    v = "AVERY-CHEAPER"
                elif all(x > 1 for x in r) and not falls:
                    v = "STANDARD-CHEAPER"
                else:
                    v = "MIXED / CROSSING"
                x = [q["n_orb"] for q in pts]
                sc[form] = dict(points=pts, verdict=v, r_rises=rises, r_falls=falls,
                                exp_lambdaTp=fit(x, [q["lambda_T_p"] for q in pts]),
                                exp_lambdaH=fit(x, [q["lambda_H"] for q in pts]),
                                exp_r=fit(x, r), exp_r_top3=fit(x[-3:], r[-3:]),
                                exp_pauli=fit(x, [rows[str(n)]["pauli_count"] for n in x]),
                                gap_over_20=[abs(q["gap_mHa"]) > 20 for q in pts])
                print(name, k, form, v, [round(t, 3) for t in r], flush=True)
            res["score"][str(k)] = sc
        res["sec"] = time.time() - t0
        json.dump(res, open(f"debug/data/h2_L3_{name}.json", "w"), indent=1)


if __name__ == "__main__":
    main()
