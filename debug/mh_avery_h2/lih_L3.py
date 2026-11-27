"""Record docs/predictions/2026-11-27_avery_lih_L3.md (committed 11a58143 before this ran).
Quantum cost of Avery's secular matrix (record L2) against the standard JW Hamiltonian on the same sigma space.

Avery side: debug/data/lih_L2.json, no recomputation.  p = sqrt(-2 E) with E the ELECTRONIC energy: Avery's
eigenvalue is p = sqrt(-2E) of the electronic problem (geovac/avery_molecular_sturmian_n.py secular() and solve()
use the electronic E; E_total = E + 3/R is added only for reporting).  lambda_T: identity form = ||T||_1 of the
identity run; faithful form = ||N^-1 T||_1 of the faithful run (T B = p N B <=> N^-1 T B = p B, the matrix whose
eigenvalue is estimated; record L2's 'faithful' column).

Standard side: geovac/sturmian_sigma_ci.py integrals, sub-space (i) = lowest n_orb one-electron (bare-nucleus)
orbitals of the canonically orthogonalised N_b = 4 one-k basis, Jordan-Wigner, identity excluded.

usage: python lih_L3.py run      (k = 1.70 and 1.75; writes debug/data/lih_L3.json)
"""
import json
import math
import sys
import time
from typing import Dict, Tuple

import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import eigsh

sys.path.insert(0, r"C:\Users\jlout\Desktop\Project_Geometric")
from openfermion import get_sparse_operator                      # noqa: E402
from geovac.qubit_encoding import _fermion_op_from_dict, exact_jordan_wigner  # noqa: E402
from geovac.sturmian_sigma_ci import SigmaSturmianBasis, canonical, fci_ms0, transform  # noqa: E402

ROOT = r"C:\Users\jlout\Desktop\Project_Geometric"
L2_JSON = ROOT + r"\debug\data\lih_L2.json"
DIAG_JSON = ROOT + r"\debug\data\lih_plateau_diag.json"
OUT = ROOT + r"\debug\data\lih_L3.json"
R, ZA, ZB, NB = 3.015, 3.0, 1.0, 4
VNN = ZA * ZB / R
N_ORBS = (3, 4, 5, 6)
CUT = 1e-11      # geovac.qubit_encoding.JW_CUTOFF, for the Pauli COUNT only (lambda is cutoff-free)


# ------------------------------------------------------------------ standard side

def subspace_integrals(k: float, ints=None):
    """(h, eri chemists') of the full canonical span and the h1 eigenvectors -- exactly sigma_ci's sub-space (i)."""
    bas = SigmaSturmianBasis(R, k, NB, ZA, ZB)
    S, h, eri = bas.integrals() if ints is None else ints
    X, condS, ndrop = canonical(S, 1e-8)
    hx, ex = transform(h, eri, X)
    _, U = np.linalg.eigh(hx)
    return hx, ex, U, dict(condS=condS, n_dropped=ndrop, n_indep=X.shape[1])


def fermion_dict(h: np.ndarray, eri: np.ndarray) -> Dict[tuple, float]:
    """Same mapping as geovac.qubit_encoding.build_fermion_op_from_integrals, but no 1e-12 integral skip."""
    n = h.shape[0]
    acc: Dict[tuple, float] = {}
    for p in range(n):
        for q in range(n):
            for s in range(2):
                key = ((2 * p + s, 1), (2 * q + s, 0))
                acc[key] = acc.get(key, 0.0) + h[p, q]
    for p in range(n):
        for q in range(n):
            for r in range(n):
                for s_ in range(n):
                    c = 0.5 * eri[p, q, r, s_]
                    for a in range(2):
                        for b in range(2):
                            P, Q, Rr, S = 2 * p + a, 2 * q + a, 2 * r + b, 2 * s_ + b
                            if P == Rr or Q == S:
                                continue
                            key = ((P, 1), (Rr, 1), (S, 0), (Q, 0))
                            acc[key] = acc.get(key, 0.0) + c
    return acc


def qubit_route1(acc: Dict[tuple, float]):
    """OpenFermion JW at the 2^20 scale (geovac.qubit_encoding.exact_jordan_wigner), cutoff 0."""
    return exact_jordan_wigner(_fermion_op_from_dict(0.0, acc), cutoff=0.0)


# --- route 2: own Jordan-Wigner via Majoranas on (x, z) bitmasks, exact dict accumulation, no tolerance
def _maj(j: int):
    """a_j = (c_{2j} + i c_{2j+1})/2 ; returns [(phase, x, z)] for a_j and a+_j in the P(x,z)=prod X^x Z^z form."""
    zlow = (1 << j) - 1
    X = (1.0 + 0j, 1 << j, zlow)                       # X_j Z_<j
    Y = (1j, 1 << j, zlow | (1 << j))                  # Y_j Z_<j = i X_j Z_j Z_<j
    ann = [(0.5 * X[0], X[1], X[2]), (0.5j * Y[0], Y[1], Y[2])]
    cre = [(0.5 * X[0], X[1], X[2]), (-0.5j * Y[0], Y[1], Y[2])]
    return ann, cre


def _mul(A, B):
    out: Dict[Tuple[int, int], complex] = {}
    for (ca, xa, za) in A:
        for (cb, xb, zb) in B:
            sgn = -1.0 if bin(za & xb).count("1") % 2 else 1.0
            key = (xa ^ xb, za ^ zb)
            out[key] = out.get(key, 0j) + ca * cb * sgn
    return [(c, x, z) for (x, z), c in out.items()]


def qubit_route2(acc: Dict[tuple, float]) -> Dict[Tuple[int, int], float]:
    """Pauli coefficients keyed by standard (x, z) masks (Y where both bits set)."""
    nmax = 1 + max(i for key in acc for (i, _) in key)
    ops = [_maj(j) for j in range(nmax)]
    tot: Dict[Tuple[int, int], complex] = {}
    for key, val in acc.items():
        prod = [(1.0 + 0j, 0, 0)]
        for (i, d) in key:
            prod = _mul(prod, ops[i][1] if d == 1 else ops[i][0])
        for (c, x, z) in prod:
            ph = (-1j) ** bin(x & z).count("1")       # P(x,z) = (-i)^{#Y} * standard string
            tot[(x, z)] = tot.get((x, z), 0j) + val * c * ph
    imag = max(abs(v.imag) for v in tot.values())
    assert imag < 1e-12, imag
    return {k: v.real for k, v in tot.items()}


def lam_count_route1(qop) -> Tuple[float, int, int]:
    nonid = {k: v for k, v in qop.terms.items() if k != ()}
    lam = float(sum(abs(v) for v in nonid.values()))
    return lam, sum(1 for v in nonid.values() if abs(v) > CUT), sum(1 for v in nonid.values() if v != 0)


def lam_route2(tot) -> float:
    return float(sum(abs(v) for k, v in tot.items() if k != (0, 0)))


def sector_lowest(qop, n_orb: int) -> float:
    """Lowest eigenvalue of the JW operator in N = 4, S_z = 0 (2 alpha on even modes, 2 beta on odd)."""
    nq = 2 * n_orb
    H = get_sparse_operator(qop, n_qubits=nq).tocsr()
    idx = []
    for s in range(2 ** nq):                         # OpenFermion: qubit 0 is the most significant bit
        occ = [(s >> (nq - 1 - q)) & 1 for q in range(nq)]
        if sum(occ[0::2]) == 2 and sum(occ[1::2]) == 2:
            idx.append(s)
    Hs = H[idx][:, idx]
    Hs = (Hs + Hs.getH()) * 0.5
    if Hs.shape[0] <= 400:
        w = np.linalg.eigvalsh(Hs.toarray().real)
        return float(w[0])
    return float(eigsh(Hs, k=1, which="SA")[0][0])


def standard_side(k: float, ints=None, n_orbs=N_ORBS) -> Dict[str, dict]:
    hx, ex, U, meta = subspace_integrals(k, ints)
    rows = {}
    for no in n_orbs:
        h2, e2 = transform(hx, ex, U[:, :no])
        acc = fermion_dict(h2, e2)
        q1 = qubit_route1(acc)
        lam1, npauli, npauli0 = lam_count_route1(q1)
        lam2 = lam_route2(qubit_route2(acc))
        E_ci = fci_ms0(h2, e2, 2)["E"]
        E_jw = sector_lowest(q1, no)
        rows[str(no)] = dict(n_orb=no, qubits=2 * no, lambda_H=lam1, lambda_H_route2=lam2,
                             L3b_rel=abs(lam1 - lam2) / lam1, pauli_count=npauli, pauli_count_tol0=npauli0,
                             E_ci_total=E_ci + VNN, E_jw_sector_total=E_jw + VNN, jw_minus_ci=E_jw - E_ci)
        print(k, rows[str(no)], flush=True)
    return dict(k=k, **meta, rows=rows)


# ------------------------------------------------------------------ Avery side

def avery_side() -> Dict[str, dict]:
    L2 = json.load(open(L2_JSON))["ladder"]
    out = {}
    for no in N_ORBS:
        d = L2[str(no)]
        row = dict(n_orb=no, K=d["identity"]["K"], qubits=math.ceil(math.log2(d["identity"]["K"])))
        for form, key in (("identity", "norm1"), ("faithful", "norm1_NinvT")):
            E = d[form]["E"]
            p = math.sqrt(-2 * E)
            row[form] = dict(E_electronic=E, E_total=d[form]["E_total"], p=p, lambda_T=d[form][key],
                             lambda_T_key=key, lambda_T_p=d[form][key] * p)
        out[str(no)] = row
    return out


def fit(x, y) -> float:
    return float(np.polyfit(np.log(x), np.log(y), 1)[0])


def score(avery, std) -> Dict[str, object]:
    res = {}
    for form in ("identity", "faithful"):
        r = [avery[str(n)][form]["lambda_T_p"] / std["rows"][str(n)]["lambda_H"] for n in N_ORBS]
        rises = any(b > a for a, b in zip(r, r[1:]))
        falls = any(b < a for a, b in zip(r, r[1:]))
        if all(x < 1 for x in r) and not rises:
            v = "AVERY-CHEAPER"
        elif all(x > 1 for x in r) and not falls:
            v = "STANDARD-CHEAPER"
        else:
            v = "MIXED / CROSSING"
        gaps = [1e3 * (avery[str(n)][form]["E_total"] - std["rows"][str(n)]["E_ci_total"]) for n in N_ORBS]
        res[form] = dict(r=r, verdict=v, r_rises_somewhere=rises, r_falls_somewhere=falls,
                         gap_avery_minus_std_mHa=gaps, gap_over_20mHa=[abs(g) > 20 for g in gaps],
                         exp_lambdaTp_vs_norb=fit(N_ORBS, [avery[str(n)][form]["lambda_T_p"] for n in N_ORBS]))
    res["exp_lambdaH_vs_norb"] = fit(N_ORBS, [std["rows"][str(n)]["lambda_H"] for n in N_ORBS])
    res["exp_pauli_vs_norb"] = fit(N_ORBS, [std["rows"][str(n)]["pauli_count"] for n in N_ORBS])
    return res


if __name__ == "__main__":
    t0 = time.time()
    diag = json.load(open(DIAG_JSON))
    E_diag6 = {str(r["k"]): r["E_i_h1"] for r in diag["scan"]}
    avery = avery_side()
    out = dict(avery=avery, standard={}, score={})
    for k in (1.70, 1.75):
        st = standard_side(k)
        st["L3a_diff_vs_plateau_diag_n6"] = st["rows"]["6"]["E_jw_sector_total"] - E_diag6[str(k)]
        st["plateau_diag_E_i_n6"] = E_diag6[str(k)]
        out["standard"][str(k)] = st
        out["score"][str(k)] = score(avery, st)
        print(k, "L3a", st["L3a_diff_vs_plateau_diag_n6"], out["score"][str(k)], flush=True)
    out["sec"] = time.time() - t0
    json.dump(out, open(OUT, "w"), indent=1)
