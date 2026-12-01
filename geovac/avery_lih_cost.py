"""Quantum cost of Avery's secular matrix against the standard Jordan-Wigner Hamiltonian on LiH (sigma space).

Paper 60, Sec. ``sec:manyelectron`` (the "Cost against the standard Hamiltonian on the same orbitals"
paragraph); record ``docs/predictions/2026-11-27_avery_lih_L3.md``.  Promoted verbatim (logic unchanged) from the
record's driver so that the paper-backing test ``tests/test_avery_lih_l3.py`` does not import from the prunable
``debug/`` tree.

RETIRED cost model (record docs/predictions/2026-11-30_avery_symmetric_cost.md): lambda_T below is the ENTRYWISE
sum, not the Pauli 1-norm lambda_H is; the r and verdict ``score`` returns (about 50-64 at n_orb = 5-6) are that
retired comparison. Paper 60's cost paragraph now uses the Pauli 1-norm on both sides
(tests/test_avery_symmetric_cost.py); this module still backs lambda_H and the JW/CI checks.

Avery side: the ladder of record L2 (``ladder`` of its json), no recomputation.  p = sqrt(-2 E) with E the
ELECTRONIC energy (Avery's eigenvalue is p = sqrt(-2E) of the electronic problem; E_total = E + 3/R is added only
for reporting).  lambda_T: identity form = ||T||_1 of the identity run; faithful form = ||N^-1 T||_1 of the
faithful run (T B = p N B <=> N^-1 T B = p B, the matrix whose eigenvalue is estimated).

Standard side: ``geovac.sturmian_sigma_ci`` integrals, sub-space (i) = lowest n_orb one-electron (bare-nucleus)
orbitals of the canonically orthogonalised N_b = 4 one-k basis, Jordan-Wigner, identity excluded.  lambda_H is
computed by two routes: OpenFermion's JW (``geovac.qubit_encoding.exact_jordan_wigner``, cutoff 0) and an
independent Majorana JW on (x, z) bitmasks with exact dict accumulation.
"""
import math
from typing import Any, Dict, List, Optional, Sequence, Tuple

import numpy as np
from scipy.sparse.linalg import eigsh

from openfermion import get_sparse_operator
from geovac.qubit_encoding import _fermion_op_from_dict, exact_jordan_wigner
from geovac.sturmian_sigma_ci import SigmaSturmianBasis, canonical, fci_ms0, transform

R, ZA, ZB, NB = 3.015, 3.0, 1.0, 4
VNN = ZA * ZB / R
N_ORBS: Tuple[int, ...] = (3, 4, 5, 6)
CUT = 1e-11      # geovac.qubit_encoding.JW_CUTOFF, for the Pauli COUNT only (lambda is cutoff-free)


# ------------------------------------------------------------------ standard side

def subspace_integrals(k: float, ints: Optional[tuple] = None) -> Tuple[np.ndarray, np.ndarray, np.ndarray, dict]:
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


def qubit_route1(acc: Dict[tuple, float]) -> Any:
    """OpenFermion JW at the 2^20 scale (geovac.qubit_encoding.exact_jordan_wigner), cutoff 0."""
    return exact_jordan_wigner(_fermion_op_from_dict(0.0, acc), cutoff=0.0)


# --- route 2: own Jordan-Wigner via Majoranas on (x, z) bitmasks, exact dict accumulation, no tolerance
def _maj(j: int) -> Tuple[List[Tuple[complex, int, int]], List[Tuple[complex, int, int]]]:
    """a_j = (c_{2j} + i c_{2j+1})/2 ; returns [(phase, x, z)] for a_j and a+_j in the P(x,z)=prod X^x Z^z form."""
    zlow = (1 << j) - 1
    X = (1.0 + 0j, 1 << j, zlow)                       # X_j Z_<j
    Y = (1j, 1 << j, zlow | (1 << j))                  # Y_j Z_<j = i X_j Z_j Z_<j
    ann = [(0.5 * X[0], X[1], X[2]), (0.5j * Y[0], Y[1], Y[2])]
    cre = [(0.5 * X[0], X[1], X[2]), (-0.5j * Y[0], Y[1], Y[2])]
    return ann, cre


def _mul(A: List[Tuple[complex, int, int]], B: List[Tuple[complex, int, int]]) -> List[Tuple[complex, int, int]]:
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


def lam_count_route1(qop: Any) -> Tuple[float, int, int]:
    """(lambda without identity, Pauli count above CUT, Pauli count of nonzero terms) of an OpenFermion QubitOperator."""
    nonid = {k: v for k, v in qop.terms.items() if k != ()}
    lam = float(sum(abs(v) for v in nonid.values()))
    return lam, sum(1 for v in nonid.values() if abs(v) > CUT), sum(1 for v in nonid.values() if v != 0)


def lam_route2(tot: Dict[Tuple[int, int], float]) -> float:
    """lambda without identity from route-2 (x, z)-keyed coefficients."""
    return float(sum(abs(v) for k, v in tot.items() if k != (0, 0)))


def sector_lowest(qop: Any, n_orb: int) -> float:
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


def standard_side(k: float, ints: Optional[tuple] = None, n_orbs: Sequence[int] = N_ORBS,
                  verbose: bool = True) -> Dict[str, Any]:
    """Standard-side rows (lambda_H both routes, Pauli count, CI and JW-sector energies) per n_orb at scale k."""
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
        if verbose:
            print(k, rows[str(no)], flush=True)
    return dict(k=k, **meta, rows=rows)


# ------------------------------------------------------------------ Avery side

def avery_side(L2: Dict[str, dict]) -> Dict[str, dict]:
    """Avery-side rows from record L2's ``ladder`` dict (keys '3'..'6'); no recomputation."""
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


def fit(x: Sequence[float], y: Sequence[float]) -> float:
    """Least-squares slope of log y against log x."""
    return float(np.polyfit(np.log(x), np.log(y), 1)[0])


def score(avery: Dict[str, dict], std: Dict[str, Any]) -> Dict[str, object]:
    """Record L3's decision rule: r = lambda_T p / lambda_H per n_orb, verdict, gaps, growth exponents."""
    res: Dict[str, object] = {}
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
