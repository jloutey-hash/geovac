"""Record SA (docs/predictions/2026-12-01_hf_symmetry_adapted_counts.md): HF (and a water control) frozen-core JW
Pauli count and 1-norm in C2v-symmetry-adapted RHF orbitals.

Usage: python debug/p62_hf_symadapt.py <threads> <system> <basis>
  system: water | hf ; basis: ccpvdz | polopt | aug | sto_dzp   (water: ccpvdz only)
Threads are set before numpy is imported.
"""
import os
import sys

THREADS = sys.argv[1]
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[v] = THREADS

import importlib.util  # noqa: E402
import json  # noqa: E402
import time  # noqa: E402

import numpy as np  # noqa: E402

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
_s = importlib.util.spec_from_file_location("w", os.path.join(ROOT, "tests", "test_water_ccsd.py"))
w = importlib.util.module_from_spec(_s)
_s.loader.exec_module(w)
TD = os.path.join(ROOT, "tests", "data")
HFD = json.load(open(os.path.join(TD, "paper62_hf_2026_10_31.json")))
R_HF = HFD["R_HF"]
NUC_HF = [(np.zeros(3), 9.0), (np.array([0.0, 0.0, R_HF]), 1.0)]
H_EX = {"H1s": 1.212, "H1s'": 0.627}
S_N = (1, 1, 2, 2)
OUT = os.path.join(ROOT, "debug", "data", "p62_hf_symadapt.jsonl")
WATER_FILE = "cc-pvdz_H_O.json"


def hf_slater_dzp(n_gauss=12):
    """Record HS builder (debug/archive/chemistry_qc_arc/hf_slater_matched.py: slater_dzp), F on the origin, H on z."""
    ex = HFD["F_atom"]
    d_exp, p_exp = HFD["F_sto_pol"]
    X = NUC_HF[0][0]
    Es, Cs, cp = w.radial_atom([(n, z) for n, z in zip(S_N, ex["s"])], [(2, z) for z in ex["p"]], Z=9.0, q_p=5)
    fns, blocks = [], []
    for n, z in zip(S_N, ex["s"]):
        w.sto_shell(X, n, 0, z, n_gauss, fns, blocks)
    for z in ex["p"]:
        w.sto_shell(X, 2, 1, z, n_gauss, fns, blocks)
    nX = len(fns)
    w.sto_shell(X, 3, 2, d_exp, n_gauss, fns, blocks)
    C = NUC_HF[1][0]
    w.sto_shell(C, 1, 0, H_EX["H1s"], n_gauss, fns, blocks)
    w.sto_shell(C, 1, 0, H_EX["H1s'"], n_gauss, fns, blocks)
    w.sto_shell(C, 2, 1, p_exp, n_gauss, fns, blocks)
    cols = []
    s = [i for i in range(nX) if fns[i].lmn == (0, 0, 0)]
    for k in range(2):
        v = np.zeros(len(fns)); v[s] = Cs[:, k]; cols.append(v)
    v = np.zeros(len(fns)); v[s[int(np.argmin(ex["s"]))]] = 1.0; cols.append(v)
    jd = int(np.argmin(ex["p"]))
    for c in w.CART[1]:
        p = [i for i in range(nX) if fns[i].lmn == c]
        v = np.zeros(len(fns)); v[p] = cp; cols.append(v)
        v = np.zeros(len(fns)); v[p[jd]] = 1.0; cols.append(v)
    rest = w.spherical_map(fns, [b for b in blocks if b[1] >= nX])
    return fns, np.hstack([np.array(cols).T, rest])


def gaussian_hf(name):
    dz = os.path.join(TD, "paper62_hf_cc_pvdz_H_F_2026_10_31.json")
    aug = os.path.join(TD, "paper62_hf_aug_cc_pvdz_H_F_2026_10_31.json")
    if name == "polopt":
        data = json.load(open(dz))
        for Z, val, am in (("9", HFD["F_gto_pol"][0], 2), ("1", HFD["F_gto_pol"][1], 1)):
            for sh in data["elements"][Z]["electron_shells"]:
                if sh["angular_momentum"][0] == am and len(sh["exponents"]) == 1:
                    sh["exponents"] = [str(val)]
        tmp = os.path.join(ROOT, "debug", "data", "_p62_sa_polopt_tmp.json")
        json.dump(data, open(tmp, "w"))
        try:
            return w.gaussian_basis(tmp, NUC_HF)
        finally:
            os.remove(tmp)
    extra = {"tzpol": os.path.join(ROOT, "debug", "data", "basis", "ccpvdz_tzpol_H_F.json"),
             "ccpvtz": os.path.join(ROOT, "debug", "data", "basis", "cc-pvtz_H_F.json")}
    return w.gaussian_basis({"ccpvdz": dz, "aug": aug, **extra}[name], NUC_HF)


def ao_y_parity(fns, T):
    """+1/-1 per AO column: parity under y -> -y (all centres in the xz plane). Asserts each column is pure."""
    par = []
    for j in range(T.shape[1]):
        nz = np.nonzero(np.abs(T[:, j]) > 1e-14)[0]
        ps = {(-1) ** fns[i].lmn[1] for i in nz}
        assert len(ps) == 1, ("mixed y-parity AO column", j)
        par.append(ps.pop())
    for f in fns:
        assert abs(f.center[1]) < 1e-12, "centre off the xz plane"
    return np.array(par, dtype=float)


def symmetry_adapt(C, eps, S, par, tol=1e-6):
    """Rotate inside each degenerate block (|de| < tol) to eigenvectors of sigma_xz (= diag(par) in the AO basis)."""
    C = C.copy()
    n = len(eps)
    i, nblk = 0, 0
    while i < n:
        j = i + 1
        while j < n and abs(eps[j] - eps[i]) < tol:
            j += 1
        if j - i > 1:
            Cb = C[:, i:j]
            M = Cb.T @ S @ (par[:, None] * Cb)
            M = 0.5 * (M + M.T)
            _, U = np.linalg.eigh(M)
            C[:, i:j] = Cb @ U
            nblk += 1
        i = j
    # every orbital now has a definite y-parity
    mixed = 0
    for k in range(n):
        v = C[:, k]
        pv = float(v @ S @ (par * v))
        if abs(abs(pv) - 1) > 1e-8:
            mixed += 1
    return C, nblk, mixed


def measure(system, basis):
    t0 = time.time()
    if system == "water":
        nuc = w.water_nuclei()
        fns, T = w.gaussian_basis(w._basis(WATER_FILE), nuc)
    else:
        nuc = NUC_HF
        fns, T = hf_slater_dzp() if basis == "sto_dzp" else gaussian_hf(basis)
    S, h, g = w.ao_integrals(fns, nuc, T)
    enuc = w.vnn(nuc)
    E, eps, C = w.rhf(S, h, g, 10, enuc)
    par = ao_y_parity(fns, T)
    rows = {}
    Csa, nblk, mixed = symmetry_adapt(C, eps, S, par)
    for label, CC in (("canonical", C), ("symadapt", Csa)):
        hm = CC.T @ h @ CC
        gm = np.einsum("pqrs,pa,qb,rc,sd->abcd", g, CC, CC, CC, CC, optimize=True)
        hh, gg, ecore = w.freeze_core(hm, gm, 1)
        st = w.jw_pauli_stats(hh, gg, enuc + ecore)
        rows[label] = {"n_pauli": int(st["n_pauli"]), "one_norm": float(st["one_norm"])}
    row = {"system": system, "basis": basis, "threads": THREADS, "nbf": int(T.shape[1]), "RHF": float(E),
           "degenerate_blocks": nblk, "mixed_after": mixed, **{f"{k}_{q}": v[q] for k, v in rows.items() for q in v},
           "seconds": round(time.time() - t0, 1)}
    print(json.dumps(row), flush=True)
    with open(OUT, "a") as f:
        f.write(json.dumps(row) + "\n")


if __name__ == "__main__":
    measure(sys.argv[2], sys.argv[3])
