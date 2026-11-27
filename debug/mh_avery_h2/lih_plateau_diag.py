"""Record docs/predictions/2026-11-27_avery_lih_plateau_diag.md (committed a9869d8a before this ran).
Standard (non-isoenergetic) CI on the N_b = 4 two-centre Coulomb-Sturmian sigma basis at one scale k.

usage: python lih_plateau_diag.py controls | scan | full k [k ...] | gridcheck k
Rows go to debug/data/lih_plateau_diag.json (a dict keyed by stage)."""
import itertools
import json
import os
import sys
import time
import tracemalloc

import numpy as np

sys.path.insert(0, r"C:\Users\jlout\Desktop\Project_Geometric")
from geovac.avery_molecular_sturmian import ProlateGrid
from geovac.sturmian_sigma_ci import SigmaSturmianBasis, fci_ms0, sigma_ci

OUT = r"C:\Users\jlout\Desktop\Project_Geometric\debug\data\lih_plateau_diag.json"
R, ZA, ZB, NB = 3.015, 3.0, 1.0, 4
VNN = ZA * ZB / R
E_EXACT = -8.0705
AVERY6 = dict(identity=-7.94508, faithful=-7.96061)
H2_SIGMA_LIMIT = -1.161304   # Paper 12 sigma-only (j,l)=(3,3), R = 1.4011 (its published unconditioned value)
H2_HF_LIMIT = -1.133630
H2_AVERY_NB4 = -1.174475 + 0.0190   # record ..._robust.md setup B: 19.0 mHa above exact at K = 31
LIP_EXACT = -7.279913


def load():
    return json.load(open(OUT)) if os.path.exists(OUT) else {}


def save(key, val):
    d = load()
    d[key] = val
    json.dump(d, open(OUT, "w"), indent=1)


def clean(r):
    return {k: v for k, v in r.items() if k not in ("eps", "C")}


def control_fci_engine():
    """fci_ms0 vs brute Fock-space diagonalisation, random 8-fold-symmetric integrals, 4 e in 5 orbitals."""
    rng = np.random.default_rng(1)
    n = 5
    h = rng.standard_normal((n, n)); h = h + h.T
    A = rng.standard_normal((n, n, n, n))
    e = A + A.transpose(1, 0, 2, 3); e = e + e.transpose(0, 1, 3, 2); e = e + e.transpose(2, 3, 0, 1)
    ns = 2 * n
    dim = 2 ** ns

    def ann(j):
        M = np.zeros((dim, dim))
        for s in range(dim):
            if s >> j & 1:
                M[s ^ (1 << j), s] = (-1) ** bin(s & ((1 << j) - 1)).count("1")
        return M
    a = [ann(j) for j in range(ns)]
    sel = [s for s in range(dim) if bin(s & 31).count("1") == 2 and bin(s >> 5).count("1") == 2]
    ad = [x.T for x in a]
    H = np.zeros((dim, dim))
    for p, q in itertools.product(range(ns), repeat=2):
        if p // n == q // n:
            H += h[p % n, q % n] * ad[p] @ a[q]
    for p, q, r, s in itertools.product(range(ns), repeat=4):
        if p // n == q // n and r // n == s // n and e[p % n, q % n, r % n, s % n] != 0:
            H += 0.5 * e[p % n, q % n, r % n, s % n] * ad[p] @ ad[r] @ a[s] @ a[q]
    Hs = H[np.ix_(sel, sel)]
    Sp = sum(ad[j] @ a[j + n] for j in range(n))
    Sz = 0.5 * sum(ad[j] @ a[j] - ad[j + n] @ a[j + n] for j in range(n))
    S2 = (Sp.T @ Sp + Sz @ Sz + Sz)[np.ix_(sel, sel)]
    w, V = np.linalg.eigh(Hs)
    s2 = np.array([V[:, i] @ S2 @ V[:, i] for i in range(len(w))])
    brute = float(w[(np.abs(s2) < 1e-6) | (np.abs(s2 - 6) < 1e-6)][0])
    ours = fci_ms0(h, e, 2)["E"]
    return dict(brute=brute, fci_ms0=ours, diff=abs(brute - ours))


def control_h2_threshold():
    """Unregistered: the one-electron canonical threshold 1e-12 lets grid error through X^4 into the FCI."""
    r12 = sigma_ci(1.4, 1.2, NB, 1, 1, 2, canon_tol=1e-12)
    r8 = sigma_ci(1.4, 1.2, NB, 1, 1, 2, canon_tol=1e-8)
    return dict(k=1.2, condS=r12["condS"], E_fci_tol1e12=r12["fci"]["full"]["E"] + 1 / 1.4,
                E_fci_tol1e8=r8["fci"]["full"]["E"] + 1 / 1.4, E_hf_tol1e12=r12["E_hf"] + 1 / 1.4,
                E_hf_tol1e8=r8["E_hf"] + 1 / 1.4, n_dropped_1e8=r8["n_dropped"])


def control_h2():
    """H2, R = 1.4, N_b = 4, same code: k scan, HF and FCI on the full span (2 e)."""
    rows = []
    for k in (0.9, 1.0, 1.1, 1.2, 1.3, 1.4, 1.5, 1.6):
        r = sigma_ci(1.4, k, NB, 1, 1, 2, n_orbs=(None,))
        rows.append(dict(k=k, E_hf=r["E_hf"] + 1 / 1.4, E_fci=r["fci"]["full"]["E"] + 1 / 1.4, condS=r["condS"],
                         n_dropped=r["n_dropped"]))
        print("H2", rows[-1], flush=True)
    best = min(rows, key=lambda x: x["E_fci"])
    return dict(rows=rows, best=best, sigma_limit_paper12=H2_SIGMA_LIMIT, hf_limit=H2_HF_LIMIT,
                avery_nb4_K31=H2_AVERY_NB4,
                fci_above_sigma_limit_mHa=1e3 * (best["E_fci"] - H2_SIGMA_LIMIT),
                hf_above_hf_limit_mHa=1e3 * (min(x["E_hf"] for x in rows) - H2_HF_LIMIT),
                avery_minus_std_mHa=1e3 * (H2_AVERY_NB4 - best["E_fci"]))


def control_liplus():
    """Li+ one centre (A only, ZB = 0), m = 0 Sturmians, vs geovac.sturmian_solver.SturmianCI restricted to m = 0
    (independent integrals: analytic one-body, trapezoid R^k Slater integrals, Slater-Condon FCI)."""
    from geovac.sturmian_solver import SturmianCI
    out = []
    for nb in (2, 4):
        for k in (2.5, 3.0):
            ci = SturmianCI(3, 2, nb)
            ci.states = [s for s in ci.states if s[2] == 0]
            ci.n_spatial = len(ci.states); ci.n_sp = 2 * ci.n_spatial
            ci.sd_basis = list(itertools.combinations(range(ci.n_sp), 2)); ci.n_sd = len(ci.sd_basis)
            ci._sd_index = {sd: i for i, sd in enumerate(ci.sd_basis)}
            ref = float(ci.solve(k)["energy"])
            r = sigma_ci(R, k, nb, 3, 0, 2, centres="A")
            out.append(dict(nb=nb, k=k, ref=ref, ours=r["fci"]["full"]["E"], diff_mHa=1e3 * (r["fci"]["full"]["E"] - ref),
                            E_hf=r["E_hf"]))
            print("Li+", out[-1], flush=True)
    return dict(rows=out, exact=LIP_EXACT, hf_limit=-7.236415)


def scan():
    rows = []
    for k in np.round(np.arange(1.2, 2.21, 0.05), 3):   # canon_tol 1e-8 (sigma_ci default)
        t = time.time()
        ints = SigmaSturmianBasis(R, float(k), NB, ZA, ZB).integrals()
        r1 = sigma_ci(R, float(k), NB, ZA, ZB, 4, n_orbs=(6,), ints=ints)
        r2 = sigma_ci(R, float(k), NB, ZA, ZB, 4, n_orbs=(6,), ints=ints, orbitals="hf")
        rows.append(dict(k=float(k), E_hf=r1["E_hf"] + VNN, E_i_h1=r1["fci"]["6"]["E"] + VNN,
                         E_i_hforb=r2["fci"]["6"]["E"] + VNN, condS=r1["condS"], n_dropped=r1["n_dropped"],
                         sec=time.time() - t))
        print(rows[-1], flush=True)
    return rows


def full(ks):
    d = load().get("full", {})
    for k in ks:
        tracemalloc.start(); t = time.time()
        r = sigma_ci(R, k, NB, ZA, ZB, 4, n_orbs=(None, 6))
        peak = tracemalloc.get_traced_memory()[1]; tracemalloc.stop()
        row = dict(k=k, E_hf=r["E_hf"] + VNN, E_i=r["fci"]["6"]["E"] + VNN, E_ii=r["fci"]["full"]["E"] + VNN,
                   n_det_ii=r["fci"]["full"]["n_det"], n_dropped=r["n_dropped"], sym_resid=r["fci"]["full"]["sym_resid"], condS=r["condS"],
                   sec=time.time() - t, peak_MB_python=peak / 1e6)
        d[str(k)] = row
        print(row, flush=True)
        save("full", d)


def gridcheck(k):
    out = {}
    for name, (a, b) in {"default": (dict(nt=1201), dict(nt=2401)),
                         "fine": (dict(nt=2401, Lmax=36, neta=128), dict(nt=4801, Lmax=36, neta=128))}.items():
        gp = (ProlateGrid(R, **a), ProlateGrid(R, **b))
        r = sigma_ci(R, k, NB, ZA, ZB, 4, n_orbs=(6,), grids=gp)
        out[name] = dict(E_hf=r["E_hf"] + VNN, E_i=r["fci"]["6"]["E"] + VNN)
        print(name, out[name], flush=True)
    return dict(k=k, **out)


if __name__ == "__main__":
    st = sys.argv[1]
    if st == "controls":
        t = time.time()
        c = dict(fci_engine=control_fci_engine())
        print(c, flush=True)
        c["h2"] = control_h2()
        c["h2_threshold"] = control_h2_threshold()
        print(c["h2_threshold"], flush=True)
        c["liplus"] = control_liplus()
        c["sec"] = time.time() - t
        save("controls", c)
    elif st == "scan":
        save("scan", scan())
    elif st == "full":
        full([float(x) for x in sys.argv[2:]])
    elif st == "gridcheck":
        save("gridcheck", gridcheck(float(sys.argv[2])))
