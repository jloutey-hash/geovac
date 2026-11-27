"""Record docs/predictions/2026-11-27_avery_lih_L2.md (committed 21f3220e before this ran).
LiH four-electron Avery molecular-Sturmian secular matrix: controls L2a, L2b first, then the K ladder.

usage: python lih_L2.py controls | ladder n_orb [n_orb ...] | gridcheck
Rows append to debug/data/lih_L2.json (a dict keyed by stage)."""
import itertools
import json
import os
import sys
import time
import tracemalloc

import numpy as np

sys.path.insert(0, r"C:\Users\jlout\Desktop\Project_Geometric")
from geovac.avery_molecular_sturmian import MolecularSturmianH2, ProlateGrid, grid_pair
from geovac.avery_molecular_sturmian_n import AveryMolecularSturmianN

OUT = r"C:\Users\jlout\Desktop\Project_Geometric\debug\data\lih_L2.json"
R, ZA, ZB, NB = 3.015, 3.0, 1.0, 4
E_EXACT_TOTAL = -8.0705
VNN = ZA * ZB / R


def load():
    return json.load(open(OUT)) if os.path.exists(OUT) else {}


def save(key, val):
    d = load()
    d[key] = val
    json.dump(d, open(OUT, "w"), indent=1)


def control_L2a():
    """N-electron code at N = 2 on H2 vs MolecularSturmianH2, same configurations, fixed E."""
    h2 = MolecularSturmianH2(1.4, 3)
    nn = AveryMolecularSturmianN(1.4, nb=3, ZA=1, ZB=1, n_el=2)
    g = grid_pair(1.4)
    out = {}
    for n_orb, E in ((4, -1.86), (5, -1.865)):
        cfgs = h2.configs(n_orb)
        T0a, Tpa, ba = h2.secular(cfgs, E, g)
        ncf = [((i, j), 0) for (i, j) in cfgs]
        T0b, Tpb, bb = nn.secular(ncf, E, g)
        # configuration signs are a gauge (eigh's eigenvector sign); align on the first row (all entries nonzero)
        sg = np.sign((T0a + Tpa)[0] / (T0b + Tpb)[0])
        Dg = np.diag(sg)
        raw = float(max(np.abs(T0a - T0b).max(), np.abs(Tpa - Tpb).max()))
        T0b, Tpb = Dg @ T0b @ Dg, Dg @ Tpb @ Dg
        out[f"n_orb={n_orb}"] = dict(K=len(cfgs), E=E, n_sign_flips=int((sg < 0).sum()), max_diff_raw=raw,
                                     max_dT0=float(np.abs(T0a - T0b).max()),
                                     max_dTp=float(np.abs(Tpa - Tpb).max()),
                                     max_dbeta=float(np.abs(ba - bb).max()),
                                     max_abs_T=float(np.abs(T0a + Tpa).max()))
        print("L2a", n_orb, out[f"n_orb={n_orb}"], flush=True)
    return out


def direct_closed(g, a, b, v):
    """<F|1|F>/4, <F|V0|F>/4, <F|V'|F>/4 for F = psi(1,2) psi(3,4), psi = a b - b a (spins alpha alpha beta beta),
    by explicit product expansion with the raw grid engine (no cofactors, no batched ERIs)."""
    fs = {0: a, 1: b}
    psi = [(+1, (0, 1)), (-1, (1, 0))]
    terms = [(c1 * c2, t1 + t2) for (c1, t1), (c2, t2) in itertools.product(psi, psi)]
    ov = {(x, y): g.integrate(fs[x] * fs[y]) for x in (0, 1) for y in (0, 1)}
    vv = {(x, y): g.integrate(fs[x] * v * fs[y]) for x in (0, 1) for y in (0, 1)}
    er = {}
    for x, y, z, w in itertools.product((0, 1), repeat=4):
        er[(x, y, z, w)] = g.eri(fs[x] * fs[y], fs[z] * fs[w])
    S = V = G = 0.0
    for (c, f), (cp, gg) in itertools.product(terms, terms):
        o = [ov[(f[e], gg[e])] for e in range(4)]
        S += c * cp * np.prod(o)
        for e in range(4):
            V += c * cp * vv[(f[e], gg[e])] * np.prod([o[x] for x in range(4) if x != e])
        for e, ff in itertools.combinations(range(4), 2):
            G += c * cp * er[(f[e], gg[e], f[ff], gg[ff])] * np.prod([o[x] for x in range(4) if x not in (e, ff)])
    return S / 4, V / 4, G / 4


def control_L2b():
    nn = AveryMolecularSturmianN(R, nb=NB, ZA=ZA, ZB=ZB, n_el=4)
    E = -9.0
    occ = (0, 0, 1, 1)
    cfg = [(occ, 0)]
    gp = grid_pair(R)
    res = []
    for g in gp:
        V0, Vee, betas, Ov = nn._matrices(cfg, E, g)
        beta, ks = nn.config_k(occ, E)
        a = nn.one.on_grid(g, ks[0], nn.one.coeffs(0, ks[0]))
        b = nn.one.on_grid(g, ks[1], nn.one.coeffs(1, ks[1]))
        v = -ZA / g.ra - ZB / g.rb
        S, V, G = direct_closed(g, a, b, v)
        res.append(dict(lowdin=(float(Ov[0, 0]), float(V0[0, 0]), float(Vee[0, 0])), direct=(S, V, G)))
    ric = lambda xs: (4 * xs[1] - xs[0]) / 3
    lo = [ric([r["lowdin"][t] for r in res]) for t in range(3)]
    di = [ric([r["direct"][t] for r in res]) for t in range(3)]
    out = dict(E=E, occ=occ, beta=beta, k=ks, lowdin=lo, direct=di,
               max_diff_raw=float(max(abs(x - y) for x, y in zip(lo, di))),
               expect_lowdin=(lo[1] + lo[2]) / lo[0], expect_direct=(di[1] + di[2]) / di[0])
    out["diff_expect"] = abs(out["expect_lowdin"] - out["expect_direct"])
    print("L2b", out, flush=True)
    return out


def direct_det(g, fa, sa, fc, sc, v):
    """<D_a|1|D_c>, <D_a|V0|D_c>, <D_a|V'|D_c> by the permutation sum over product functions (raw engine)."""
    from sympy.combinatorics import Permutation
    N = len(sa)
    S = V = G = 0.0
    for perm in itertools.permutations(range(N)):
        sg = Permutation(list(perm)).signature()
        if any(sa[e] != sc[perm[e]] for e in range(N)):
            continue
        f = fa; h = [fc[perm[e]] for e in range(N)]
        o = [g.integrate(f[e] * h[e]) for e in range(N)]
        S += sg * np.prod(o)
        for e in range(N):
            V += sg * g.integrate(f[e] * v * h[e]) * np.prod([o[x] for x in range(N) if x != e])
        for e, ff in itertools.combinations(range(N), 2):
            G += sg * g.eri(f[e] * h[e], f[ff] * h[ff]) * np.prod([o[x] for x in range(N) if x not in (e, ff)])
    return S, V, G


def control_offdiag():
    """Not registered: an off-diagonal open-shell four-electron CSF element, Loewdin vs permutation sum."""
    from geovac.avery_molecular_sturmian_n import spin_orbitals
    nn = AveryMolecularSturmianN(R, nb=NB, ZA=ZA, ZB=ZB, n_el=4)
    E = -9.0
    oa, oc = (0, 0, 1, 2), (0, 1, 2, 3)
    cfg = [(oa, 0), (oc, 0), (oc, 1)]
    res = []
    for g in grid_pair(R):
        V0, Vee, _, Ov = nn._matrices(cfg, E, g)
        v = -ZA / g.ra - ZB / g.rb
        orbs = {}
        for o in (oa, oc):
            _, ks = nn.config_k(o, E)
            orbs[o] = [nn.one.on_grid(g, ks[j], nn.coeffs(j, ks[j])) for j in sorted(set(o))]
        out = []
        for ci in (1, 2):
            sl1, d1, C1 = nn.csfs(oa); sl2, d2, C2 = nn.csfs(oc)
            tot = np.zeros(3)
            for x, da in enumerate(d1):
                soa = spin_orbitals(da, len(sl1))
                for y, dc in enumerate(d2):
                    soc = spin_orbitals(dc, len(sl2))
                    w = C1[x, 0] * C2[y, cfg[ci][1]]
                    if w == 0:
                        continue
                    tot += w * np.array(direct_det(g, [orbs[oa][s] for s, _ in soa], [p for _, p in soa],
                                                   [orbs[oc][s] for s, _ in soc], [p for _, p in soc], v))
            out.append(dict(lowdin=(float(Ov[0, ci]), float(V0[0, ci]), float(Vee[0, ci])),
                            direct=[float(t) for t in tot]))
        res.append(out)
    diffs = [max(abs(a - b) for a, b in zip(r["lowdin"], r["direct"])) for grid in res for r in grid]
    o = dict(occ_a=oa, occ_c=oc, rows=res, max_diff=float(max(diffs)))
    print("offdiag", o, flush=True)
    return o


def spin_check():
    nn = AveryMolecularSturmianN(R, nb=NB, ZA=ZA, ZB=ZB, n_el=4)
    cf = nn.configs(6)
    return dict(K6=len(cf), max_S2_resid=nn.max_s2_resid)


def ladder(n_orbs):
    nn = AveryMolecularSturmianN(R, nb=NB, ZA=ZA, ZB=ZB, n_el=4)
    gp = grid_pair(R)
    d = load().get("ladder", {})
    E0 = -9.0
    for n in n_orbs:
        prev = [d[k]["identity"]["E"] for k in d if int(k) < n]
        if prev:
            E0 = min(prev) - 0.002
        cfgs = nn.configs(n)
        row = dict(n_orb=n, K=len(cfgs))
        for form in ("identity", "faithful"):
            tracemalloc.start()
            t = time.time()
            r = nn.solve(cfgs, gp, E0, form=form)
            peak = tracemalloc.get_traced_memory()[1]
            tracemalloc.stop()
            r["sec"] = time.time() - t
            r["peak_MB_python"] = peak / 1e6
            r["E_total"] = r["E"] + VNN
            r["err_total_mHa"] = 1e3 * (r["E_total"] - E_EXACT_TOTAL)
            T = r.pop("T")
            r["betas"] = [float(x) for x in r["betas"]]
            if form == "identity":
                row["T_diag"] = [float(x) for x in np.diag(T)]
                row["T_first_row"] = [float(x) for x in T[0]]
            row[form] = r
            print(n, form, {k: v for k, v in r.items() if k not in ("hist", "betas")}, flush=True)
        row["max_S2_resid"] = nn.max_s2_resid
        cfg_list = [[list(o), c] for o, c in cfgs]
        row["cfgs"] = cfg_list
        d[str(n)] = row
        save("ladder", d)


def gridcheck():
    """Grid convergence at n_orb = 3: default pair (1201/2401, Lmax 24, neta 96) vs finer variants."""
    nn = AveryMolecularSturmianN(R, nb=NB, ZA=ZA, ZB=ZB, n_el=4)
    cfgs = nn.configs(3)
    E = load()["ladder"]["3"]["identity"]["E"]
    out = {}
    variants = {
        "default": (dict(nt=1201), dict(nt=2401)),
        "nt2401_4801": (dict(nt=2401), dict(nt=4801)),
        "Lmax36_neta128": (dict(nt=1201, Lmax=36, neta=128), dict(nt=2401, Lmax=36, neta=128)),
    }
    for name, (a, b) in variants.items():
        gp = (ProlateGrid(R, **a), ProlateGrid(R, **b))
        T0, Tp, bt = nn.secular(cfgs, E, gp)
        lam = float(np.linalg.eigvalsh(T0 + Tp)[-1])
        out[name] = dict(Eout=-0.5 * lam ** 2, norm1=float(np.abs(T0 + Tp).sum()))
        print(name, out[name], flush=True)
    return out


if __name__ == "__main__":
    st = sys.argv[1]
    if st == "controls":
        t = time.time()
        a = control_L2a()
        b = control_L2b()
        s = spin_check()
        od = control_offdiag()
        save("controls", dict(L2a=a, L2b=b, spin=s, offdiag_unregistered=od, sec=time.time() - t))
        print("spin", s)
    elif st == "ladder":
        ladder([int(x) for x in sys.argv[2:]])
    elif st == "gridcheck":
        save("gridcheck", gridcheck())
