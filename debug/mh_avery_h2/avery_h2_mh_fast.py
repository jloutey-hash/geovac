"""Record MH, fast route. At fixed orbital scale k (eps = -k^2/2) the Sturmian problem is linear in beta:
beta W1 C = k S C, so the generalized eigenvalues mu_j(k) of (W1, S) give beta_j(k) = k / mu_j(k) directly.
A configuration (i, j) at total energy E needs k_i^2 + k_j^2 = -2E and beta_i(k_i) = beta_j(k_j): one root in
k_i."""
import sys, json, time
from functools import lru_cache
import numpy as np
from scipy.optimize import brentq
from scipy.special import eval_legendre
sys.path.insert(0, r"C:\Users\jlout\Desktop\Project_Geometric")
sys.path.insert(0, __import__("os").path.dirname(__import__("os").path.abspath(__file__)))
from geovac.sturmian_sigma_basis import build, radial, basis, CANON_TOL
from eri_grid import Grid

import os as _os
R = float(_os.environ.get("MH_R", "1.4"))
NB = int(_os.environ.get("MH_NB", "3"))
# near-exact H2 electronic energies (Kolos-Wolniewicz), for orientation only
E_EXACT = {1.4: -1.888761, 2.0: -1.638133}.get(R, float("nan"))
LAB = basis(NB)
M = len(LAB)


@lru_cache(maxsize=4096)
def _eig(k):
    S, W, _ = build(NB, k, R, Z=1.0)
    ev, V = np.linalg.eigh(S)
    keep = ev > CANON_TOL * ev[-1]
    X = V[:, keep] / np.sqrt(ev[keep])
    w, U = np.linalg.eigh(X.T @ (0.5 * (W + W.T)) @ X)
    order = np.argsort(w)[::-1]
    return w[order], (X @ U)[:, order]


def beta_of(j, k):
    return k / _eig(round(k, 13))[0][j]


def coeffs(j, k):
    return _eig(round(k, 13))[1][:, j]


def on_grid(g, k, C):
    def ang(l, c):
        return np.sqrt((2 * l + 1) / (4 * np.pi)) * eval_legendre(l, c)
    phi = np.zeros_like(g.X)
    for t, (n, l) in enumerate(LAB):
        phi += C[t] * radial(n, l, k, g.ra) * ang(l, g.ca)
        phi += C[M + t] * radial(n, l, k, g.rb) * ang(l, g.cb)
    return phi / np.sqrt(g.integrate(phi * phi))


def parity(C):
    a, b = C[:M], C[M:]
    s = np.array([(-1.0) ** l for (_, l) in LAB])
    return +1 if np.linalg.norm(b - s * a) < np.linalg.norm(b + s * a) else -1


def config_ks(cfg, E):
    """(beta, k_i, k_j) with k_i^2 + k_j^2 = -2E and beta_i(k_i) = beta_j(k_j)."""
    i, j = cfg
    P2 = -2 * E
    if i == j:
        k = np.sqrt(P2 / 2)
        return beta_of(i, k), k, k
    f = lambda ki: beta_of(i, ki) - beta_of(j, np.sqrt(P2 - ki * ki))
    xs = np.linspace(0.02, np.sqrt(P2) - 0.02, 80) * 1.0
    fs = [f(x) for x in xs]
    roots = [brentq(f, a, b, xtol=1e-13) for a, b, fa, fb in zip(xs[:-1], xs[1:], fs[:-1], fs[1:])
             if np.sign(fa) != np.sign(fb) and np.isfinite(fa) and np.isfinite(fb)]
    if not roots:
        raise RuntimeError(f"no beta match {cfg} E={E}")
    ki = roots[0] if len(roots) == 1 else min(roots, key=lambda r: beta_of(i, r))
    return beta_of(i, ki), ki, np.sqrt(P2 - ki * ki)


def configs(m):
    par = [parity(coeffs(j, 1.0)) for j in range(m)]
    return [(i, j) for i in range(m) for j in range(i, m) if par[i] == par[j]], par


def matrices(cfgs, E, g):
    v = -1.0 / g.ra - 1.0 / g.rb
    info = [config_ks(c, E) for c in cfgs]
    orbs = [(on_grid(g, ki, coeffs(i, ki)), on_grid(g, kj, coeffs(j, kj)))
            for (i, j), (b, ki, kj) in zip(cfgs, info)]
    K = len(cfgs)
    ov = lambda f, h: g.integrate(f * h)
    vv = lambda f, h: g.integrate(f * v * h)
    Vee = np.zeros((K, K)); V0 = np.zeros((K, K))
    for a in range(K):
        A1, A2 = orbs[a]
        na = 1.0 / np.sqrt(2 * (1 + (cfgs[a][0] == cfgs[a][1])))
        for c in range(a, K):
            C1, C2 = orbs[c]
            nc = 1.0 / np.sqrt(2 * (1 + (cfgs[c][0] == cfgs[c][1])))
            v0 = ve = 0.0
            for (x1, x2, y1, y2) in ((A1, A2, C1, C2), (A1, A2, C2, C1), (A2, A1, C1, C2), (A2, A1, C2, C1)):
                o1, o2 = ov(x1, y1), ov(x2, y2)
                v0 += vv(x1, y1) * o2 + o1 * vv(x2, y2)
                ve += g.eri(x1 * y1, x2 * y2)
            V0[a, c] = V0[c, a] = na * nc * v0
            Vee[a, c] = Vee[c, a] = na * nc * ve
    return V0, Vee, np.array([b for b, _, _ in info])


def build_T(cfgs, E, grids):
    p = np.sqrt(-2 * E)
    V0c, Vec, betas = matrices(cfgs, E, grids[0])
    V0f, Vef, _ = matrices(cfgs, E, grids[1])
    Vee = (4 * Vef - Vec) / 3
    V0 = (4 * V0f - V0c) / 3
    sc = np.sqrt((2 * E / betas) / np.diag(V0))
    D = np.diag(sc)
    return -(D @ V0 @ D) / p, -(D @ Vee @ D) / p, betas


def solve(m, grids, E0=None, tol=1e-8, itmax=30):
    E0 = E_EXACT + 0.03 if E0 is None else E0
    cfgs, par = configs(m)
    E = E0
    hist = []
    for it in range(itmax):
        T0, Tp, betas = build_T(cfgs, E, grids)
        p_out = np.linalg.eigvalsh(T0 + Tp)[-1]
        E_new = -0.5 * p_out ** 2
        hist.append(E_new)
        if abs(E_new - E) < tol:
            E = E_new
            break
        E = E_new
    T0, Tp, betas = build_T(cfgs, E, grids)
    T = T0 + Tp
    d = np.abs(np.diag(T0))
    off = np.abs(T0 - np.diag(np.diag(T0)))
    return dict(m=m, K=len(cfgs), E=float(E), err=float(E - E_EXACT), iters=it + 1,
                norm1=float(np.abs(T).sum()), norm1_T0=float(np.abs(T0).sum()), norm1_Tp=float(np.abs(Tp).sum()),
                t0_off_ratio=float(off.max() / d.min()) if len(cfgs) > 1 else 0.0,
                parity=par, cfgs=cfgs, betas=[float(b) for b in betas], hist=[float(h) for h in hist],
                T=T.tolist())


if __name__ == "__main__":
    grids = (Grid(R, nt=1201), Grid(R, nt=2401))
    ms = [int(a) for a in sys.argv[1:]] or [2]
    out = __import__("os").path.join(__import__("os").path.dirname(__import__("os").path.abspath(__file__)), "..", "data", _os.environ.get("MH_OUT", "mh_avery_h2_ladder.jsonl"))
    for m in ms:
        t0 = time.time()
        r = solve(m, grids)
        r["sec"] = time.time() - t0
        with open(out, "a") as fh:
            fh.write(json.dumps(r) + "\n")
        print(json.dumps({k: v for k, v in r.items() if k not in ("cfgs", "betas", "T", "hist")}), flush=True)
