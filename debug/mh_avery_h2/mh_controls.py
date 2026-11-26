"""Record MH controls: (1) finer-grid second route at m = 5, 7; (2) parity-broken Sigma_u control at m = 4;
(3) 1% perturbation of one T' entry at m = 6."""
import sys, json
import numpy as np
sys.path.insert(0, __import__("os").path.dirname(__import__("os").path.abspath(__file__)))
import avery_h2_mh_fast as mh
from eri_grid import Grid

which = sys.argv[1]
if which == "fine":
    grids = (Grid(mh.R, nt=2401), Grid(mh.R, nt=4801))
    for m in (5, 7):
        r = mh.solve(m, grids)
        print(json.dumps({"route": "fine 2401/4801", "m": m, "K": r["K"], "E": r["E"], "norm1": r["norm1"],
                          "t0_off_ratio": r["t0_off_ratio"]}), flush=True)
elif which == "parity":
    grids = (Grid(mh.R, nt=1201), Grid(mh.R, nt=2401))
    m = 4
    par = [mh.parity(mh.coeffs(j, 1.0)) for j in range(m)]
    cfg_u = [(i, j) for i in range(m) for j in range(i + 1, m) if par[i] != par[j]]
    orig = mh.configs
    mh.configs = lambda mm: (cfg_u, par)
    r = mh.solve(m, grids)
    mh.configs = orig
    print(json.dumps({"route": "Sigma_u (g x u pairs)", "m": m, "K": r["K"], "E": r["E"]}), flush=True)
elif which == "perturb":
    grids = (Grid(mh.R, nt=1201), Grid(mh.R, nt=2401))
    m = 6
    cfgs, par = mh.configs(m)
    E = -1.8671941312215583
    T0, Tp, _ = mh.build_T(cfgs, E, grids)
    base = np.linalg.eigvalsh(T0 + Tp)[-1]
    Tp2 = Tp.copy(); Tp2[0, 1] *= 1.01; Tp2[1, 0] *= 1.01
    pert = np.linalg.eigvalsh(T0 + Tp2)[-1]
    print(json.dumps({"route": "1% on T'[0,1]", "p_base": base, "p_pert": pert, "dE_mHa": 1e3 * 0.5 * (base**2 - pert**2)}))
