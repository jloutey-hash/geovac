"""Record docs/predictions/2026-11-26_avery_lih_L1.md (committed 56d37cc3 before this ran).
LiH heteronuclear one-electron molecular Sturmian weights: finite basis vs Paper 8's exact prolate solver."""
import json
import sys
import time

import numpy as np

sys.path.insert(0, r"C:\Users\jlout\Desktop\Project_Geometric")
from geovac.avery_molecular_sturmian import MolecularSturmianH2
from geovac.molecular_sturmian import compute_molecular_sturmian_betas as prolate
from geovac.sturmian_sigma_basis import build

OUT = r"C:\Users\jlout\Desktop\Project_Geometric\debug\data\lih_L1.json"
res = {}

# L1a: ZA = ZB = 1 vs the homonuclear call, H2 R = 1.4
S1, W1, _ = build(3, 1.0, 1.4, Z=1.0)
S2, W2, _ = build(3, 1.0, 1.4, ZA=1.0, ZB=1.0)
res["L1a_max_diff_S"] = float(np.abs(S1 - S2).max())
res["L1a_max_diff_W"] = float(np.abs(W1 - W2).max())
h = MolecularSturmianH2(1.4, 3)
res["L1a_h2_betas"] = [h.beta_of(j, 1.0) for j in range(3)]
print("L1a", res["L1a_max_diff_S"], res["L1a_max_diff_W"], res["L1a_h2_betas"], flush=True)

R = 3.015
for k in (3.168, 1.0):
    key = f"k={k}"
    res[key] = {"finite": {}, "prolate": {}}
    for nb in (3, 4, 5):
        m = MolecularSturmianH2(R, nb, ZA=3.0, ZB=1.0)
        res[key]["finite"][nb] = [m.beta_of(j, k) for j in range(4)]
        print(key, "finite nb", nb, [round(b, 6) for b in res[key]["finite"][nb]], flush=True)
    for xm in (8.0, 20.0, 30.0):
        for ng in (4800, 9600, 19200):
            t = time.time()
            ex = prolate(3.0, 1.0, R, k, nmax=3, n_grid_radial=ng, xi_min_offset=1e-7, xi_max=xm)
            sig = sorted(e for n, mm, a, b, e in ex if mm == 0)
            res[key]["prolate"][f"xi{xm}_ng{ng}"] = sig
            print(key, "prolate xi_max", xm, "grid", ng, [round(b, 6) for b in sig[:4]], f"{time.time()-t:.0f}s", flush=True)
    pi = sorted(e for n, mm, a, b, e in prolate(3.0, 1.0, R, k, nmax=3, n_grid_radial=19200, xi_min_offset=1e-7,
                                                xi_max=20.0) if mm == 1)
    res[key]["prolate_pi"] = pi
    print(key, "prolate pi", [round(b, 6) for b in pi[:2]], flush=True)
json.dump(res, open(OUT, "w"), indent=1)
print("done")
