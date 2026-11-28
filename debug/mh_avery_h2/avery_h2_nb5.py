"""Record docs/predictions/2026-11-27_avery_h2_L3_span.md: Avery-side ladder for H2 at R = 1.4, N_b = 5.

Usage: python avery_h2_nb5.py <n_orb> [<n_orb> ...]   (one JSON line per n_orb to debug/data/h2_nb5_avery_<n>.json)
Identity form via MolecularSturmianH2.solve (as the stored ladders); faithful form as faithful_metric.py:
||N^-1 T||_1 at the identity energy for every n_orb, the self-consistent faithful energy for n_orb <= 6.
"""
import json
import sys
import time

import numpy as np
from scipy.linalg import eig

from geovac.avery_molecular_sturmian import MolecularSturmianH2, grid_pair

R, NB, E_EXACT = 1.4, 5, -1.888761
mh, g = MolecularSturmianH2(R, NB), grid_pair(R)


def pencil(cfgs, E):
    p = np.sqrt(-2 * E)
    T0, Tp, betas = mh.secular(cfgs, E, g)
    N = T0 @ np.diag(betas) / p
    w = eig(T0 + Tp, N, right=False)
    w = np.real(w[np.isfinite(w) & (np.abs(np.imag(w)) < 1e-9)])
    return float(w.max()), float(np.abs(np.linalg.solve(N, T0 + Tp)).sum()), float(np.linalg.cond(N))


for n in [int(a) for a in sys.argv[1:]]:
    t0 = time.time()
    r = mh.solve(n, g, E_EXACT + 0.03)
    cfgs = mh.configs(n)
    E = float(r["E"])
    T0, Tp, _ = mh.secular(cfgs, E, g)
    conv = abs(-0.5 * float(np.linalg.eigvalsh(T0 + Tp)[-1]) ** 2 - E)
    _, nNT, condN = pencil(cfgs, E)
    rec = dict(setup="R1.4_nb5", n_orb=n, K=r["K"], E=E, norm1=r["norm1"], t0_off_ratio=r["t0_off_ratio"],
               sc_residual=conv, norm1_NinvT=nNT, condN=condN)
    if n <= 6:
        Ef = E
        for _ in range(30):
            Enew = -0.5 * pencil(cfgs, Ef)[0] ** 2
            done = abs(Enew - Ef) < 1e-8
            Ef = Enew
            if done:
                break
        rec["E_faithful"] = Ef
        rec["dE_mHa"] = 1e3 * (Ef - E)
    rec["sec"] = time.time() - t0
    json.dump(rec, open(f"debug/data/h2_nb5_avery_{n}.json", "w"), indent=1)
    print(json.dumps(rec), flush=True)
