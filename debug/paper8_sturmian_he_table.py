"""Recompute Paper 8 tab:sturmian_he after the 2026-11-26 R^k fix in geovac/sturmian_solver.py.

Protocol reconstructed from Paper 8 sec. "Multi-Electron Sturmian CI" (no original driver survives): Standard FCI
at its optimised Z_eff (StandardFCI.optimize_zeff), Coulomb Sturmian CI at its optimised common k
(SturmianCI.optimize_k), generalized Sturmian CI self-consistent from a trial energy (GeneralizedSturmianCI.solve).
Runs the corrected integrals and, for comparison, the pre-fix integrals (doubled diagonal point, 500-point grid).
"""
import json
import sys

import numpy as np

sys.path.insert(0, r"C:\Users\jlout\Desktop\Project_Geometric")
import geovac.sturmian_solver as ss

E_EXACT = -2.9037


def rk_prefix(n1, l1, Z1, n2, l2, Z2, n3, l3, Z3, n4, l4, Z4, k):
    """The pre-2026-11-26 _slater_rk_fast, verbatim in effect (doubled diagonal point, 500 points)."""
    r_max = max(n1 / Z1, n3 / Z3, n2 / Z2, n4 / Z4) * 50.0
    r = np.linspace(1e-12, r_max, 500)
    dr = r[1] - r[0]
    f1 = ss.hydrogenic_radial(r, n1, l1, Z1) * ss.hydrogenic_radial(r, n3, l3, Z3) * r ** 2
    f2 = ss.hydrogenic_radial(r, n2, l2, Z2) * ss.hydrogenic_radial(r, n4, l4, Z4) * r ** 2
    lo = np.cumsum(f2 * r ** k) * dr
    hi = np.cumsum((f2 / r ** (k + 1))[::-1])[::-1] * dr
    yk = lo / r ** (k + 1) + hi * r ** k
    yk[0] = 0.0
    return float(np.sum(f1 * yk) * dr)


def energy(res):
    if isinstance(res, dict):
        for key in ("energy", "E", "E_total", "ground_state_energy"):
            if key in res:
                return float(res[key])
        raise KeyError(list(res))
    return float(res)


def run(tag):
    out = []
    for n_max in (2, 3):
        std = ss.StandardFCI(Z=2, n_electrons=2, max_n=n_max).optimize_zeff()
        cs = ss.SturmianCI(Z=2, n_electrons=2, max_n=n_max).optimize_k()
        gs = ss.GeneralizedSturmianCI(Z=2, n_electrons=2, max_n=n_max).solve(E_trial=-2.85)
        row = dict(integrals=tag, n_max=n_max, standard=energy(std), coulomb_sturmian=energy(cs),
                   generalized=energy(gs))
        print(json.dumps(row), flush=True)
        out.append(row)
    return out


rows = run("corrected")
orig_fast, orig_slow = ss._slater_rk_fast, ss._slater_rk
ss._slater_rk_fast = rk_prefix
ss._slater_rk = rk_prefix
rows += run("pre-fix")
ss._slater_rk_fast, ss._slater_rk = orig_fast, orig_slow
json.dump(rows, open(r"C:\Users\jlout\Desktop\Project_Geometric\debug\data\paper8_sturmian_he_table.json", "w"), indent=1)
