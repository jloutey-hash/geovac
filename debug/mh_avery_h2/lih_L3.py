"""Record docs/predictions/2026-11-27_avery_lih_L3.md (committed 11a58143 before this ran).
Quantum cost of Avery's secular matrix (record L2) against the standard JW Hamiltonian on the same sigma space.

The functions now live in geovac/avery_lih_cost.py (promoted verbatim 2026-11-27 so the paper-backing test does not
import from debug/); this file is the run driver only.  See that module's docstring for the conventions.

usage: python lih_L3.py run      (k = 1.70 and 1.75; writes debug/data/lih_L3.json)
"""
import json
import sys
import time

sys.path.insert(0, r"C:\Users\jlout\Desktop\Project_Geometric")
from geovac.avery_lih_cost import (  # noqa: E402,F401
    CUT, N_ORBS, NB, R, VNN, ZA, ZB, avery_side as _avery_side, fermion_dict, fit, lam_count_route1, lam_route2,
    qubit_route1, qubit_route2, score, sector_lowest, standard_side, subspace_integrals)

ROOT = r"C:\Users\jlout\Desktop\Project_Geometric"
L2_JSON = ROOT + r"\debug\data\lih_L2.json"
DIAG_JSON = ROOT + r"\debug\data\lih_plateau_diag.json"
OUT = ROOT + r"\debug\data\lih_L3.json"


def avery_side():
    return _avery_side(json.load(open(L2_JSON))["ladder"])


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
