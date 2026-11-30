"""Paper 12 explicit-r12 H2: does the p <= 1 route plateau past n = 416?

Reproduces the registry's record rung (3,4) n = 416 (0.0535 mHa above exact,
all vectors kept) on the v6.26.10 fast path, then runs (3,5) n = 576 and
(4,4) n = 650.  Writes debug/data/h2_r12_plateau_check.json.
"""
from __future__ import annotations

import json
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from geovac import prolate_r12_mpf as engine  # noqa: E402
from geovac.prolate_r12_h2 import build_basis, NUC, E_EXACT  # noqa: E402

R, ALPHA = 1.4011, 1.0
OUT = ROOT / "debug" / "data" / "h2_r12_plateau_check.json"


def rung(j_max: int, l_max: int) -> dict:
    basis = build_basis(j_max, l_max, p_set=(0, 1))
    t0 = time.perf_counter()
    S, H = engine.assemble_mixed(basis, R, ALPHA, mpf_out=True)
    t1 = time.perf_counter()
    e, tol, kept = engine.solve_canonical_mpf(S, H)
    t2 = time.perf_counter()
    return {"j_max": j_max, "l_max": l_max, "n": len(basis),
            "E_tot": e + NUC, "err_mHa": (E_EXACT - (e + NUC)) * 1e3,
            "tol": tol, "kept": kept,
            "assemble_s": round(t1 - t0, 1), "solve_s": round(t2 - t1, 1)}


if __name__ == "__main__":
    rows = []
    for jl in ((3, 4), (3, 5), (4, 4)):
        r = rung(*jl)
        rows.append(r)
        print(r, flush=True)
        OUT.write_text(json.dumps({"R": R, "alpha": ALPHA, "E_exact": E_EXACT,
                                   "rows": rows}, indent=1))
