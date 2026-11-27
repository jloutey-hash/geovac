#!/usr/bin/env python
"""Re-measure Paper 8's BU-2 Sturmian qubit 1-norms after the v6.20.0 R^k fix.

Protocol = debug/qa/remeasure_paper8_bu2.py (the v5.2.4 source of Paper 8's
26.3 / 242 Ha): SturmianCI(Z=2, N=2, max_n), solve(k=1.812) at BOTH n_max,
Loewdin h1_ortho / eri_4d_ortho, same JW construction; standard side =
build_geovac_he(max_n) (physical h1). 1-norm reported identity-excluded (the
Paper 8 convention) and identity-included.

Also: the original BU-2 protocol (debug/track_bu/bu2_sturmian_qubit.py,
k = 1.812 / 2.180, pauli_1norm = identity INCLUDED) -- source of the ledger's
2.8-4.5x (measured then against the retired pair-diagonal / hop standard).
And k re-optimized under each module.

Old integrals: git show v6.19.3:geovac/sturmian_solver.py (scratch copy).
Output: debug/data/remeasure_p8_bu2_rk_fix.json
"""
from __future__ import annotations

import importlib.util
import json
import sys
import warnings
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "debug" / "qa"))

from remeasure_paper8_bu2 import build_jw_from_integrals  # noqa: E402
from geovac.vqe_benchmark import build_geovac_he  # noqa: E402
import geovac.sturmian_solver as new_mod  # noqa: E402

spec = importlib.util.spec_from_file_location(
    "sturmian_solver_prefix",
    str(Path(__file__).resolve().parent / "sturmian_solver_prefix.py"))
old_mod = importlib.util.module_from_spec(spec)
spec.loader.exec_module(old_mod)


def norms(op):
    ex = sum(abs(complex(c)) for t, c in op.terms.items() if t)
    inc = sum(abs(complex(c)) for t, c in op.terms.items())
    return len(op.terms), ex, inc


def sturm(mod, n, k):
    sci = mod.SturmianCI(Z=2, n_electrons=2, max_n=n)
    res = sci.solve(k=k)
    op = build_jw_from_integrals(res["h1_ortho"], res["eri_4d_ortho"],
                                 res["h1_ortho"].shape[0])
    nt, ex, inc = norms(op)
    return {"k": float(k), "energy": float(res["energy"]), "pauli_incl_id": nt,
            "lambda_excl_id": ex, "lambda_incl_id": inc}


def main() -> int:
    warnings.simplefilter("ignore")
    out = {"standard": {}, "old": {}, "new": {}}
    for n in (2, 3):
        _, of_op, nq, e = build_geovac_he(max_n=n)
        nt, ex, inc = norms(of_op)
        out["standard"][n] = {"Q": nq, "energy": e, "pauli_incl_id": nt,
                              "lambda_excl_id": ex, "lambda_incl_id": inc}
        print("standard", n, out["standard"][n], flush=True)
        for tag, mod in (("old", old_mod), ("new", new_mod)):
            rows = {}
            rows["k1.812"] = sturm(mod, n, 1.812)
            if n == 3:
                rows["k2.180"] = sturm(mod, n, 2.180)
            kopt = mod.SturmianCI(Z=2, n_electrons=2, max_n=n).optimize_k()["k"]
            rows["kopt"] = sturm(mod, n, kopt)
            out[tag][n] = rows
            for key, r in rows.items():
                print(tag, n, key, r, flush=True)
    path = ROOT / "debug" / "data" / "remeasure_p8_bu2_rk_fix.json"
    path.write_text(json.dumps(out, indent=1, default=str))
    print("wrote", path)
    return 0


if __name__ == "__main__":
    sys.exit(main())
