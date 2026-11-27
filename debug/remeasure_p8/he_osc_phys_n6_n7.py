"""Paper 34 owed point: He 2^1P->1^1S oscillator strength on the PHYSICAL
Hamiltonian at n_max = 5 (control, expect f=0.2524), 6, 7.

Same driver and switch as debug/he_spectrum_phys_remeasure.py
(calc_track_he_oscillator_v1.compute_oscillator_strength, k=Z=2, hop off by
patching _build_graph_h1). Results appended per n_max to
debug/data/he_osc_phys_n6_n7.json.  Usage: python ... [n ...]
"""
from __future__ import annotations

import os
for _v in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS",
           "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"

import json
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "debug"))

import geovac.casimir_ci as cc  # noqa: E402
import calc_track_he_oscillator_v1 as osc  # noqa: E402

_ORIG = cc._build_graph_h1


def _phys(Z, n_max, include_hop=True):  # noqa: ANN001
    return _ORIG(Z, n_max, include_hop=False)


cc._build_graph_h1 = _phys
osc._build_graph_h1 = _phys

E_DRAKE_1S = -2.903724377
E_DRAKE_2P = -2.123843086
OMEGA_DRAKE = E_DRAKE_2P - E_DRAKE_1S

OUT = ROOT / "debug" / "data" / "he_osc_phys_n6_n7.json"


def main() -> None:
    ns = [int(a) for a in sys.argv[1:]] or [5, 6, 7]
    rows = json.loads(OUT.read_text()) if OUT.exists() else []
    for n in ns:
        t0 = time.time()
        r = osc.compute_oscillator_strength(n_max=n, Z=2, k_orb=2.0)
        row = {k: float(r[k]) for k in ("n_max", "n_configs_2P", "E_1S_Ha",
                                        "E_2P_Ha", "omega_Ha",
                                        "dipole_squared_au", "f_length")}
        row["f_err_pct"] = (row["f_length"] - osc.F_DRAKE_2P_1S) / osc.F_DRAKE_2P_1S * 100
        row["omega_err_pct"] = (row["omega_Ha"] - OMEGA_DRAKE) / OMEGA_DRAKE * 100
        row["seconds"] = time.time() - t0
        rows.append(row)
        OUT.write_text(json.dumps(rows, indent=1))
        print(row, flush=True)


if __name__ == "__main__":
    main()
