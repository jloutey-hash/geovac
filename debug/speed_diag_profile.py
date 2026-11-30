"""Speed diagnostic: where does a chemistry energy calculation spend its time?

Usage:  python debug/speed_diag_profile.py <route>      (one route, cProfile'd)
        python debug/speed_diag_profile.py --all        (each route in a subprocess, 600 s cap)

Writes debug/data/speed_diag/<route>.json: wall seconds, the result, and the top
functions by own time and by cumulative time.  Diagnostic only; builds nothing.
"""
from __future__ import annotations

import cProfile
import io
import json
import os
import pstats
import subprocess
import sys
import time
from pathlib import Path
from typing import Callable, Dict

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
OUT = ROOT / "debug" / "data" / "speed_diag"


# --------------------------------------------------------------------- routes
def _h2_r12(j_max: int, l_max: int, use_mpf: bool) -> Dict:
    from geovac import prolate_r12_mpf as engine
    from geovac.prolate_r12_h2 import build_basis, solve_canonical, NUC, E_EXACT
    basis = build_basis(j_max, l_max, p_set=(0, 1))
    t0 = time.perf_counter()
    if use_mpf:
        S, H = engine.assemble_mixed(basis, 1.4011, 1.0, mpf_out=True)
        t1 = time.perf_counter()
        e = engine.solve_canonical_mpf(S, H)[0]
    else:
        S, H = engine.assemble_mixed(basis, 1.4011, 1.0)
        t1 = time.perf_counter()
        e = solve_canonical(S, H)[0]
    t2 = time.perf_counter()
    return {"n_basis": len(basis), "err_mHa": (E_EXACT - (e + NUC)) * 1e3,
            "phase_assemble_s": t1 - t0, "phase_solve_s": t2 - t1}


def _he_2d(l_max: int) -> Dict:
    from geovac.level3_variational import solve_he_variational_2d
    r = solve_he_variational_2d(l_max=l_max)
    return {"l_max": l_max, "E": float(r["energies"][0]), "error_pct": float(r["error_pct"]),
            "dim_total": int(r["dim_total"])}


def _he_precision() -> Dict:
    from geovac.level3_variational import solve_he_precision
    r = solve_he_precision()
    return {k: (float(v) if isinstance(v, (int, float)) else str(v)[:80]) for k, v in r.items()}


def _water_m19(method: str) -> Dict:
    sys.path.insert(0, str(ROOT / "tests"))
    import test_paper58_polyatomic_scope as T
    from geovac import noci_engine as GE
    sh = {}
    for kind, (l, n_r) in (("1s", (0, 1)), ("2s", (0, 2)), ("2p", (1, 2)),
                           ("3s", (0, 3)), ("3p", (1, 3))):
        a, d, _ = GE.fit_sto_shape(l, n_r, n_gauss=T.N_GAUSS)
        sh[kind] = (a, d)
    t0 = time.perf_counter()
    e, m = T.total("H2O", T.L3["H2O"], 1.8545, 106.27, sh, method)
    return {"M": m, "E": float(e), "phase_point_s": time.perf_counter() - t0}


def _composed(name: str) -> Dict:
    from geovac.ecosystem_export import hamiltonian
    h = hamiltonian(name)
    return {"name": name, "n_qubits": getattr(h, "n_qubits", None),
            "n_terms": getattr(h, "n_terms", None)}


def _balanced_lih(max_n: int) -> Dict:
    from geovac.molecular_spec import lih_spec
    from geovac.balanced_coupled import build_balanced_hamiltonian
    r = build_balanced_hamiltonian(lih_spec(max_n=max_n), R=3.015, verbose=False)
    return {"max_n": max_n, "Q": r.get("Q"), "N_pauli": r.get("N_pauli"),
            "keys": sorted(r.keys())[:14]}


def _noci_nah() -> Dict:
    sys.path.insert(0, str(ROOT / "tests"))
    import test_paper58_nah_ladder as T
    from geovac import noci_engine as E
    sh = T._shapes()
    t0 = time.perf_counter()
    out = T._nah_integrals(3.5, sh)
    t1 = time.perf_counter()
    s, h, g = out[0], out[1], out[2]
    x = E.lowdin_orbitals(s)
    ht, gt = E.transform_integrals(x, h, g)
    e = float(E.fci_ground(ht, gt, 12))
    t2 = time.perf_counter()
    return {"M": int(s.shape[0]), "E_fci_elec": e,
            "phase_integrals_s": t1 - t0, "phase_fci_s": t2 - t1}


def _qfd_h2(dps: int) -> Dict:
    from geovac import qfd_assemble as A
    import sympy as sp
    orbs = [("A", 1, 1), ("B", 1, 1)]
    R = sp.Rational(7, 5)
    t0 = time.perf_counter()
    S, h = A.build_S_h(orbs, 1, 1, R)
    g, _canon = A.build_g(orbs, R, tau_max=2)
    t1 = time.perf_counter()
    e = A.total_energy(S, h, g, orbs, 2, 1, 1, R, dps)
    t2 = time.perf_counter()
    return {"dps": dps, "E": str(e)[:24], "phase_symbolic_s": t1 - t0,
            "phase_evaluate_s": t2 - t1}


ROUTES: Dict[str, Callable[[], Dict]] = {
    "h2_r12_j2l0_n18": lambda: _h2_r12(2, 0, False),
    "h2_r12_j2l2_n90": lambda: _h2_r12(2, 2, False),
    "h2_r12_j3l2_n160_mpf": lambda: _h2_r12(3, 2, True),
    "he_2d_l0": lambda: _he_2d(0),
    "he_2d_l2": lambda: _he_2d(2),
    "he_2d_l4": lambda: _he_2d(4),
    "he_precision": _he_precision,
    "water_M19_rhf_point": lambda: _water_m19("rhf"),
    "composed_LiH": lambda: _composed("LiH"),
    "composed_H2O": lambda: _composed("H2O"),
    "balanced_LiH_n2": lambda: _balanced_lih(2),
    "balanced_LiH_n3": lambda: _balanced_lih(3),
    "noci_NaH_M7": _noci_nah,
    "qfd_H2_dps30": lambda: _qfd_h2(30),
    "qfd_H2_dps60": lambda: _qfd_h2(60),
}


def _top(stats: pstats.Stats, key: str, n: int = 12):
    stats.sort_stats(key)
    rows = []
    for func in stats.fcn_list[:n]:
        cc, nc, tt, ct, _ = stats.stats[func]
        fn = func[0].replace("\\", "/")
        short = fn.split("Project_Geometric/")[-1].split("site-packages/")[-1]
        rows.append({"where": f"{short}:{func[1]}:{func[2]}", "calls": nc,
                     "own_s": round(tt, 3), "cum_s": round(ct, 3)})
    return rows


def run_one(route: str) -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    t_imp = time.perf_counter()
    pr = cProfile.Profile()
    t0 = time.perf_counter()
    pr.enable()
    try:
        result = ROUTES[route]()
        err = None
    except Exception as ex:  # diagnostic: record, do not hide
        result, err = None, f"{type(ex).__name__}: {ex}"
    pr.disable()
    wall = time.perf_counter() - t0
    st = pstats.Stats(pr, stream=io.StringIO())
    rec = {"route": route, "wall_s": round(wall, 3), "result": result, "error": err,
           "top_own": _top(st, "tottime"), "top_cum": _top(st, "cumulative", 18)}
    (OUT / f"{route}.json").write_text(json.dumps(rec, indent=1, default=str))
    print(route, "wall", round(wall, 2), "err", err, "result", result)


def run_all(cap: int = 600) -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    for route in ROUTES:
        t0 = time.perf_counter()
        try:
            p = subprocess.run([sys.executable, __file__, route], capture_output=True,
                               text=True, timeout=cap)
            line = (p.stdout.strip().splitlines() or [p.stderr.strip()[-300:]])[-1]
        except subprocess.TimeoutExpired:
            line = f"{route} TIMEOUT > {cap}s"
            (OUT / f"{route}.json").write_text(json.dumps(
                {"route": route, "wall_s": None, "error": f"timeout {cap}s"}))
        print(f"[{time.perf_counter() - t0:7.1f}s] {line}", flush=True)


if __name__ == "__main__":
    if len(sys.argv) > 1 and sys.argv[1] == "--all":
        run_all()
    else:
        run_one(sys.argv[1])
