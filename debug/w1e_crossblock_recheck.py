"""Recheck of the ledger negative "W1e closure via off-diagonal cross-block h1
WITHOUT orthogonalization (SO(4)-breaking diagnostic, 2026-06-07)" at a
converged quadrature grid.

Headline number of that row: balanced LiH with cross_block_h1=True gives a
monotone PES on R in {2.5, 3.015, 3.5, 4.0, 5.0} with E(2.5) - E(5.0) =
-1.1056 Ha ("16x over-binding" vs the 0.067 Ha continuous reference), from
debug/archive/chemistry_qc_arc/lih_kwarg_sweep_driver.py.

Here: same panel, current code, cross_block_h1 quadrature grid swept from
the default (80 x 100, box 20) up to 800 x 1600.

Usage: python debug/w1e_crossblock_recheck.py
"""
from __future__ import annotations

import json
import sys
import time
from pathlib import Path
from typing import Any, Dict, List, Tuple

import numpy as np

try:
    sys.stdout.reconfigure(encoding='utf-8')
except Exception:
    pass

from geovac.molecular_spec import lih_spec
from geovac.balanced_coupled import build_balanced_hamiltonian
from geovac.coupled_composition import coupled_fci_energy

R_PANEL: Tuple[float, ...] = (2.5, 3.015, 3.5, 4.0, 5.0)
CONTINUOUS_D_E = 0.0671  # reference used by the 2026-06-07 sweep
GRIDS: List[Tuple[int, int]] = [(80, 100), (200, 400), (400, 800), (800, 1600)]
ORIG = {'E': [-17.154207, -16.719748, -16.506058, -16.339700, -16.048597],
        'D_e': -1.1056, 'baseline_E': [-15.174163, -15.209580, -15.207482,
                                       -15.175325, -15.051738]}

OUT = Path(__file__).resolve().parent / 'data' / 'w1e_crossblock_recheck.json'


def run(R: float, grid: Tuple[int, int] | None) -> Dict[str, Any]:
    spec = lih_spec(R=R)
    kw: Dict[str, Any] = {}
    if grid is not None:
        kw = dict(cross_block_h1=True, cross_block_h1_n_rho=grid[0],
                  cross_block_h1_n_z=grid[1])
    t0 = time.time()
    res = build_balanced_hamiltonian(spec, nuclei=None, R=R, verbose=False, **kw)
    E = float(coupled_fci_energy(res, n_electrons=4, verbose=False)['E_coupled'])
    out: Dict[str, Any] = {'R': R, 'E': E, 't_s': time.time() - t0}
    if grid is not None:
        h1 = res.get('h1_cross_block') if isinstance(res, dict) else None
        info = res.get('cross_block_h1_info', {}) if isinstance(res, dict) else {}
        out['cb_info'] = {k: v for k, v in info.items()
                          if isinstance(v, (int, float, bool))}
        if h1 is not None:
            out['h1_cb'] = np.asarray(h1).tolist()
    return out


def summarize(Es: List[float]) -> Dict[str, Any]:
    E = np.array(Es)
    i = int(np.argmin(E))
    return {'R_min': R_PANEL[i], 'E_min': float(E[i]),
            'D_e_panel': float(E[i] - E[-1]),
            'interior_min': i not in (0, len(E) - 1),
            'ratio_to_ref': float(abs(E[i] - E[-1]) / CONTINUOUS_D_E)}


def main() -> None:
    payload: Dict[str, Any] = {'R_panel': list(R_PANEL), 'original_2026_06_07': ORIG,
                               'runs': {}}
    base = [run(R, None) for R in R_PANEL]
    payload['runs']['baseline'] = {'points': base,
                                   'summary': summarize([p['E'] for p in base])}
    print('baseline', [round(p['E'], 6) for p in base], payload['runs']['baseline']['summary'], flush=True)
    for g in GRIDS:
        pts = [run(R, g) for R in R_PANEL]
        key = f'cb_{g[0]}x{g[1]}'
        payload['runs'][key] = {'grid': list(g), 'points': pts,
                                'summary': summarize([p['E'] for p in pts])}
        print(key, [round(p['E'], 6) for p in pts], payload['runs'][key]['summary'],
              f"t={sum(p['t_s'] for p in pts):.0f}s", flush=True)
        with open(OUT, 'w') as f:
            json.dump(payload, f, indent=1)
    # element-level convergence vs finest grid
    fine = payload['runs'][f'cb_{GRIDS[-1][0]}x{GRIDS[-1][1]}']['points']
    conv = {}
    for g in GRIDS[:-1]:
        key = f'cb_{g[0]}x{g[1]}'
        diffs = []
        for p, q in zip(payload['runs'][key]['points'], fine):
            if 'h1_cb' in p and 'h1_cb' in q:
                diffs.append(float(np.max(np.abs(np.array(p['h1_cb']) - np.array(q['h1_cb'])))))
        conv[key] = {'max_abs_h1cb_diff_vs_finest': diffs,
                     'max_abs_E_diff_vs_finest': float(np.max(np.abs(
                         np.array([p['E'] for p in payload['runs'][key]['points']])
                         - np.array([q['E'] for q in fine]))))}
    payload['convergence'] = conv
    print(json.dumps(conv, indent=1))
    with open(OUT, 'w') as f:
        json.dump(payload, f, indent=1)


if __name__ == '__main__':
    main()
