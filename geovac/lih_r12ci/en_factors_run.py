r"""Driver: analytic e-n extension of the CI-relaxed LiH eigenproblem (geovac/lih_r12ci/en_factors.py).

PROMOTED 2026-11-27 so that tests/test_lih_en_factors.py -- the backing of Paper 19's LiH e-n
(core-switched) extension energies -- no longer runs or imports anything from debug/:
  * ``main``             verbatim from debug/en_factors_run.py (since moved to debug/archive/misc/);
  * ``switch_reference`` verbatim from debug/en_factors_stage0_lm.py (which stays in debug/: its VMC
                         harness, pair_geminal_step3_lm, is not needed by the tests).
Only type hints were added, the thread pinning moved under ``__main__`` (it must not leak into an
importing process), and the debug/ sys.path insertions were dropped.  The switch-reference cache is
the same file the debug/ original read and wrote (``en_switch_ref.npz`` in the stack's data directory,
geovac.prolate_allelectron._paths.DEBUG_DATA), rebuilt from the M=16 pi reference when absent.

Phase 1: {chi_I} U {(F-Fbar) psi} U {W1 psi, W2 psi}, W_k from the parameter-free core switch.
--switch both (option b, PI 2026-10-09): + {A1 psi, A2 psi} from the amplitude switch a = phi_c/phi_c(Li)
(columns [W1, W2, A1, A2]; sub-ansatz A_W12 = the density-only phase 1, A_W12_A12 = all four).
Frozen 2x2 pieces from the golden oracle (as geovac.lih_r12ci.ci_relaxed_run).

Usage:  python -m geovac.lih_r12ci.en_factors_run 1e-2 [--switch dens|frac|amp|both] [--wone] [--phase2]
        [--save OUT.npz]
  --wone : identity mode, w == 1 (lap w == 0): W1 psi = 4 psi, W2 psi = 6 psi -> every new column must
           collapse onto the reference column (S_I = 4 d, H_I = 4 H_CI d, ...).
"""
from __future__ import annotations

import argparse
import json
import os
import sys
import time
from typing import Optional, Sequence, Tuple

import numpy as np

from geovac.prolate_allelectron._paths import DEBUG_DATA as DATA

_THREAD_VARS = ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS", "NUMEXPR_NUM_THREADS",
                "VECLIB_MAXIMUM_THREADS")

SWREF = os.path.join(DATA, "en_switch_ref.npz")


def switch_reference() -> Tuple[np.ndarray, np.ndarray, np.ndarray, float]:
    """T_no, occ, m_no of the M=16 pi reference (full-CI NOs, occupation-ordered); cached."""
    if not os.path.exists(SWREF):
        from geovac.lih_r12ci import pi_m16 as PM
        ref = PM.build_primitives(PM.CFG, PM.PRIM_CACHE_PI, verbose=False)
        _refm, info = PM.build_ref_from_prims(ref, "M=16 pi natural-orbital", cfg_tag='pi', trunc=1e-3,
                                              verbose=False)
        np.savez(SWREF, T_no=info['T_no'], occ=info['occ'], m_no=info['m_no'], R=info['R'])
    z = np.load(SWREF)
    return z['T_no'], z['occ'], z['m_no'], float(z['R'])


def main(argv: Optional[Sequence[str]] = None) -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("trunc", type=float)
    ap.add_argument("--switch", default="dens", choices=["dens", "frac", "amp", "both"])
    ap.add_argument("--wone", action="store_true")
    ap.add_argument("--phase2", action="store_true")
    ap.add_argument("--save", default=None)
    a = ap.parse_args(argv)
    from geovac.lih_r12ci import configure_geminal
    configure_geminal(1.5)
    import geovac.lih_r12ci.kernels as KG
    import geovac.lih_r12ci.pi_m16 as M
    import geovac.lih_r12ci.ci_relaxed as CR
    import geovac.lih_r12ci.en_factors as EN
    from geovac.lih_r12ci.ci_relaxed_run import golden_pieces
    T0 = time.time()
    KG.USE_EXACT_NEUMANN = True
    ref = M.build_primitives(M.CFG, M.PRIM_CACHE_PI, verbose=False)
    refm, info = M.build_ref_from_prims(ref, "M=16 pi natural-orbital", cfg_tag='pi', trunc=a.trunc,
                                        verbose=False)
    gem = M.GeminalM('exp')
    gold = golden_pieces(a.trunc)
    pieces = gold["pieces"]
    print(f"trunc={a.trunc} N_det={len(info['kept'])}  [{time.time()-T0:.1f}s]", flush=True)
    cr = CR.ci_relaxed_energy(gem, refm, info, pieces, verbose=True)
    print(f"  ci_relaxed E_A = {cr['E_A']:.10f}   [{time.time()-T0:.1f}s]", flush=True)
    if a.wone:
        w, lw, meta = EN.switch_on_grid(info, a.switch)
        w = np.ones_like(w); lw = np.zeros_like(lw)
        en = EN.en_columns(gem, info, float(pieces['Fbar']), w, lw, verbose=True)
        d = en['d']; N = en['N']
        Hd = cr['H_CI'] @ d; Sd = cr['S_CI_grid'] @ d
        print("w == 1 identity checks (should be ~0):")
        for k, (mult) in enumerate((4.0, 6.0)):
            print(f"  W{k+1}: |S_I - {mult} S d| = {np.max(np.abs(en['S_I'][:, k] - mult * Sd)):.2e}"
                  f"  |H_I - {mult} H d| = {np.max(np.abs(en['H_I'][:, k] - mult * Hd)):.2e}"
                  f"  |LA_I| = {np.max(np.abs(en['LA_I'][:, k])):.2e}")
            print(f"       S_F = {en['S_F'][k]:+.2e}   H_F - {mult} d.t = {en['H_F'][k] - mult * float(d @ cr['t']):+.2e}")
        E0 = float(d @ Hd)
        print(f"  S_ab - [16,24;24,36] = {np.max(np.abs(en['S_ab'] - np.array([[16, 24], [24, 36]]))):.2e}")
        print(f"  H_ab - [16,24;24,36] E0 = {np.max(np.abs(en['H_ab'] - np.array([[16, 24], [24, 36]]) * E0)):.2e}")
        print(f"wall {time.time()-T0:.1f}s")
        return 0
    r = EN.en_energy(gem, refm, info, pieces, switch=a.switch, verbose=True, cr=cr)
    print(f"\nswitch: {r['switch']}")
    print("identity diagnostics:")
    for k, v in r['identity'].items():
        print(f"  {k:22s} {v:+.3e}")
    print("energies (total, Ha):")
    for k, v in r['E'].items():
        print(f"  {k:8s} {v:.10f}   vs A: {(v - r['E']['A'])*1e3:+.4f} mHa")
    en = r['en']
    print("parts_F:", {k: {kk: round(vv, 8) for kk, vv in p.items()} for k, p in en['parts_F'].items()})
    print("parts_ab:", {str(k): {kk: round(vv, 8) for kk, vv in p.items()} for k, p in en['parts_ab'].items()})
    print(f"wall {time.time()-T0:.1f}s  en columns {en['wall_s']:.1f}s")
    try:
        import psutil
        mi = psutil.Process().memory_info()
        print(f"peak RSS {getattr(mi, 'peak_wset', mi.rss)/1e9:.2f} GB")
    except Exception:
        pass
    if a.save:
        np.savez(a.save, S=r['S'], H=r['H'], E=json.dumps(r['E']), identity=json.dumps(r['identity']),
                 switch=json.dumps(r['switch']), S_I=en['S_I'], H_I=en['H_I'], T_I=en['T_I'],
                 Vne_I=en['Vne_I'], Vee_I=en['Vee_I'], S_F=en['S_F'], H_F=en['H_F'], S_ab=en['S_ab'],
                 H_ab=en['H_ab'], d=en['d'], w=r['w'], lapw=r['lapw'],
                 parts_F=json.dumps({str(k): v for k, v in en['parts_F'].items()}),
                 parts_ab=json.dumps({str(k): v for k, v in en['parts_ab'].items()}),
                 E_A_cr=cr['E_A'], **{f"vec_{k}": v[1] for k, v in r['vecs'].items()},
                 )
    if a.phase2:
        r2 = EN.en2_energy(gem, refm, info, pieces, verbose=True, ph1=r)
        print("\nPHASE 2 energies (total, Ha):")
        for k, v in r2['E'].items():
            print(f"  {k:8s} {v:.10f}   vs A: {(v - r2['E']['A'])*1e3:+.4f} mHa")
        e2 = r2['en2']
        print(f"  variants {e2['variants']}")
        print(f"wall {time.time()-T0:.1f}s  en2 columns {e2['wall_s']:.1f}s")
        try:
            import psutil
            mi = psutil.Process().memory_info()
            print(f"peak RSS {getattr(mi, 'peak_wset', mi.rss)/1e9:.2f} GB")
        except Exception:
            pass
        if a.save:
            base = a.save[:-4] if a.save.endswith('.npz') else a.save
            np.savez(base + "_phase2.npz", S=r2['S'], H=r2['H'], E=json.dumps(r2['E']),
                     S_I=e2['S_I'], H_I=e2['H_I'], HPG=e2['HPG'], SPG=e2['SPG'], d=en['d'],
                     blk=json.dumps({f"{k[0]}|{k[1]}": v for k, v in e2['blk'].items()}),
                     parts_I=json.dumps({str(k): {kk: vv.tolist() for kk, vv in v.items()}
                                         for k, v in e2['parts_I'].items()}),
                     vec_A_W12_G=r2['vecs']['A_W12_G'][1])
    return 0


if __name__ == "__main__":
    for _v in _THREAD_VARS:
        os.environ[_v] = "1"
    sys.exit(main())
