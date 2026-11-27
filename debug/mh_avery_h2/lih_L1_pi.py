"""Record docs/predictions/2026-11-26_avery_lih_L1.md, follow-up: converged 1pi weight for LiH (Paper 8
thm:lih_beta) by Richardson extrapolation in the radial grid (first-order error, halving per doubling, measured
on the sigma weights in lih_L1.py). The 19200-point values are in debug/data/lih_L1.json."""
import json
import sys

sys.path.insert(0, r"C:\Users\jlout\Desktop\Project_Geometric")
from geovac.molecular_sturmian import compute_molecular_sturmian_betas as prolate

R = 3.015
out = {}
for k in (3.168, 1.0):
    for ng in (4800, 9600):
        ex = prolate(3.0, 1.0, R, k, nmax=3, n_grid_radial=ng, xi_min_offset=1e-7, xi_max=20.0)
        pi = sorted(e for n, mm, a, b, e in ex if mm == 1)
        sig = sorted(e for n, mm, a, b, e in ex if mm == 0)
        out[f"k={k}_ng{ng}"] = {"pi": pi, "sigma": sig}
        print(k, ng, "pi", [round(b, 6) for b in pi[:2]], flush=True)
json.dump(out, open(r"C:\Users\jlout\Desktop\Project_Geometric\debug\data\lih_L1_pi.json", "w"), indent=1)
print("done")
