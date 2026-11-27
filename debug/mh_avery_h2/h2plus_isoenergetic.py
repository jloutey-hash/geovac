"""Paper 8 thm:lih_beta quotes "H2+ ground-state energy computed by this method E = -1.096 Ha (exact -1.103,
0.6%)". Recompute: the isoenergetic condition beta_1sigma(k) = 1 (Z_A = Z_B = 1, R = 2) gives E_elec = -k^2/2.
Prolate route at two grids (Richardson, first-order error), plus the finite Sturmian sigma basis
(geovac.sturmian_sigma_basis.galerkin_energy, Paper 60's validated route) as a second route."""
import json
import sys

from scipy.optimize import brentq

sys.path.insert(0, r"C:\Users\jlout\Desktop\Project_Geometric")
from geovac.molecular_sturmian import compute_molecular_sturmian_betas as prolate
from geovac.sturmian_sigma_basis import galerkin_energy

R = 2.0
out = {"exact_electronic": -1.1026342144949}
for ng in (2400, 4800, 9600):
    def f(k: float) -> float:
        ex = prolate(1.0, 1.0, R, k, nmax=1, n_grid_radial=ng, xi_min_offset=1e-7, xi_max=20.0)
        return min(e for n, mm, a, b, e in ex if mm == 0) - 1.0
    k = brentq(f, 1.2, 1.8, xtol=1e-9)
    out[f"prolate_ng{ng}"] = -0.5 * k * k
    print("prolate", ng, -0.5 * k * k, flush=True)
for N in (3, 4, 5):
    out[f"finite_N{N}"] = galerkin_energy(N, R)
    print("finite", N, out[f"finite_N{N}"], flush=True)
json.dump(out, open(r"C:\Users\jlout\Desktop\Project_Geometric\debug\data\h2plus_isoenergetic.json", "w"), indent=1)
print("done")
