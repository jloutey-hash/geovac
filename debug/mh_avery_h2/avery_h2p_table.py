"""Step A: does the book's H2+ column a (3 functions per centre) match our fixed-R Galerkin posing or the
fixed-S kernel posing?  Book table values typed from the published table (R, a, b)."""
import sys
sys.path.insert(0, r"C:\Users\jlout\Desktop\Project_Geometric")
from geovac.sturmian_sigma_basis import galerkin_energy, kernel_energy

TABLE = [(0.1, -1.9782, -1.978242014), (0.2, -1.9285, -1.928620275), (0.4, -1.8001, -1.800754051),
         (0.6, -1.6703, -1.671484711), (0.8, -1.5531, -1.554480093), (1.0, -1.4503, -1.451786313),
         (2.0, -1.1018, -1.102634214), (3.0, -0.9100, -0.910896197), (4.0, -0.7948, -0.796084884),
         (6.0, -0.6776, -0.678635715), (8.0, -0.6272, -0.627570389)]
print(f"{'R':>4} {'book a':>9} {'galerkin N=2':>13} {'diff':>9} {'kernel N=2':>11} {'diff':>9} {'exact':>13}")
for R, a, b in TABLE:
    try:
        g = galerkin_energy(2, R)
    except Exception as e:
        g = float('nan')
    try:
        kk = kernel_energy(2, R)
    except Exception as e:
        kk = float('nan')
    print(f"{R:4.1f} {a:9.4f} {g:13.6f} {g-a:9.1e} {kk:11.5f} {kk-a:9.1e} {b:13.9f}")
