import sys
from fractions import Fraction
import numpy as np
from scipy.special import eval_legendre
sys.path.insert(0, r"C:\Users\jlout\Desktop\Project_Geometric")
sys.path.insert(0, __import__("os").path.dirname(__import__("os").path.abspath(__file__)))
from geovac.two_center_eri import aabb_value
from geovac.sturmian_sigma_basis import radial
from eri_grid import Grid

R = 1.4
ga, gb = Grid(R, nt=1201), Grid(R, nt=2401)


def f(g, Z, n, l, centre):
    r, c = (g.ra, g.ca) if centre == "A" else (g.rb, g.cb)
    return radial(n, l, float(Z) / n, r) * np.sqrt((2 * l + 1) / (4 * np.pi)) * eval_legendre(l, c)


cases = [
    (Fraction(6, 5), (1, 0, 0), (2, 1, 0), Fraction(7, 10), (1, 0, 0), (2, 0, 0)),
    (Fraction(3, 2), (2, 1, 0), (2, 1, 0), Fraction(1, 2), (1, 0, 0), (1, 0, 0)),
    (Fraction(4, 5), (2, 0, 0), (3, 2, 0), Fraction(9, 5), (2, 1, 0), (1, 0, 0)),
]
for ZA, a1, a2, ZB, b1, b2 in cases:
    exact = aabb_value(ZA, a1, a2, ZB, b1, b2, R, prec=30)
    vals = []
    for g in (ga, gb):
        rho1 = f(g, ZA, a1[0], a1[1], "A") * f(g, ZA, a2[0], a2[1], "A")
        rho2 = f(g, ZB, b1[0], b1[1], "B") * f(g, ZB, b2[0], b2[1], "B")
        vals.append(g.eri(rho1, rho2))
    rich = (4 * vals[1] - vals[0]) / 3
    print(f"ZA={ZA} {a1}{a2} | ZB={ZB} {b1}{b2}: exact {exact:.12f}  grid {rich:.12f}  diff {rich - exact:.1e}")
