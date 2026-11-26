"""Grid ERIs for m = 0 orbitals in prolate spheroidal coordinates via the Neumann expansion.

1/r12 averaged over the azimuths: (2/R) sum_L (2L+1) P_L(xi<) Q_L(xi>) P_L(eta1) P_L(eta2).
(ij|kl) = (2pi)^2 (R/2)^6 (2/R) sum_L (2L+1) int dxi2 b_L(xi2) U_L(xi2),
  a_L(xi) = int rho_ij(xi, eta) P_L(eta) (xi^2 - eta^2) d eta,
  U_L(xi2) = Q_L(xi2) int_1^xi2 P_L a_L + P_L(xi2) int_xi2^inf Q_L a_L.
xi = 1 + e^t on a uniform t grid: Q_L's log singularity at xi = 1 becomes linear in t, and the
integrand carries a factor e^t, so the trapezoid rule converges geometrically.
"""
import numpy as np
from scipy.special import eval_legendre, lqmn
from scipy.integrate import cumulative_trapezoid


class Grid:
    def __init__(self, R, tmin=-36.0, tmax=4.5, nt=2400, neta=96, Lmax=24):
        self.R = R
        t = np.linspace(tmin, tmax, nt)
        self.dt = t[1] - t[0]
        self.t = t
        self.xi = 1.0 + np.exp(t)
        self.dxi_dt = np.exp(t)
        e, w = np.polynomial.legendre.leggauss(neta)
        self.eta, self.weta = e, w
        X, E = np.meshgrid(self.xi, self.eta, indexing="ij")
        self.X, self.E = X, E
        h = R / 2
        self.ra = h * (X + E)
        self.rb = h * (X - E)
        self.ca = np.clip((X * E + 1) / (X + E), -1, 1)
        self.cb = np.clip((X * E - 1) / (X - E), -1, 1)
        self.jac = (X ** 2 - E ** 2)
        self.Lmax = Lmax
        self.PLe = np.array([eval_legendre(L, e) for L in range(Lmax + 1)])
        self.PLx = np.array([eval_legendre(L, self.xi) for L in range(Lmax + 1)])
        Q = np.zeros((Lmax + 1, nt))
        for i, x in enumerate(self.xi):
            q, _ = lqmn(0, Lmax, x)
            Q[:, i] = q[0]
        self.QLx = Q
        tw = np.full(nt, self.dt)
        tw[0] = tw[-1] = self.dt / 2
        self.wxi = tw * self.dxi_dt

    def integrate(self, f):
        h = self.R / 2
        return 2 * np.pi * h ** 3 * np.einsum("ij,ij,i,j->", f, self.jac, self.wxi, self.weta)

    def eri(self, rho1, rho2):
        h = self.R / 2
        tot = 0.0
        for L in range(self.Lmax + 1):
            a = np.einsum("ij,ij,j->i", rho1, self.jac, self.PLe[L] * self.weta)
            b = np.einsum("ij,ij,j->i", rho2, self.jac, self.PLe[L] * self.weta)
            fP = self.PLx[L] * a * self.dxi_dt
            fQ = self.QLx[L] * a * self.dxi_dt
            inner_P = cumulative_trapezoid(fP, dx=self.dt, initial=0.0)
            inner_Q = cumulative_trapezoid(fQ[::-1], dx=self.dt, initial=0.0)[::-1]
            U = self.QLx[L] * inner_P + self.PLx[L] * inner_Q
            tot += (2 * L + 1) * np.sum(b * U * self.wxi)
        return (2 * np.pi) ** 2 * h ** 6 * (2 / self.R) * tot


if __name__ == "__main__":
    import time
    for nt in (1200, 2400, 4800):
        t0 = time.time()
        R = 1.4
        g = Grid(R, nt=nt)
        sa = np.exp(-g.ra) / np.sqrt(np.pi)
        sb = np.exp(-g.rb) / np.sqrt(np.pi)
        aaaa = g.eri(sa * sa, sa * sa)
        aabb = g.eri(sa * sa, sb * sb)
        exact_aabb = 1 / R - np.exp(-2 * R) * (1 / R + 11 / 8 + 3 * R / 4 + R * R / 6)
        print(nt, "norm", g.integrate(sa * sa) - 1, "(aa|aa)-5/8", aaaa - 0.625,
              "(aa|bb)-exact", aabb - exact_aabb, f"{time.time()-t0:.1f}s")
