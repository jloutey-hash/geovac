"""Avery and Avery's molecular generalized-Sturmian secular matrix on a homonuclear diatomic (H2), sigma orbitals.

Backing for Paper 60 sec:manyelectron, paragraph "Avery and Avery's molecular-Sturmian form, measured"
(records docs/predictions/2026-11-26_avery_molecular_h2.md and ..._robust.md).

Construction (Avery and Avery, Hyperspherical Harmonics and Their Physical Applications, 2017, Ch. 7 "Molecular
spectra", eqs. 12.36-12.51):
  * one-electron molecular Sturmians phi_j solve [-1/2 nabla^2 + beta v - eps_j] phi_j = 0, v = -1/r_A - 1/r_B,
    in the fixed-R Galerkin posing of geovac/sturmian_sigma_basis.py (Paper 60 eq:sw). At a fixed orbital scale k
    (eps = -k^2/2) the problem is linear in beta: beta W1 C = k S C, so beta_j(k) = k / mu_j(k) with mu_j the
    generalized eigenvalues of (W1, S) at unit charge;
  * a two-electron singlet Sigma_g^+ configuration (i, j) at total energy E takes the beta at which
    eps_i + eps_j = E (one root in k_i);
  * Phi_nu, the symmetrised product, is normalised to <Phi_nu|V0|Phi_nu> = 2E / beta_nu (eq. 12.42);
  * T = -(1/p) <Phi|V0 + 1/r12|Phi>, p = sqrt(-2E), assembled in full (T0 is not assumed diagonal), and
    T B = p B is made self-consistent in E (eq. 12.50).
Integrals are on a prolate-spheroidal grid: one-electron by quadrature, 1/r12 by the Neumann expansion with
xi = 1 + e^t (which turns Q_L's log singularity at xi = 1 into a smooth tail) and a Richardson step over two grids.

Internal prior art (named 2026-11-26 by the first /weave diff run; built without it, so recorded here):
  * geovac/molecular_sturmian.py (v0.9.34; its LiH weights are quoted in Paper 60, Paper 8 archived) solves the same one-electron molecular Sturmian
    problem exactly, by prolate spheroidal separation; here the weights come from the finite basis instead. The
    two disagree by 0.3% (lowest) to 4% (third orbital) with the prolate solver still moving under refinement
    (open cross-check, docs/predictions/2026-11-26_avery_molecular_h2_robust.md).
  * geovac/mo_fci.py is a molecular-Sturmian configuration-space solver from the same era (Paper 8, archived 2026-12-02).
  * geovac/sturmian_integrals.py computes mixed-charge two-centre integrals (s-type, ~1e-4); the grid engine here
    covers l > 0 to ~1e-10 and is cross-checked against geovac/two_center_eri.py's exact closed forms instead.
  * geovac/prolate_allelectron/ has prolate-grid ERIs at high precision, a possible independent route for the
    H2 energies.
"""
from __future__ import annotations

from functools import lru_cache
from typing import Dict, List, Sequence, Tuple

import numpy as np
from scipy.integrate import cumulative_trapezoid
from scipy.optimize import brentq
from scipy.special import eval_legendre, lqmn

from geovac.sturmian_sigma_basis import CANON_TOL, basis, build, radial


class ProlateGrid:
    """Prolate-spheroidal grid for m = 0 functions, centre A at z = -R/2, B at z = +R/2."""

    def __init__(self, R: float, nt: int = 2401, tmin: float = -36.0, tmax: float = 4.5,
                 neta: int = 96, Lmax: int = 24) -> None:
        self.R = R
        t = np.linspace(tmin, tmax, nt)
        self.dt = float(t[1] - t[0])
        self.xi = 1.0 + np.exp(t)
        self.dxi_dt = np.exp(t)
        e, w = np.polynomial.legendre.leggauss(neta)
        self.weta = w
        X, E = np.meshgrid(self.xi, e, indexing="ij")
        h = R / 2
        self.ra, self.rb = h * (X + E), h * (X - E)
        self.ca = np.clip((X * E + 1) / (X + E), -1, 1)
        self.cb = np.clip((X * E - 1) / (X - E), -1, 1)
        self.jac = X ** 2 - E ** 2
        self.Lmax = Lmax
        self.PLe = np.array([eval_legendre(L, e) for L in range(Lmax + 1)])
        self.PLx = np.array([eval_legendre(L, self.xi) for L in range(Lmax + 1)])
        Q = np.zeros((Lmax + 1, nt))
        for i, x in enumerate(self.xi):
            Q[:, i] = lqmn(0, Lmax, x)[0][0]
        self.QLx = Q
        tw = np.full(nt, self.dt)
        tw[0] = tw[-1] = self.dt / 2
        self.wxi = tw * self.dxi_dt

    def integrate(self, f: np.ndarray) -> float:
        """int f d^3r (azimuth included)."""
        h = self.R / 2
        return float(2 * np.pi * h ** 3 * np.einsum("ij,ij,i,j->", f, self.jac, self.wxi, self.weta))

    def eri(self, rho1: np.ndarray, rho2: np.ndarray) -> float:
        """int int rho1(1) rho2(2) / r12, both densities m = 0, by the Neumann expansion."""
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
            tot += (2 * L + 1) * float(np.sum(b * U * self.wxi))
        return (2 * np.pi) ** 2 * h ** 6 * (2 / self.R) * tot


def grid_pair(R: float, nt: int = 1201) -> Tuple[ProlateGrid, ProlateGrid]:
    """Coarse and fine grids for the Richardson step (fine = 2 nt - 1 points, sharing the coarse nodes)."""
    return ProlateGrid(R, nt=nt), ProlateGrid(R, nt=2 * nt - 1)


class MolecularSturmianH2:
    """Avery's molecular generalized-Sturmian secular matrix for H2 at bond length R, sigma basis n <= nb."""

    def __init__(self, R: float = 1.4, nb: int = 3, ZA: float = 1.0, ZB: float = 1.0) -> None:
        """ZA, ZB: nuclear charges on centres A (z = -R/2) and B (z = +R/2); 1, 1 is H2 (added 2026-11-26 for
        LiH, record docs/predictions/2026-11-26_avery_lih_L1.md). The configuration machinery below assumes
        inversion parity, so it is homonuclear only; for ZA != ZB use the one-electron layer (beta_of, coeffs)."""
        self.R, self.nb = R, nb
        self.ZA, self.ZB = float(ZA), float(ZB)
        self.labels = basis(nb)
        self.m = len(self.labels)
        self._eig = lru_cache(maxsize=4096)(self._eig_raw)

    def _eig_raw(self, k: float) -> Tuple[np.ndarray, np.ndarray]:
        S, W, _ = build(self.nb, k, self.R, ZA=self.ZA, ZB=self.ZB)
        ev, V = np.linalg.eigh(S)
        keep = ev > CANON_TOL * ev[-1]
        X = V[:, keep] / np.sqrt(ev[keep])
        w, U = np.linalg.eigh(X.T @ (0.5 * (W + W.T)) @ X)
        order = np.argsort(w)[::-1]
        return w[order], (X @ U)[:, order]

    def beta_of(self, j: int, k: float) -> float:
        """Charge at which orbital j has scale k (energy -k^2/2)."""
        return float(k / self._eig(round(k, 13))[0][j])

    def coeffs(self, j: int, k: float) -> np.ndarray:
        return self._eig(round(k, 13))[1][:, j]

    def parity(self, j: int) -> int:
        C = self.coeffs(j, 1.0)
        a, b = C[:self.m], C[self.m:]
        s = np.array([(-1.0) ** l for (_, l) in self.labels])
        return +1 if np.linalg.norm(b - s * a) < np.linalg.norm(b + s * a) else -1

    def on_grid(self, g: ProlateGrid, k: float, C: np.ndarray) -> np.ndarray:
        phi = np.zeros_like(g.ra)
        for t, (n, l) in enumerate(self.labels):
            ang = np.sqrt((2 * l + 1) / (4 * np.pi))
            phi += C[t] * radial(n, l, k, g.ra) * ang * eval_legendre(l, g.ca)
            phi += C[self.m + t] * radial(n, l, k, g.rb) * ang * eval_legendre(l, g.cb)
        return phi / np.sqrt(g.integrate(phi * phi))

    def configs(self, n_orb: int) -> List[Tuple[int, int]]:
        """Singlet Sigma_g^+ pairs (i <= j) of equal inversion parity from the lowest n_orb sigma orbitals."""
        par = [self.parity(j) for j in range(n_orb)]
        return [(i, j) for i in range(n_orb) for j in range(i, n_orb) if par[i] == par[j]]

    def config_ks(self, cfg: Tuple[int, int], E: float) -> Tuple[float, float, float]:
        """(beta, k_i, k_j) with k_i^2 + k_j^2 = -2E and beta_i(k_i) = beta_j(k_j)."""
        i, j = cfg
        P2 = -2 * E
        if i == j:
            k = float(np.sqrt(P2 / 2))
            return self.beta_of(i, k), k, k
        f = lambda ki: self.beta_of(i, ki) - self.beta_of(j, float(np.sqrt(P2 - ki * ki)))
        xs = np.linspace(0.02, np.sqrt(P2) - 0.02, 80)
        fs = [f(x) for x in xs]
        roots = [brentq(f, a, b, xtol=1e-13) for a, b, fa, fb in zip(xs[:-1], xs[1:], fs[:-1], fs[1:])
                 if np.sign(fa) != np.sign(fb) and np.isfinite(fa) and np.isfinite(fb)]
        if not roots:
            raise RuntimeError(f"no beta match for {cfg} at E = {E}")
        ki = roots[0] if len(roots) == 1 else min(roots, key=lambda r: self.beta_of(i, r))
        return self.beta_of(i, ki), float(ki), float(np.sqrt(P2 - ki * ki))

    def _matrices(self, cfgs: Sequence[Tuple[int, int]], E: float,
                  g: ProlateGrid) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
        v = -1.0 / g.ra - 1.0 / g.rb
        info = [self.config_ks(c, E) for c in cfgs]
        orbs = [(self.on_grid(g, ki, self.coeffs(i, ki)), self.on_grid(g, kj, self.coeffs(j, kj)))
                for (i, j), (_, ki, kj) in zip(cfgs, info)]
        K = len(cfgs)
        Vee, V0 = np.zeros((K, K)), np.zeros((K, K))
        for a in range(K):
            A1, A2 = orbs[a]
            na = 1.0 / np.sqrt(2 * (1 + (cfgs[a][0] == cfgs[a][1])))
            for c in range(a, K):
                C1, C2 = orbs[c]
                nc = 1.0 / np.sqrt(2 * (1 + (cfgs[c][0] == cfgs[c][1])))
                v0 = ve = 0.0
                for (x1, x2, y1, y2) in ((A1, A2, C1, C2), (A1, A2, C2, C1), (A2, A1, C1, C2), (A2, A1, C2, C1)):
                    o1, o2 = g.integrate(x1 * y1), g.integrate(x2 * y2)
                    v0 += g.integrate(x1 * v * y1) * o2 + o1 * g.integrate(x2 * v * y2)
                    ve += g.eri(x1 * y1, x2 * y2)
                V0[a, c] = V0[c, a] = na * nc * v0
                Vee[a, c] = Vee[c, a] = na * nc * ve
        return V0, Vee, np.array([b for b, _, _ in info])

    def secular(self, cfgs: Sequence[Tuple[int, int]], E: float,
                grids: Tuple[ProlateGrid, ProlateGrid]) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
        """(T0, T', beta) at energy E; Richardson over the grid pair."""
        p = float(np.sqrt(-2 * E))
        V0c, Vec, betas = self._matrices(cfgs, E, grids[0])
        V0f, Vef, _ = self._matrices(cfgs, E, grids[1])
        V0, Vee = (4 * V0f - V0c) / 3, (4 * Vef - Vec) / 3
        D = np.diag(np.sqrt((2 * E / betas) / np.diag(V0)))
        return -(D @ V0 @ D) / p, -(D @ Vee @ D) / p, betas

    def solve(self, n_orb: int, grids: Tuple[ProlateGrid, ProlateGrid], E0: float,
              tol: float = 1e-8, itmax: int = 30) -> Dict[str, object]:
        """Self-consistent ground state of T B = p B; returns E, ||T||_1 and the T0 off-diagonal ratio.

        ``norm1`` is the entrywise secular-matrix 1-norm (no identity/Pauli term;
        ``docs/one_norm_conventions.md``)."""
        cfgs = self.configs(n_orb)
        E = E0
        for _ in range(itmax):
            T0, Tp, _ = self.secular(cfgs, E, grids)
            E_new = -0.5 * float(np.linalg.eigvalsh(T0 + Tp)[-1]) ** 2
            done = abs(E_new - E) < tol
            E = E_new
            if done:
                break
        T0, Tp, betas = self.secular(cfgs, E, grids)
        T = T0 + Tp
        d = np.abs(np.diag(T0))
        off = np.abs(T0 - np.diag(np.diag(T0)))
        return dict(K=len(cfgs), E=E, norm1=float(np.abs(T).sum()),
                    t0_off_ratio=float(off.max() / d.min()) if len(cfgs) > 1 else 0.0, T=T)
