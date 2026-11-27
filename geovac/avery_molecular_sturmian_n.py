"""Avery and Avery's molecular generalized-Sturmian secular matrix for N electrons on a (possibly heteronuclear)
diatomic, sigma orbitals, singlet Sigma+ configurations.

Backing for record docs/predictions/2026-11-27_avery_lih_L2.md (LiH, four electrons). Extends
geovac/avery_molecular_sturmian.py (two electrons, homonuclear), whose one-electron layer (MolecularSturmianH2:
weights beta_j(k), orbital coefficients, orbitals on the prolate grid) and grid engine (ProlateGrid, Neumann
ERI, Richardson over a grid pair) are reused unchanged.

Construction (Avery and Avery 2017, Ch. 7, eqs. 12.36-12.51, generalised to N electrons):
  * a configuration is a spatial occupation (sorted orbital indices, each at most twice) with one singlet spin
    coupling. At total energy E it takes the single weight beta_nu at which its orbital energies add to E:
    sum_e -k_e^2 / 2 = E with beta_j(k_j) = beta_nu for every occupied orbital j (orbitals of one configuration
    share beta and differ in k);
  * spin: each configuration is a linear combination of M_S = 0 determinants whose coefficients are an
    eigenvector of S^2 with eigenvalue 0, built in the formal determinant space of that occupation (S^2 acts on
    spin only, so the construction needs no spatial orthogonality). When an occupation has several singlets
    (four open shells: two) the basis is fixed by also diagonalising the pair operator S^2 of the first two open
    orbitals (pair-singlet x pair-singlet, pair-triplet x pair-triplet);
  * orbitals at different k are not orthogonal, so determinant matrix elements use Loewdin's non-orthogonal
    rules (overlap determinant, first- and second-order cofactors) for both V0 = sum_e (-ZA/r_Ae - ZB/r_Be) and
    1/r12;
  * Phi_nu is normalised to <Phi_nu|V0|Phi_nu> = 2E / beta_nu (eq. 12.42, N electrons); T = -(1/p)
    <Phi|V0 + V'|Phi>, p = sqrt(-2E), in full; the identity form T B = p B (eq. 12.50) and the faithful form
    T B = p N B, N = T0 diag(beta) / p (record RB addendum) are each made self-consistent in E.
"""
from __future__ import annotations

import itertools
from collections import Counter
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np
from scipy.integrate import cumulative_trapezoid
from scipy.interpolate import CubicSpline
from scipy.linalg import eig
from scipy.optimize import brentq

from geovac.avery_molecular_sturmian import MolecularSturmianH2, ProlateGrid

Occ = Tuple[int, ...]


# ---------------------------------------------------------------- spin coupling (formal determinant space)

def occupations(n_orb: int, n_el: int) -> List[Occ]:
    """All spatial occupations of n_el electrons in orbitals 0..n_orb-1 (each orbital at most twice)."""
    return [c for c in itertools.combinations_with_replacement(range(n_orb), n_el)
            if max(Counter(c).values()) <= 2]


def _pc(x: int) -> int:
    return bin(x).count("1")


def _move(det: int, src: int, dst: int) -> Tuple[int, int]:
    """a^dag_dst a_src |det>: (sign, new det), sign 0 if it vanishes."""
    if not det >> src & 1:
        return 0, 0
    s = -1 if _pc(det & ((1 << src) - 1)) % 2 else 1
    d = det ^ (1 << src)
    if d >> dst & 1:
        return 0, 0
    s *= -1 if _pc(d & ((1 << dst) - 1)) % 2 else 1
    return s, d | (1 << dst)


def _s2(dets: List[int], n_loc: int, sub: Sequence[int]) -> np.ndarray:
    """S^2 of the spins on slots `sub`, on the given determinant list (closed under the operators)."""
    idx = {d: i for i, d in enumerate(dets)}
    n = len(dets)
    Sp, Sm, Sz = np.zeros((n, n)), np.zeros((n, n)), np.zeros(n)
    for j, d in enumerate(dets):
        for s in sub:
            Sz[j] += 0.5 * ((d >> s & 1) - (d >> (n_loc + s) & 1))
            sg, d2 = _move(d, n_loc + s, s)           # S+ : beta -> alpha
            if sg:
                Sp[idx[d2], j] += sg
            sg, d2 = _move(d, s, n_loc + s)           # S- : alpha -> beta
            if sg:
                Sm[idx[d2], j] += sg
    Z = np.diag(Sz)
    return Sm @ Sp + Z @ Z + Z


def singlet_csfs(occ: Occ) -> Tuple[List[int], List[int], np.ndarray, float]:
    """Singlet spin functions of one occupation.

    Returns (slots, M_S = 0 determinants as bit masks over 2 n_loc spin orbitals [alpha slots, then beta slots],
    coefficient matrix (n_det, n_csf), max |S^2 c| over the CSFs)."""
    cnt = Counter(occ)
    slots = sorted(cnt)
    n_loc = len(slots)
    closed = [i for i, s in enumerate(slots) if cnt[s] == 2]
    opn = [i for i, s in enumerate(slots) if cnt[s] == 1]
    base = sum((1 << i) | (1 << (n_loc + i)) for i in closed)
    allD = []
    for spins in itertools.product((0, 1), repeat=len(opn)):
        allD.append(base + sum(1 << (i + n_loc * sp) for i, sp in zip(opn, spins)))
    S2 = _s2(allD, n_loc, range(n_loc))
    ms0 = [j for j, d in enumerate(allD) if _pc(d & ((1 << n_loc) - 1)) == _pc(d >> n_loc)]
    w, V = np.linalg.eigh(S2[np.ix_(ms0, ms0)])
    C = V[:, np.abs(w) < 1e-9]
    if C.shape[1] > 1:
        P = _s2(allD, n_loc, opn[:2])[np.ix_(ms0, ms0)]
        w2, U = np.linalg.eigh(C.T @ P @ C)
        C = C @ U
    for c in range(C.shape[1]):
        f = np.flatnonzero(np.abs(C[:, c]) > 1e-12)[0]
        C[:, c] *= np.sign(C[f, c])
    resid = float(np.abs(S2[np.ix_(ms0, ms0)] @ C).max()) if C.size else 0.0
    return slots, [allD[j] for j in ms0], C, resid


def spin_orbitals(det: int, n_loc: int) -> List[Tuple[int, int]]:
    """(slot, spin) per occupied spin orbital, in ascending bit order (spin 0 = alpha, 1 = beta)."""
    return [(b % n_loc, b // n_loc) for b in range(2 * n_loc) if det >> b & 1]


# ---------------------------------------------------------------- Loewdin non-orthogonal determinant rules

def _det(M: np.ndarray) -> np.ndarray:
    if M.shape[-1] == 0:
        return np.ones(M.shape[:-2])
    return np.linalg.det(M)


def lowdin(sa: List[Tuple[int, int]], sc: List[Tuple[int, int]], s: np.ndarray, v: np.ndarray,
           G: np.ndarray) -> Tuple[float, float, float]:
    """<D_a|D_c>, <D_a|sum_e v|D_c>, <D_a|sum_{e<f} 1/r_ef|D_c> for normalised determinants.

    s[p, q] = <a_p|c_q>, v[p, q] = <a_p|v|c_q>, G[p, q, r, t] = (a_p c_q | a_r c_t) (spatial, chemists').
    """
    N = len(sa)
    pa = np.array([x for x, _ in sa]); pc_ = np.array([x for x, _ in sc])
    spa = np.array([y for _, y in sa]); spc = np.array([y for _, y in sc])
    mask = (spa[:, None] == spc[None, :]).astype(float)
    S = s[np.ix_(pa, pc_)] * mask
    V = v[np.ix_(pa, pc_)] * mask
    ov = float(_det(S))
    idx = np.arange(N)
    one = 0.0
    minors1 = np.array([[_det(S[np.ix_(idx != i, idx != j)]) for j in range(N)] for i in range(N)])
    sgn1 = (-1.0) ** (idx[:, None] + idx[None, :])
    one = float(np.sum(V * sgn1 * minors1))
    two = 0.0
    prs = list(itertools.combinations(range(N), 2))
    for (i, j) in prs:
        rows = [r for r in range(N) if r not in (i, j)]
        for (k, l) in prs:
            cols = [c for c in range(N) if c not in (k, l)]
            mnr = float(_det(S[np.ix_(rows, cols)]))
            if mnr == 0.0:
                continue
            g = 0.0
            if spa[i] == spc[k] and spa[j] == spc[l]:
                g += G[pa[i], pc_[k], pa[j], pc_[l]]
            if spa[i] == spc[l] and spa[j] == spc[k]:
                g -= G[pa[i], pc_[l], pa[j], pc_[k]]
            two += (-1.0) ** (i + j + k + l) * mnr * g
    return ov, one, two


# ---------------------------------------------------------------- batched Neumann ERIs on one grid

def eri_batch(g: ProlateGrid, rho: np.ndarray) -> np.ndarray:
    """ERI[d1, d2] = g.eri(rho[d1], rho[d2]) for a stack of m = 0 densities (same quadrature, batched)."""
    h = g.R / 2
    nd = rho.shape[0]
    mom = (rho * g.jac[None]).reshape(-1, rho.shape[2]) @ (g.PLe * g.weta[None, :]).T
    mom = mom.reshape(nd, rho.shape[1], -1)                       # (d, i, L)
    fP = mom * (g.PLx.T * g.dxi_dt[:, None])[None]
    fQ = mom * (g.QLx.T * g.dxi_dt[:, None])[None]
    inP = cumulative_trapezoid(fP, dx=g.dt, axis=1, initial=0.0)
    inQ = cumulative_trapezoid(fQ[:, ::-1], dx=g.dt, axis=1, initial=0.0)[:, ::-1]
    U = g.QLx.T[None] * inP + g.PLx.T[None] * inQ                 # (d, i, L)
    Lw = (2 * np.arange(g.Lmax + 1) + 1.0)
    A = (U * Lw[None, None, :]).reshape(nd, -1)
    B = (mom * g.wxi[None, :, None]).reshape(nd, -1)
    return (2 * np.pi) ** 2 * h ** 6 * (2 / g.R) * (A @ B.T)


# ---------------------------------------------------------------- the N-electron secular matrix

class AveryMolecularSturmianN:
    """Avery's molecular-Sturmian secular matrix, N electrons, sigma orbitals, singlet Sigma+ configurations."""

    def __init__(self, R: float, nb: int = 4, ZA: float = 1.0, ZB: float = 1.0, n_el: int = 2,
                 kgrid: Optional[np.ndarray] = None) -> None:
        self.R, self.nb, self.ZA, self.ZB, self.n_el = R, nb, float(ZA), float(ZB), n_el
        self.one = MolecularSturmianH2(R, nb, ZA=ZA, ZB=ZB)
        self.kgrid = np.geomspace(0.03, 6.0, 160) if kgrid is None else kgrid
        self._spl: Dict[int, CubicSpline] = {}
        self._csf_cache: Dict[Occ, Tuple] = {}
        self.max_s2_resid = 0.0

    # -- one-configuration weight
    def _mu_spline(self, j: int) -> CubicSpline:
        if j not in self._spl:
            mu = np.array([k / self.one.beta_of(j, float(k)) for k in self.kgrid])
            self._spl[j] = CubicSpline(np.log(self.kgrid), mu)
        return self._spl[j]

    def _beta_spl(self, j: int, k: float) -> float:
        return k / float(self._mu_spline(j)(np.log(k)))

    def _k_of_beta_spl(self, j: int, beta: float) -> float:
        f = lambda lk: self._beta_spl(j, float(np.exp(lk))) - beta
        lo, hi = np.log(self.kgrid[0]), np.log(self.kgrid[-1])
        return float(np.exp(brentq(f, lo, hi, xtol=1e-14)))

    def config_k(self, occ: Occ, E: float) -> Tuple[float, Dict[int, float]]:
        """beta_nu and k_j per occupied orbital j: sum_j n_j k_j^2 = -2E, beta_j(k_j) = beta_nu (exact)."""
        cnt = Counter(occ)
        orbs = sorted(cnt)
        n = np.array([cnt[j] for j in orbs], float)
        P2 = -2 * E
        # spline guess: outer root in beta
        gfun = lambda b: float(sum(nj * self._k_of_beta_spl(j, b) ** 2 for j, nj in zip(orbs, n)) - P2)
        bl, bh = 1e-3, 50.0
        bs = np.geomspace(bl, bh, 60)
        vals = []
        for b in bs:
            try:
                vals.append(gfun(b))
            except ValueError:
                vals.append(np.nan)
        b0 = None
        for a, b, fa, fb in zip(bs[:-1], bs[1:], vals[:-1], vals[1:]):
            if np.isfinite(fa) and np.isfinite(fb) and np.sign(fa) != np.sign(fb):
                b0 = brentq(gfun, a, b, xtol=1e-14)
                break
        if b0 is None:
            raise RuntimeError(f"no beta for {occ} at E = {E}")
        k = np.array([self._k_of_beta_spl(j, b0) for j in orbs])
        # Newton polish with exact residuals, spline Jacobian
        for _ in range(40):
            bt = np.array([self.one.beta_of(j, float(kk)) for j, kk in zip(orbs, k)])
            r = np.concatenate([bt[1:] - bt[0], [np.dot(n, k ** 2) - P2]])
            if np.abs(r).max() < 1e-13:
                break
            d = np.array([(self._beta_spl(j, kk * (1 + 1e-6)) - self._beta_spl(j, kk * (1 - 1e-6))) / (2e-6 * kk)
                          for j, kk in zip(orbs, k)])
            J = np.zeros((len(orbs), len(orbs)))
            for t in range(1, len(orbs)):
                J[t - 1, 0] = -d[0]
                J[t - 1, t] = d[t]
            J[-1] = 2 * n * k
            k = k - np.linalg.solve(J, r)
        else:
            raise RuntimeError(f"Newton did not converge for {occ} at E = {E}")
        return float(np.mean(bt)), {j: float(kk) for j, kk in zip(orbs, k)}

    def coeffs(self, j: int, k: float) -> np.ndarray:
        """Orbital coefficients with a fixed sign (largest component positive): eigh's sign can flip between
        k values 1e-14 apart, which flips a configuration's sign (a gauge of T, not a change of physics)."""
        C = self.one.coeffs(j, k)
        return C * np.sign(C[np.argmax(np.abs(C))])

    def csfs(self, occ: Occ) -> Tuple:
        if occ not in self._csf_cache:
            sl, dets, C, res = singlet_csfs(occ)
            self.max_s2_resid = max(self.max_s2_resid, res)
            self._csf_cache[occ] = (sl, dets, C)
        return self._csf_cache[occ]

    def configs(self, n_orb: int, occs: Optional[Sequence[Occ]] = None) -> List[Tuple[Occ, int]]:
        """(occupation, singlet index) for every singlet CSF of the occupations (default: all)."""
        occs = occupations(n_orb, self.n_el) if occs is None else occs
        return [(o, c) for o in occs for c in range(self.csfs(o)[2].shape[1])]

    # -- matrices on one grid
    def _matrices(self, cfgs: Sequence[Tuple[Occ, int]], E: float,
                  g: ProlateGrid) -> Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
        v = -self.ZA / g.ra - self.ZB / g.rb
        occs = list(dict.fromkeys(o for o, _ in cfgs))
        info = {o: self.config_k(o, E) for o in occs}
        orb = {o: np.array([self.one.on_grid(g, info[o][1][j], self.coeffs(j, info[o][1][j]))
                            for j in self.csfs(o)[0]]) for o in occs}
        W = g.jac[None] * (2 * np.pi * (g.R / 2) ** 3) * np.outer(g.wxi, g.weta)[None]
        pos = {}
        for c, (o, i) in enumerate(cfgs):
            pos.setdefault(o, []).append((c, i))
        K = len(cfgs)
        Ov, V0, Vee = np.zeros((K, K)), np.zeros((K, K)), np.zeros((K, K))
        for ia, oa in enumerate(occs):
            A = orb[oa]
            slA, detA, CA = self.csfs(oa)
            nA = len(slA)
            soA = [spin_orbitals(d, nA) for d in detA]
            AW = A * W
            for oc in occs[ia:]:
                Bf = orb[oc]
                slC, detC, CC = self.csfs(oc)
                nC = len(slC)
                soC = [spin_orbitals(d, nC) for d in detC]
                s = np.einsum("pij,qij->pq", AW, Bf)
                vv = np.einsum("pij,qij->pq", AW * v[None], Bf)
                rho = (A[:, None] * Bf[None, :]).reshape(nA * nC, *A.shape[1:])
                G = eri_batch(g, rho).reshape(nA, nC, nA, nC)
                Mo = np.zeros((len(detA), len(detC)))
                M1, M2 = np.zeros_like(Mo), np.zeros_like(Mo)
                for x, sa in enumerate(soA):
                    for y, sc in enumerate(soC):
                        Mo[x, y], M1[x, y], M2[x, y] = lowdin(sa, sc, s, vv, G)
                o_ = CA.T @ Mo @ CC
                m1 = CA.T @ M1 @ CC
                m2 = CA.T @ M2 @ CC
                for (ca, i) in pos[oa]:
                    for (cc, j) in pos[oc]:
                        Ov[ca, cc] = Ov[cc, ca] = o_[i, j]
                        V0[ca, cc] = V0[cc, ca] = m1[i, j]
                        Vee[ca, cc] = Vee[cc, ca] = m2[i, j]
        betas = np.array([info[o][0] for o, _ in cfgs])
        return V0, Vee, betas, Ov

    def secular(self, cfgs: Sequence[Tuple[Occ, int]], E: float,
                grids: Tuple[ProlateGrid, ProlateGrid]) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
        """(T0, T', beta) at energy E; Richardson over the grid pair; Avery normalisation (eq. 12.42)."""
        p = float(np.sqrt(-2 * E))
        V0c, Vec, betas, _ = self._matrices(cfgs, E, grids[0])
        V0f, Vef, _, _ = self._matrices(cfgs, E, grids[1])
        V0, Vee = (4 * V0f - V0c) / 3, (4 * Vef - Vec) / 3
        D = np.diag(np.sqrt((2 * E / betas) / np.diag(V0)))
        return -(D @ V0 @ D) / p, -(D @ Vee @ D) / p, betas

    @staticmethod
    def top_identity(T0: np.ndarray, Tp: np.ndarray, betas: np.ndarray, p: float) -> float:
        return float(np.linalg.eigvalsh(T0 + Tp)[-1])

    @staticmethod
    def top_faithful(T0: np.ndarray, Tp: np.ndarray, betas: np.ndarray, p: float) -> float:
        N = T0 @ np.diag(betas) / p
        w = eig(T0 + Tp, N, right=False)
        w = np.real(w[np.isfinite(w) & (np.abs(np.imag(w)) < 1e-9)])
        return float(w.max())

    def solve(self, cfgs: Sequence[Tuple[Occ, int]], grids: Tuple[ProlateGrid, ProlateGrid], E0: float,
              form: str = "identity", tol: float = 1e-9, itmax: int = 30) -> Dict[str, object]:
        """Self-consistent E (secant on E = -lambda(E)^2 / 2). form = 'identity' (T B = p B) or 'faithful'
        (T B = p N B). Returns E, the entrywise 1-norms of T and N^-1 T (no identity term), and the history."""
        top = self.top_identity if form == "identity" else self.top_faithful

        def F(E: float) -> float:
            T0, Tp, b = self.secular(cfgs, E, grids)
            return -0.5 * top(T0, Tp, b, float(np.sqrt(-2 * E))) ** 2 - E

        hist = []
        x0, f0 = E0, F(E0)
        hist.append((x0, f0))
        x1 = x0 + f0
        for _ in range(itmax):
            f1 = F(x1)
            hist.append((x1, f1))
            if abs(f1) < tol:
                break
            x0, f0, x1 = x1, f1, x1 - f1 * (x1 - x0) / (f1 - f0)
        else:
            raise RuntimeError("self-consistency did not converge")
        E = x1
        p = float(np.sqrt(-2 * E))
        T0, Tp, betas = self.secular(cfgs, E, grids)
        T = T0 + Tp
        N = T0 @ np.diag(betas) / p
        return dict(K=len(cfgs), E=float(E), form=form, norm1=float(np.abs(T).sum()),
                    norm1_NinvT=float(np.abs(np.linalg.solve(N, T)).sum()),
                    condN=float(np.linalg.cond(N)), evals=len(hist),
                    hist=[(float(a), float(b)) for a, b in hist], T=T, betas=betas)
