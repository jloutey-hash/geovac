"""Standard (non-isoenergetic) configuration interaction on the two-centre Coulomb-Sturmian sigma basis.

Backing for record docs/predictions/2026-11-27_avery_lih_plateau_diag.md: is the LiH plateau of Avery's
isoenergetic form (record L2, geovac/avery_molecular_sturmian_n.py) the constraint or the orbital space?

One-particle space: the N_b two-centre Coulomb-Sturmian sigma basis of geovac/sturmian_sigma_basis.py
(n <= N_b, l < n, m = 0 on each centre, or one centre only), at ONE common scale k, canonically orthogonalised
(threshold CANON_TOL relative to lambda_max(S)).  Hamiltonian: the exact clamped-nucleus electronic Hamiltonian,
  kinetic: from the Sturmian equation (-1/2 nabla^2 + k^2/2) chi_t = (n_t k / r_{a(t)}) chi_t, so
           T_st = <chi_s| n_t k / r_{a(t)} |chi_t> - k^2/2 S_st (symmetrised), no derivatives on the grid;
  nuclear: <chi_s| -ZA/r_A - ZB/r_B |chi_t>;
  1/r12:   the Neumann expansion of the L2 grid engine (ProlateGrid; the moment step of eri_batch, chunked over
           densities so the 20-function basis fits in memory), Richardson over the same grid pair as L2.
Many-electron solver: determinant FCI in M_S = 0 (alpha/beta string factorisation), restricted to the
spin-flip-symmetric sector (C = C^T; S = 0 or 2, the lowest root is the singlet), on either the lowest n_orb
orbitals of the one-electron Hamiltonian (sub-space i) or the full span (ii); an ordinary Hermitian eigenproblem.
An RHF energy in the same basis places the numbers.
"""
from __future__ import annotations

import itertools
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np
from scipy.integrate import cumulative_trapezoid
from scipy.sparse.linalg import LinearOperator, eigsh
from scipy.special import eval_legendre

from geovac.avery_molecular_sturmian import ProlateGrid, grid_pair
from geovac.sturmian_sigma_basis import CANON_TOL, basis, radial


# ---------------------------------------------------------------- integrals on one grid

def _moments(g: ProlateGrid, rho: np.ndarray) -> np.ndarray:
    """Legendre-eta moments of a stack of m = 0 densities: (d, i, L) -- eri_batch's first step."""
    return np.einsum("dij,ij,lj->dil", rho, g.jac, g.PLe * g.weta[None, :], optimize=True)


def _eri_from_moments(g: ProlateGrid, mom_a: np.ndarray, mom_b: np.ndarray) -> np.ndarray:
    """ERI[d1, d2] from moments (identical formula to geovac.avery_molecular_sturmian_n.eri_batch)."""
    h = g.R / 2
    fP = mom_a * (g.PLx.T * g.dxi_dt[:, None])[None]
    fQ = mom_a * (g.QLx.T * g.dxi_dt[:, None])[None]
    inP = cumulative_trapezoid(fP, dx=g.dt, axis=1, initial=0.0)
    inQ = cumulative_trapezoid(fQ[:, ::-1], dx=g.dt, axis=1, initial=0.0)[:, ::-1]
    U = g.QLx.T[None] * inP + g.PLx.T[None] * inQ
    Lw = (2 * np.arange(g.Lmax + 1) + 1.0)
    A = (U * Lw[None, None, :]).reshape(mom_a.shape[0], -1)
    B = (mom_b * g.wxi[None, :, None]).reshape(mom_b.shape[0], -1)
    return (2 * np.pi) ** 2 * h ** 6 * (2 / g.R) * (A @ B.T)


class SigmaSturmianBasis:
    """N_b sigma Coulomb Sturmians at one scale k on centres A (z = -R/2) and/or B (z = +R/2)."""

    def __init__(self, R: float, k: float, nb: int = 4, ZA: float = 1.0, ZB: float = 1.0,
                 centres: str = "AB") -> None:
        self.R, self.k, self.nb, self.ZA, self.ZB = R, float(k), nb, float(ZA), float(ZB)
        labels = basis(nb)
        self.funcs = [(c, n, l) for c in centres for (n, l) in labels]
        self.m = len(self.funcs)

    def on_grid(self, g: ProlateGrid) -> np.ndarray:
        out = np.empty((self.m,) + g.ra.shape)
        for t, (c, n, l) in enumerate(self.funcs):
            r, cs = (g.ra, g.ca) if c == "A" else (g.rb, g.cb)
            out[t] = radial(n, l, self.k, r) * np.sqrt((2 * l + 1) / (4 * np.pi)) * eval_legendre(l, cs)
        return out

    def integrals_one_grid(self, g: ProlateGrid, chunk: int = 40) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
        """(S, h = T + V, eri (chemists', AO)) on one grid."""
        chi = self.on_grid(g)
        W = g.jac * (2 * np.pi * (g.R / 2) ** 3) * np.outer(g.wxi, g.weta)
        cw = chi * W[None]
        S = np.einsum("sij,tij->st", cw, chi)
        inv = np.array([1.0 / (g.ra if c == "A" else g.rb) for (c, _, _) in self.funcs])
        nk = np.array([n * self.k for (_, n, _) in self.funcs])
        Tk = np.einsum("sij,tij->st", cw, chi * inv * nk[:, None, None]) - 0.5 * self.k ** 2 * S
        v = -self.ZA / g.ra - self.ZB / g.rb
        V = np.einsum("sij,tij->st", cw * v[None], chi)
        S, Tk, V = (0.5 * (X + X.T) for X in (S, Tk, V))
        pairs = [(s, t) for s in range(self.m) for t in range(s, self.m)]
        mom = np.empty((len(pairs), g.ra.shape[0], g.Lmax + 1))
        for c0 in range(0, len(pairs), chunk):
            pp = pairs[c0:c0 + chunk]
            rho = np.array([chi[s] * chi[t] for s, t in pp])
            mom[c0:c0 + len(pp)] = _moments(g, rho)
        G = np.empty((len(pairs), len(pairs)))
        for c0 in range(0, len(pairs), chunk):
            G[c0:c0 + chunk] = _eri_from_moments(g, mom[c0:c0 + chunk], mom)
        G = 0.5 * (G + G.T)
        eri = np.empty((self.m,) * 4)
        for a, (s, t) in enumerate(pairs):
            for b, (u, w) in enumerate(pairs):
                val = G[a, b]
                for (p, q) in ((s, t), (t, s)):
                    for (r, x) in ((u, w), (w, u)):
                        eri[p, q, r, x] = val
        return S, Tk + V, eri

    def integrals(self, grids: Optional[Tuple[ProlateGrid, ProlateGrid]] = None
                  ) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
        """Richardson (4 fine - coarse) / 3 over the L2 grid pair."""
        grids = grid_pair(self.R) if grids is None else grids
        c = self.integrals_one_grid(grids[0])
        f = self.integrals_one_grid(grids[1])
        return tuple((4 * b - a) / 3 for a, b in zip(c, f))


# ---------------------------------------------------------------- orthonormal orbitals

def canonical(S: np.ndarray, tol: float = CANON_TOL) -> Tuple[np.ndarray, float, int]:
    ev, V = np.linalg.eigh(S)
    keep = ev > tol * ev[-1]
    return V[:, keep] / np.sqrt(ev[keep]), float(ev[-1] / ev[0]), int((~keep).sum())


def transform(h: np.ndarray, eri: np.ndarray, C: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
    h2 = C.T @ h @ C
    e = np.einsum("pqrs,pa->aqrs", eri, C, optimize=True)
    e = np.einsum("aqrs,qb->abrs", e, C, optimize=True)
    e = np.einsum("abrs,rc->abcs", e, C, optimize=True)
    e = np.einsum("abcs,sd->abcd", e, C, optimize=True)
    return h2, e


# ---------------------------------------------------------------- FCI (alpha/beta strings)

def _strings(n: int, ne: int) -> List[int]:
    return [sum(1 << i for i in c) for c in itertools.combinations(range(n), ne)]


def _excitation_tensor(n: int, ne: int) -> np.ndarray:
    """E[p, q, J, I] = <J| a+_p a_q |I> on ne-electron strings over n orbitals."""
    strs = _strings(n, ne)
    idx = {s: i for i, s in enumerate(strs)}
    ns = len(strs)
    E = np.zeros((n, n, ns, ns))
    for I, s in enumerate(strs):
        for q in range(n):
            if not s >> q & 1:
                continue
            sg = -1 if bin(s & ((1 << q) - 1)).count("1") % 2 else 1
            s1 = s ^ (1 << q)
            for p in range(n):
                if s1 >> p & 1:
                    continue
                sg2 = sg * (-1 if bin(s1 & ((1 << p) - 1)).count("1") % 2 else 1)
                E[p, q, idx[s1 | (1 << p)], I] = sg2
    return E


def fci_ms0(h: np.ndarray, eri: np.ndarray, n_alpha: int, nroots: int = 1,
            dense_max: int = 2500) -> Dict[str, object]:
    """Lowest spin-flip-symmetric eigenvalue(s) of the M_S = 0 FCI Hamiltonian (n_alpha = n_beta electrons).

    sigma = sum_pq k_pq E_pq C + 1/2 sum_pq E_pq G_pq,  G_pq = sum_rs (pq|rs) E_rs C,
    k_pq = h_pq - 1/2 sum_r (pr|rq), E_pq C = Ea_pq C + C Ea_pq^T (the same string set for both spins)."""
    n = h.shape[0]
    Ea = _excitation_tensor(n, n_alpha)
    ns = Ea.shape[2]
    kk = h - 0.5 * np.einsum("prrq->pq", eri)
    Ef = Ea.reshape(n * n, ns, ns)
    erim = eri.reshape(n * n, n * n)

    def apply_E(X: np.ndarray) -> np.ndarray:            # (n^2, ns, ns): E_pq X for every pq
        return Ef @ X + np.swapaxes(Ef @ X.T, 1, 2)

    def sigma(c: np.ndarray) -> np.ndarray:
        C = c.reshape(ns, ns)
        C = 0.5 * (C + C.T)
        D = apply_E(C)
        out = np.tensordot(kk.reshape(-1), D, axes=(0, 0))
        G = (erim @ D.reshape(n * n, -1)).reshape(n * n, ns, ns)
        out += 0.5 * (np.einsum("xij,xjk->ik", Ef, G, optimize=True)
                      + np.einsum("xij,xkj->ik", G, Ef, optimize=True))
        out = 0.5 * (out + out.T)
        return out.reshape(-1)

    dim = ns * ns
    if dim <= dense_max:
        Hm = np.array([sigma(e) for e in np.eye(dim)]).T
        Hm = 0.5 * (Hm + Hm.T)
        w, V = np.linalg.eigh(Hm)
        keep = np.abs(w) > 1e-8                          # drop the antisymmetric (zero) sector
        w, V = w[keep], V[:, keep]
        E0, c0 = w[:nroots], V[:, :nroots]
    else:
        op = LinearOperator((dim, dim), matvec=sigma, dtype=float)
        rng = np.random.default_rng(0)
        v0 = rng.standard_normal((ns, ns)); v0 = (v0 + v0.T).reshape(-1)
        w, V = eigsh(op, k=nroots, which="SA", v0=v0, tol=1e-12)
        o = np.argsort(w)
        E0, c0 = w[o], V[:, o]
    C = c0[:, 0].reshape(ns, ns)
    return dict(E=float(E0[0]), energies=[float(x) for x in E0], n_det=dim,
                sym_resid=float(np.abs(C - C.T).max()))


# ---------------------------------------------------------------- RHF

def rhf(h: np.ndarray, eri: np.ndarray, n_occ: int, itmax: int = 300, tol: float = 1e-11
        ) -> Dict[str, object]:
    w, C = np.linalg.eigh(h)
    E_old = 0.0
    Fs: List[np.ndarray] = []
    errs: List[np.ndarray] = []
    for it in range(itmax):
        Co = C[:, :n_occ]
        P = Co @ Co.T
        J = np.einsum("pqrs,rs->pq", eri, P)
        K = np.einsum("prqs,rs->pq", eri, P)
        F = h + 2 * J - K
        E = float(np.sum(P * (h + F)))
        err = F @ P - P @ F
        Fs.append(F); errs.append(err)
        Fs, errs = Fs[-8:], errs[-8:]
        if len(Fs) > 1:                                    # DIIS
            m = len(Fs)
            Bm = -np.ones((m + 1, m + 1)); Bm[-1, -1] = 0
            for i in range(m):
                for j in range(m):
                    Bm[i, j] = np.sum(errs[i] * errs[j])
            rhs = np.zeros(m + 1); rhs[-1] = -1
            try:
                cf = np.linalg.solve(Bm, rhs)[:m]
                F = sum(c * f for c, f in zip(cf, Fs))
            except np.linalg.LinAlgError:
                pass
        w, C = np.linalg.eigh(F)
        if abs(E - E_old) < tol and np.abs(err).max() < 1e-8:
            return dict(E=E, eps=w, C=C, iters=it)
        E_old = E
    raise RuntimeError("RHF did not converge")


# ---------------------------------------------------------------- the diagnostic

def sigma_ci(R: float, k: float, nb: int, ZA: float, ZB: float, n_el: int,
             n_orbs: Sequence[Optional[int]] = (None,), centres: str = "AB",
             grids: Optional[Tuple[ProlateGrid, ProlateGrid]] = None,
             ints: Optional[Tuple[np.ndarray, np.ndarray, np.ndarray]] = None,
             orbitals: str = "h1", canon_tol: float = 1e-8) -> Dict[str, object]:
    """Electronic energies: RHF and FCI on sub-spaces of n_orb lowest orbitals (None = full span).

    orbitals = 'h1' (one-electron Hamiltonian eigenvectors; the record's sub-space i) or 'hf' (RHF canonical).
    canon_tol: canonical-orthogonalisation threshold relative to lambda_max(S).  1e-8, not the one-electron
    CANON_TOL = 1e-12: two-electron integrals carry grid error amplified by X^4, and on H2 at cond(S) ~ 3e11 the
    1e-12 threshold returned a FCI energy of -7e5 Ha (HF unaffected) -- record ..._plateau_diag.md controls."""
    bas = SigmaSturmianBasis(R, k, nb, ZA, ZB, centres)
    S, h, eri = bas.integrals(grids) if ints is None else ints
    X, condS, ndrop = canonical(S, canon_tol)
    hx, ex = transform(h, eri, X)
    hf = rhf(hx, ex, n_el // 2)
    out: Dict[str, object] = dict(k=k, m=bas.m, n_indep=X.shape[1], condS=condS, n_dropped=ndrop,
                                  E_hf=hf["E"], fci={})
    if orbitals == "h1":
        _, U = np.linalg.eigh(hx)
    else:
        U = hf["C"]
    for no in n_orbs:
        nn = X.shape[1] if no is None else no
        h2, e2 = transform(hx, ex, U[:, :nn])
        r = fci_ms0(h2, e2, n_el // 2)
        out["fci"]["full" if no is None else str(no)] = dict(n_orb=nn, **r)
    return out
