r"""Per-rate-pair V_ee X-table for two-block radial exponents (prolate H2 basis).

Backs Paper 12's two-block radial-exponent V_ee generalization through
``tests/test_paper12_multiexp_xtable.py``: at c1 == c2 the table reduces term for
term to ``prolate_recondition._build_Xtab_mp``; at c1 != c2 an entry matches a
direct 2D quadrature of the Neumann kernel (``_x_entry_quad``); and
X^{(c1,c2)}[P1][P2] == X^{(c2,c1)}[P2][P1].

Promoted verbatim (type hints and this docstring added; no change to any
computation) from ``debug/multiexp_vee_xtable.py`` (``pair_rates``,
``_rate_pairs``, ``build_Xtab_rated``, ``_vee_shapes``, ``_x_entry_quad``,
``vee_multi``) and ``debug/multiexp_overlap_poc.py`` (``alpha_of_split``); both
remain in place as the sprint record, with the derivation of the rate
assignment in the former's module docstring.
"""
from __future__ import annotations

import time
from typing import Callable, Dict, List, Optional, Sequence, Tuple

import mpmath as mp
import numpy as np

from geovac import neumann_vee_general_m as ngm
from geovac import prolate_recondition as pr


def alpha_of_split(j_split: int, a1: float, a2: float) -> Callable[[int], float]:
    """Two-block radial exponent: degree j <= j_split gets a1, above it a2.

    Higher polynomial degree reaches further out in xi, so the diffuse block is
    expected to want the SMALLER exponent (a2 < a1).  Same function count as the
    single-exponent basis -- this reshuffles exponents rather than adding
    functions, mirroring the Li per-shell-lambda measurement, which was taken "at
    the same function count".
    """
    def f(j: int) -> float:
        return a1 if j <= j_split else a2
    return f


def pair_rates(fns: Sequence[pr.ProductFn],
               alpha_of: Callable[[int], float]) -> List[float]:
    """The DISTINCT pair rates appearing in the basis, sorted.

    Electron 1 of a (bra, ket) pair decays at alpha_of(j_bra) + alpha_of(j_ket)
    and electron 2 at alpha_of(k_bra) + alpha_of(k_ket), independently.  Mirrors
    `multiexp_overlap_poc._rate_tables`' keying exactly -- float keys are exact
    here because each rate is a sum of two basis inputs.
    """
    rates = set()
    for bi in fns:
        for bj in fns:
            rates.add(alpha_of(bi.j) + alpha_of(bj.j))
            rates.add(alpha_of(bi.k) + alpha_of(bj.k))
    return sorted(rates)


def _rate_pairs(rates: Sequence[float]) -> List[Tuple[float, float]]:
    """Unordered rate pairs to BUILD; mirrors come free by transpose."""
    return [(rates[i], rates[jj])
            for i in range(len(rates)) for jj in range(i, len(rates))]


# ---------------------------------------------------------------------------
# the per-rate-pair X-table
# ---------------------------------------------------------------------------
def build_Xtab_rated(ms_pairs: List[Tuple[int, int]], l_neumann: int, p_max: int,
                     rates: Sequence[float], l_caps: Dict[Tuple[int, int], int],
                     verbose: bool = False
                     ) -> Dict[Tuple[float, float, int, int, int], List[List[mp.mpf]]]:
    """X_l^{m,s}(P1,P2) for every ORDERED rate pair, keyed (c1, c2, l, m, s).

    c1 is the electron-1 (P-side) pair rate, c2 the electron-2 (Q-side) one.  At
    c1 == c2 this reduces term-for-term to `pr._build_Xtab_mp` at that rate.

    Off-diagonal pairs are built once and their mirror filled by transpose, using
    X^{(c1,c2)}[P1][P2] == X^{(c2,c1)}[P2][P1].
    """
    Xtab: Dict[Tuple[float, float, int, int, int], List[List[mp.mpf]]] = {}
    for (r1, r2) in _rate_pairs(list(rates)):
        c1, c2 = mp.mpf(r1), mp.mpf(r2)
        c_sum = c1 + c2
        sym = (r1 == r2)
        for (m, s) in ms_pairs:
            l_hi = min(l_neumann, l_caps[(m, s)])
            if l_hi < m:
                continue
            deg_extra = p_max + 2 * s + (l_hi - m)
            p_corr_max = p_max + deg_extra
            n_mono = p_max + 2 * s + (l_hi - m) + 2
            # P side carries c1, Q side c2; the IBP tail lands at the SUM rate.
            Amono1 = ngm._mono_moments(c1, n_mono)
            Bc2 = ngm._B_table(m, s, l_hi, p_max, c2)
            Bsum = ngm._B_table(m, s, l_hi, p_corr_max, c_sum)
            if not sym:
                Amono2 = ngm._mono_moments(c2, n_mono)
                Bc1 = ngm._B_table(m, s, l_hi, p_max, c1)
            for l in range(m, l_hi + 1):
                Wf = {P: [mp.mpf(w) for w in ngm._W_poly(l, m, s, P)]
                      for P in range(p_max + 1)}
                Av1 = [ngm._A_moment(l, m, s, P, Amono1) for P in range(p_max + 1)]
                mat = [[mp.mpf(0)] * (p_max + 1) for _ in range(p_max + 1)]
                if sym:
                    # c1 == c2: I2 is I1 under P1<->P2, so the triangle is valid
                    # and this is exactly today's production expression.
                    for P1 in range(p_max + 1):
                        for P2 in range(P1, p_max + 1):
                            I1 = (Av1[P1] * Bc2[(l, P2)]
                                  - pr._corr_mp(Wf[P1], P2, l, c1, Bsum))
                            I2 = (Av1[P2] * Bc2[(l, P1)]
                                  - pr._corr_mp(Wf[P2], P1, l, c1, Bsum))
                            mat[P1][P2] = mat[P2][P1] = I1 + I2
                else:
                    Av2 = [ngm._A_moment(l, m, s, P, Amono2)
                           for P in range(p_max + 1)]
                    for P1 in range(p_max + 1):
                        for P2 in range(p_max + 1):
                            # electron 1 at P1/rate c1 outside, electron 2 at
                            # P2/rate c2 -- and the swapped region.
                            I1 = (Av1[P1] * Bc2[(l, P2)]
                                  - pr._corr_mp(Wf[P1], P2, l, c1, Bsum))
                            I2 = (Av2[P2] * Bc1[(l, P1)]
                                  - pr._corr_mp(Wf[P2], P1, l, c2, Bsum))
                            mat[P1][P2] = I1 + I2
                Xtab[(r1, r2, l, m, s)] = mat
                if not sym:
                    Xtab[(r2, r1, l, m, s)] = [list(col) for col in zip(*mat)]
        if verbose:
            print(f"    rate pair ({r1:.4g},{r2:.4g}) done", flush=True)
    return Xtab


def _vee_shapes(fns: Sequence[pr.ProductFn], l_neumann: int
                ) -> Tuple[List[Tuple[int, int]], int, int, int, Dict[Tuple[int, int], int]]:
    """The (ms_pairs, p_max, q_max, l_neumann, l_caps) block of vee_mp, verbatim.

    ONE DELIBERATE DIVERGENCE: at l_neumann <= 0 this substitutes
    2*l_max + 4*mu_max + 10, which is what `recondition_energy` does BEFORE
    calling `vee_mp`.  `vee_mp` itself does not -- it would keep 0.  So comparing
    against `pr.vee_mp` requires passing the same POSITIVE truncation to both;
    passing 0 silently compares different physics (see :func:`f2_degenerate_vee`).
    Verified MATCH against the production block at (2,2)/(3,3)/(3,3,2)/(4,4,2).
    """
    mus = sorted(set(b.mu for b in fns))
    ms_pairs = sorted(set((m, (a + b + m) // 2) for a in mus for b in mus
                          for m in (a + b, abs(a - b)) if (a + b + m) % 2 == 0))
    s_set = sorted(set(s for (_, s) in ms_pairs))
    p_max = 2 * max(max(b.j, b.k) for b in fns) + 2 + 2 * max(s_set)
    q_max = 2 * max(max(b.l, b.m) for b in fns) + 2
    if l_neumann <= 0:
        l_neumann = 2 * max(b.l for b in fns) + 4 * max(mus) + 10
    l_neumann = min(l_neumann, q_max + 2 * max(s_set))
    ms_pairs = [(m, s) for (m, s) in ms_pairs if m <= l_neumann]
    l_caps = {(m, s): min(l_neumann, q_max + 2 * s - m) for (m, s) in ms_pairs}
    return ms_pairs, p_max, q_max, l_neumann, l_caps


# ---------------------------------------------------------------------------
# F3: a genuinely two-rate entry vs direct 2D quadrature
# ---------------------------------------------------------------------------
def _x_entry_quad(l: int, m: int, s: int, P1: int, P2: int,
                  c1: float, c2: float) -> mp.mpf:
    """X_l^{m,s}(P1,P2) at rates (c1,c2) by direct 2D mpmath quadrature.

    X = int int over the FULL quadrant of
        xi1^P1 (xi1^2-1)^s xi2^P2 (xi2^2-1)^s e^{-c1 xi1 - c2 xi2}
        x [ d^mP_l(xi_<) d^mQ_l(xi_>) ]
    i.e. the Neumann radial kernel with the smaller argument on the first kind.
    Written from the DEFINITION -- no monomial moments, no B-table, no IBP -- so
    it is independent of everything build_Xtab_rated uses.
    """
    c1m, c2m = mp.mpf(c1), mp.mpf(c2)

    def integrand(x1: mp.mpf, x2: mp.mpf) -> mp.mpf:
        w = (x1 ** P1 * (x1 * x1 - 1) ** s * x2 ** P2 * (x2 * x2 - 1) ** s
             * mp.e ** (-c1m * x1 - c2m * x2))
        if x1 < x2:
            ker = ngm._polyval(list(ngm._RP_poly(l, m)), x1) * ngm._RQ_mp(l, m, x2)
        else:
            ker = ngm._polyval(list(ngm._RP_poly(l, m)), x2) * ngm._RQ_mp(l, m, x1)
        return w * ker

    # split on the ordering boundary xi1 = xi2 so neither region sees the kink
    lo = mp.mpf(1)
    inner_hi = mp.inf
    reg_a = mp.quad(lambda x1: mp.quad(lambda x2: integrand(x1, x2),
                                       [lo, x1]), [lo, inner_hi])
    reg_b = mp.quad(lambda x1: mp.quad(lambda x2: integrand(x1, x2),
                                       [x1, inner_hi]), [lo, inner_hi])
    return reg_a + reg_b


def vee_multi(basis: Sequence[pr.ProductFn], alpha: float, R_: float,
              l_neumann: int, alpha_of: Optional[Callable[[int], float]] = None,
              verbose: bool = False) -> np.ndarray:
    """V_ee with per-pair rate dispatch.  alpha_of=None => today's single rate.

    Mirrors `pr.vee_mp` structurally; the only changes are (a) the X-table is
    rate-pair-indexed and (b) F and the gather carry the rate pair.
    """
    if alpha_of is None:
        def alpha_of(j: int) -> float:                       # noqa: E306
            return alpha

    n = len(basis)
    mus = sorted(set(b.mu for b in basis))
    m_set = sorted(set([a + b for a in mus for b in mus]
                       + [abs(a - b) for a in mus for b in mus]))
    ms_pairs, p_max, q_max, l_neumann, l_caps = _vee_shapes(basis, l_neumann)
    s_set = sorted(set(s for (_, s) in ms_pairs))

    rates = pair_rates(basis, alpha_of)
    t0 = time.time()
    Xtab = build_Xtab_rated(ms_pairs, l_neumann, p_max, rates, l_caps, verbose)
    if verbose:
        print(f"    Xtab(rated) {len(Xtab)} blocks, {len(rates)} rates "
              f"in {time.time() - t0:.0f}s", flush=True)

    Ytab: Dict[Tuple[int, int, int, int], mp.mpf] = {}
    for l in range(l_neumann + 1):
        for m in m_set:
            if m > l:
                continue
            pmpoly = list(ngm._RP_poly(l, m))
            for s in s_set:
                yp = pr._meta2(s)
                for Qq in range(q_max + 1):
                    if l > Qq + 2 * s - m or (Qq + l - m) % 2 != 0:
                        Ytab[(l, m, s, Qq)] = mp.mpf(0)
                    else:
                        Ytab[(l, m, s, Qq)] = pr._mom_eta(
                            pr._pm(pr._shift(yp, Qq), pmpoly))

    P1n = 2 * max(b.j for b in basis) + 1
    Q1n = 2 * max(b.l for b in basis) + 1
    P2n = 2 * max(b.k for b in basis) + 1
    Q2n = 2 * max(b.m for b in basis) + 1
    jac_sh = [(1, 2, 0, 2, 0), (-1, 2, 0, 0, 2), (-1, 0, 2, 2, 0), (1, 0, 2, 0, 2)]

    # which (rate1, rate2) pairs actually occur -- the full product is wasteful
    occurring = set()
    for bi in basis:
        for bj in basis:
            occurring.add((bi.mu, bj.mu,
                           alpha_of(bi.j) + alpha_of(bj.j),
                           alpha_of(bi.k) + alpha_of(bj.k)))

    Fdict: Dict[Tuple[int, int, float, float], np.ndarray] = {}
    tF = time.time()
    for (mui, muj, r1, r2) in sorted(occurring):
        S2 = mui + muj
        F = np.empty((P1n, Q1n, P2n, Q2n), object)
        for p1 in range(P1n):
            for q1 in range(Q1n):
                for p2 in range(P2n):
                    for q2 in range(Q2n):
                        tot = mp.mpf(0)
                        for m in m_set:
                            fphi = pr._phi_cec(mui, muj, m)
                            if fphi == 0 or (S2 + m) % 2 != 0:
                                continue
                            s = (S2 + m) // 2
                            mult = mp.mpf(1) if m == 0 else mp.mpf(2)
                            for l in range(max(m, 0), l_neumann + 1):
                                key = (r1, r2, l, m, s)
                                if key not in Xtab:
                                    continue
                                npre = pr._neumann_prefactor(l, m)
                                X = Xtab[key]
                                for sgn, dP1, dQ1, dP2, dQ2 in jac_sh:
                                    Pa, Qa = p1 + dP1, q1 + dQ1
                                    Pb, Qb = p2 + dP2, q2 + dQ2
                                    if Pa > p_max or Pb > p_max:
                                        continue
                                    y1 = Ytab.get((l, m, s, Qa), mp.mpf(0))
                                    if y1 == 0:
                                        continue
                                    y2 = Ytab.get((l, m, s, Qb), mp.mpf(0))
                                    if y2 == 0:
                                        continue
                                    tot += (sgn * mult * fphi * npre
                                            * X[Pa][Pb] * y1 * y2)
                        F[p1, q1, p2, q2] = tot
        Fdict[(mui, muj, r1, r2)] = F
    if verbose:
        print(f"    F tensors ({len(Fdict)}) in {time.time() - tF:.0f}s", flush=True)

    h6 = (mp.mpf(R_) / 2) ** 6
    pref = (2 / mp.mpf(R_)) * h6
    jr = np.array([b.j for b in basis])
    lr = np.array([b.l for b in basis])
    kr = np.array([b.k for b in basis])
    mr = np.array([b.m for b in basis])
    mu_arr = np.array([b.mu for b in basis])
    aj = np.array([alpha_of(b.j) for b in basis])
    ak = np.array([alpha_of(b.k) for b in basis])

    V = np.empty((n, n), object)
    for (mui, muj, r1, r2), F in Fdict.items():
        ri = np.where(mu_arr == mui)[0]
        rj = np.where(mu_arr == muj)[0]
        if len(ri) == 0 or len(rj) == 0:
            continue
        rate1 = aj[ri][:, None] + aj[rj][None, :]
        rate2 = ak[ri][:, None] + ak[rj][None, :]
        sel = (rate1 == r1) & (rate2 == r2)
        if not sel.any():
            continue
        p1 = jr[ri][:, None] + jr[rj][None, :]
        q1 = lr[ri][:, None] + lr[rj][None, :]
        p2 = kr[ri][:, None] + kr[rj][None, :]
        q2 = mr[ri][:, None] + mr[rj][None, :]
        blk = F[p1, q1, p2, q2] * pref
        sub = V[np.ix_(ri, rj)]
        sub = np.where(sel, blk, sub)
        V[np.ix_(ri, rj)] = sub
    return V
