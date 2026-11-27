"""Guards for record docs/predictions/2026-11-27_avery_lih_plateau_diag.md (geovac/sturmian_sigma_ci.py):
standard CI on the N_b two-centre Coulomb-Sturmian sigma basis at one scale k.

Wrong answers excluded:
  * an FCI engine with a wrong sign, phase or two-body factor (Fock-space brute force disagrees);
  * a wrong kinetic/nuclear/1/r12 integral (Li+ disagrees with sturmian_solver.SturmianCI, whose integrals are
    analytic one-body + Slater R^k, an independent route);
  * an H2 energy below the sigma-only limit or HF below the HF limit (variational floors; the canonical threshold
    1e-12 produced -7e5 Ha at k = 1.2);
  * a moved sub-space (i) LiH energy (pin), and the SPACE reading (within 20 mHa of Avery's n_orb = 6 energy).
"""
import itertools

import numpy as np
import pytest

from geovac.sturmian_sigma_ci import fci_ms0, sigma_ci

R_LIH = 3.015
AVERY6_IDENTITY = -7.94508          # record L2, n_orb = 6, total energy
H2_SIGMA_LIMIT = -1.161304          # Paper 12 sigma-only (j,l) = (3,3), R = 1.4011
H2_HF_LIMIT = -1.133630


def _fock_space_lowest_even(h, e, n):
    ns, dim = 2 * n, 2 ** (2 * n)

    def ann(j):
        M = np.zeros((dim, dim))
        for s in range(dim):
            if s >> j & 1:
                M[s ^ (1 << j), s] = (-1) ** bin(s & ((1 << j) - 1)).count("1")
        return M
    a = [ann(j) for j in range(ns)]
    H = np.zeros((dim, dim))
    for p, q in itertools.product(range(ns), repeat=2):
        if p // n == q // n:
            H += h[p % n, q % n] * a[p].T @ a[q]
    for p, q, r, s in itertools.product(range(ns), repeat=4):
        if p // n == q // n and r // n == s // n:
            H += 0.5 * e[p % n, q % n, r % n, s % n] * a[p].T @ a[r].T @ a[s] @ a[q]
    lo = (1 << n) - 1
    sel = [s for s in range(dim) if bin(s & lo).count("1") == 2 and bin(s >> n).count("1") == 2]
    Sp = sum(a[j].T @ a[j + n] for j in range(n))
    Sz = 0.5 * sum(a[j].T @ a[j] - a[j + n].T @ a[j + n] for j in range(n))
    S2 = (Sp.T @ Sp + Sz @ Sz + Sz)[np.ix_(sel, sel)]
    w, V = np.linalg.eigh(H[np.ix_(sel, sel)])
    s2 = np.array([V[:, i] @ S2 @ V[:, i] for i in range(len(w))])
    return float(w[(np.abs(s2) < 1e-6) | (np.abs(s2 - 6) < 1e-6)][0])


def test_fci_engine_matches_fock_space():
    rng = np.random.default_rng(3)
    n = 4
    h = rng.standard_normal((n, n)); h = h + h.T
    A = rng.standard_normal((n, n, n, n))
    e = A + A.transpose(1, 0, 2, 3); e = e + e.transpose(0, 1, 3, 2); e = e + e.transpose(2, 3, 0, 1)
    assert abs(fci_ms0(h, e, 2)["E"] - _fock_space_lowest_even(h, e, n)) < 1e-10


def test_liplus_matches_independent_sturmian_ci():
    from geovac.sturmian_solver import SturmianCI
    k = 3.0
    ci = SturmianCI(3, 2, 2)
    ci.states = [s for s in ci.states if s[2] == 0]
    ci.n_spatial = len(ci.states); ci.n_sp = 2 * ci.n_spatial
    ci.sd_basis = list(itertools.combinations(range(ci.n_sp), 2)); ci.n_sd = len(ci.sd_basis)
    ci._sd_index = {sd: i for i, sd in enumerate(ci.sd_basis)}
    ref = float(ci.solve(k)["energy"])
    ours = sigma_ci(R_LIH, k, 2, 3, 0, 2, centres="A")["fci"]["full"]["E"]
    assert abs(ours - ref) < 5e-5          # measured 5.8e-6 (SturmianCI's trapezoid R^k)
    assert abs(ours - (-7.234798676)) < 1e-6


@pytest.mark.parametrize("k", [1.2, 1.4])
def test_h2_variational_floors(k):
    r = sigma_ci(1.4, k, 4, 1, 1, 2)
    E_hf, E_fci = r["E_hf"] + 1 / 1.4, r["fci"]["full"]["E"] + 1 / 1.4
    assert H2_HF_LIMIT < E_hf < H2_HF_LIMIT + 2e-4
    assert H2_SIGMA_LIMIT < E_fci < H2_SIGMA_LIMIT + 1e-3


def test_lih_subspace_i_pin_and_reading():
    r = sigma_ci(R_LIH, 1.7, 4, 3, 1, 4, n_orbs=(6,))
    vnn = 3 / R_LIH
    E_hf, E_i = r["E_hf"] + vnn, r["fci"]["6"]["E"] + vnn
    assert abs(E_hf - (-7.97112264)) < 1e-6
    assert abs(E_i - (-7.95042802)) < 1e-6
    assert abs(E_i - AVERY6_IDENTITY) < 0.020      # SPACE: within 20 mHa of Avery's n_orb = 6 energy
