"""Record docs/predictions/2026-11-27_avery_lih_L2.md: controls L2a, L2b and the ladder's first point.

geovac/avery_molecular_sturmian_n.py builds Avery's molecular-Sturmian secular matrix for N electrons with
Loewdin non-orthogonal determinant rules. The controls test it against two independent routes:
  * L2a: at N = 2 on H2 it reproduces MolecularSturmianH2 (symmetrised products, no cofactors) entry by entry,
    up to configuration signs (an eigenvector-sign gauge);
  * L2b: on LiH's 1sigma^2 2sigma^2 configuration its overlap, V0 and 1/r12 elements match an explicit
    antisymmetrised product expansion evaluated with the raw grid engine (no cofactors, no batched ERIs).
The pin fixes the measured ladder's first point (n_orb = 3, K = 6): its energy is self-consistent and its
entrywise 1-norm is the measured one.
"""
import itertools

import numpy as np
import pytest

from geovac.avery_molecular_sturmian import MolecularSturmianH2, grid_pair
from geovac.avery_molecular_sturmian_n import AveryMolecularSturmianN, occupations, singlet_csfs

R_LIH, ZA, ZB = 3.015, 3.0, 1.0


def test_l2a_two_electron_h2_matches_homonuclear_code():
    h2 = MolecularSturmianH2(1.4, 3)
    nn = AveryMolecularSturmianN(1.4, nb=3, ZA=1, ZB=1, n_el=2)
    g = grid_pair(1.4)
    E = -1.86
    cfgs = h2.configs(4)
    T0a, Tpa, ba = h2.secular(cfgs, E, g)
    T0b, Tpb, bb = nn.secular([((i, j), 0) for (i, j) in cfgs], E, g)
    Ta, Tb = T0a + Tpa, T0b + Tpb
    assert np.all(np.abs(Ta[0]) > 1e-3)
    sg = np.sign(Ta[0] / Tb[0])
    D = np.diag(sg)
    assert np.abs(T0a - D @ T0b @ D).max() < 1e-10
    assert np.abs(Tpa - D @ Tpb @ D).max() < 1e-10
    assert np.abs(ba - bb).max() < 1e-10


def _direct_closed(g, a, b, v):
    fs = {0: a, 1: b}
    psi = [(+1, (0, 1)), (-1, (1, 0))]
    terms = [(c1 * c2, t1 + t2) for (c1, t1), (c2, t2) in itertools.product(psi, psi)]
    ov = {(x, y): g.integrate(fs[x] * fs[y]) for x in (0, 1) for y in (0, 1)}
    vv = {(x, y): g.integrate(fs[x] * v * fs[y]) for x in (0, 1) for y in (0, 1)}
    er = {key: g.eri(fs[key[0]] * fs[key[1]], fs[key[2]] * fs[key[3]])
          for key in itertools.product((0, 1), repeat=4)}
    S = V = G = 0.0
    for (c, f), (cp, h) in itertools.product(terms, terms):
        o = [ov[(f[e], h[e])] for e in range(4)]
        S += c * cp * np.prod(o)
        for e in range(4):
            V += c * cp * vv[(f[e], h[e])] * np.prod([o[x] for x in range(4) if x != e])
        for e, ff in itertools.combinations(range(4), 2):
            G += c * cp * er[(f[e], h[e], f[ff], h[ff])] * np.prod([o[x] for x in range(4) if x not in (e, ff)])
    return np.array([S, V, G]) / 4


def test_l2b_lih_closed_shell_lowdin_matches_direct_expansion():
    nn = AveryMolecularSturmianN(R_LIH, nb=4, ZA=ZA, ZB=ZB, n_el=4)
    E, occ = -9.0, (0, 0, 1, 1)
    low, dire = [], []
    for g in grid_pair(R_LIH):
        V0, Vee, _, Ov = nn._matrices([(occ, 0)], E, g)
        _, ks = nn.config_k(occ, E)
        a = nn.one.on_grid(g, ks[0], nn.coeffs(0, ks[0]))
        b = nn.one.on_grid(g, ks[1], nn.coeffs(1, ks[1]))
        low.append(np.array([Ov[0, 0], V0[0, 0], Vee[0, 0]]))
        dire.append(_direct_closed(g, a, b, -ZA / g.ra - ZB / g.rb))
    lo, di = (4 * low[1] - low[0]) / 3, (4 * dire[1] - dire[0]) / 3
    assert np.abs(lo - di).max() < 1e-8
    assert abs(di[2]) > 1.0  # the 1/r12 element is not trivially zero


def test_config_weight_sums_orbital_energies_to_E():
    nn = AveryMolecularSturmianN(R_LIH, nb=4, ZA=ZA, ZB=ZB, n_el=4)
    E = -8.9
    for occ in [(0, 0, 1, 1), (0, 0, 1, 2), (0, 1, 2, 2)]:
        beta, ks = nn.config_k(occ, E)
        cnt = {j: occ.count(j) for j in set(occ)}
        assert abs(sum(-0.5 * cnt[j] * ks[j] ** 2 for j in ks) - E) < 1e-11
        for j in ks:
            assert abs(nn.one.beta_of(j, ks[j]) - beta) < 1e-11


def test_singlet_counts_and_spin():
    # Weyl dimension of N = 4, S = 0 in n orbitals: 6, 20, 50, 105 for n = 3..6
    for n, K in ((3, 6), (4, 20), (5, 50), (6, 105)):
        tot = 0
        for o in occupations(n, 4):
            _, _, C, res = singlet_csfs(o)
            assert res < 1e-12
            tot += C.shape[1]
        assert tot == K


@pytest.mark.slow
def test_ladder_first_point_pin():
    """n_orb = 3 (K = 6), identity form: E self-consistent; ||T||_1 as measured (debug/data/lih_L2.json)."""
    E_pin, norm_pin = -8.703613180700593, 22.602575731090493
    nn = AveryMolecularSturmianN(R_LIH, nb=4, ZA=ZA, ZB=ZB, n_el=4)
    cf = nn.configs(3)
    assert len(cf) == 6
    T0, Tp, _ = nn.secular(cf, E_pin, grid_pair(R_LIH))
    lam = float(np.linalg.eigvalsh(T0 + Tp)[-1])
    assert abs(-0.5 * lam ** 2 - E_pin) < 1e-8
    assert abs(np.abs(T0 + Tp).sum() - norm_pin) < 1e-7
