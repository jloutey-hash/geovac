"""Paper 60 sec:obstruction (fixed-S paragraph): the H2+ table with three basis functions per centre in
Avery and Avery, Hyperspherical Harmonics and Their Physical Applications (World Scientific, 2017), Ch. 8
"Shibuya-Wulfman orbitals", column a, is the fixed-R posing (Paper 60 eq:sw), not the fixed-S posing.

Written as a separate guard step (2026-11-26).  No debug/ import.  The eleven (R, column a) pairs are the
book's printed values, four decimals; column b (Koga-Matsuhashi, near exact) is kept as the reference.

Wrong answers rejected:
(1) "the table is the fixed-S Shibuya-Wulfman eigenproblem of the same chapter": on the same basis that posing
    misses every printed value by more than 3e-3 Ha (the smallest miss, at R = 0.1, is 3.8e-3);
(2) "the solver is merely close": every fixed-R value must round to the printed four decimals within one unit
    in the last place (|diff| <= 1.2e-4), and stay above the near-exact column b (variational from above);
(3) a basis of the wrong size: N = 3 (six functions per centre) must miss the printed column by more than one
    unit at some R, so the match pins three functions per centre.
"""
import pytest

from geovac.sturmian_sigma_basis import galerkin_energy, kernel_energy

TABLE = [(0.1, -1.9782, -1.978242014), (0.2, -1.9285, -1.928620275), (0.4, -1.8001, -1.800754051),
         (0.6, -1.6703, -1.671484711), (0.8, -1.5531, -1.554480093), (1.0, -1.4503, -1.451786313),
         (2.0, -1.1018, -1.102634214), (3.0, -0.9100, -0.910896197), (4.0, -0.7948, -0.796084884),
         (6.0, -0.6776, -0.678635715), (8.0, -0.6272, -0.627570389)]
N_BOOK = 2   # n <= 2, l < n, m = 0: 1s, 2s, 2p0 = three functions per centre


@pytest.mark.parametrize("R,a,b", TABLE)
def test_fixed_R_posing_reproduces_the_printed_column(R, a, b):
    e = galerkin_energy(N_BOOK, R)
    assert abs(e - a) <= 1.2e-4, (R, e, a)
    assert e > b, (R, e, b)


@pytest.mark.parametrize("R,a,b", TABLE)
def test_fixed_S_posing_does_not_reproduce_it(R, a, b):
    miss = kernel_energy(N_BOOK, R) - a
    assert 3e-3 < miss < 0.16, (R, miss)      # the paper's stated range, 4e-3 to 0.15 Ha


def test_the_match_pins_three_functions_per_centre():
    misses = [abs(galerkin_energy(3, R) - a) for R, a, _ in TABLE]
    assert max(misses) > 1.2e-4, misses
