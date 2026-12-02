"""Paper 60 sec:he_ci: the He Coulomb-Sturmian qubit Hamiltonian at equal qubit count.

Claims backed (Paper 60, paragraph "Helium CI in the two Sturmian families"):
  * the Loewdin-orthogonalized Coulomb-Sturmian Jordan-Wigner Hamiltonian (k = 1.812) has the SAME Pauli count as
    the hydrogenic encoding, 280 at n_max = 2 (Q = 10) and 14,047 at n_max = 3 (Q = 28), identity included;
  * its 1-norm, identity excluded, is 25.3 and 235 Ha (registry p8_sturmian_lambda_n2 / _n3), 2.3x and 3.2x the
    hydrogenic 10.8 / 72.6 Ha (he_n2_lambda / he_n3_lambda, backed by test_paper14_onenorm_convention);
  * 3.7x at the energy-optimal k = 1.999 at n_max = 3 (265.8 Ha, p8_sturmian_lambda_n3_kopt).

Independent route: the registry values came from a debug script that builds the FermionOperator term by term.
Here the same integrals (geovac.sturmian_solver.SturmianCI) are loaded into spin-orbital tensors and passed
through OpenFermion's InteractionOperator -> get_fermion_operator -> jordan_wigner, a different code path
(normal ordering and term collection by OpenFermion). Measured 2026-12-02: 280 / 25.3312, 14047 / 234.7945.

Wrong answers rejected (fire-tested): a count off by one term, a 1-norm moved by 1%, and the identity term
counted in the 1-norm.
"""
import warnings

import numpy as np
import pytest

openfermion = pytest.importorskip("openfermion")
from openfermion import InteractionOperator, get_fermion_operator, jordan_wigner  # noqa: E402

import geovac.sturmian_solver as ss  # noqa: E402

HE_STANDARD_LAMBDA = {2: 10.800, 3: 72.582}          # registry he_n2_lambda / he_n3_lambda
EXPECTED = {2: (280, 25.331), 3: (14047, 234.79)}


def jw_operator(h, g):
    """Spin-orbital tensors (index 2p + spin) -> compressed JW qubit operator. The ONE builder both the cost pins
    and the CI-energy check use, so the energy check guards the route that produces the pinned numbers."""
    n = h.shape[0]
    N = 2 * n
    ob = np.zeros((N, N))
    tb = np.zeros((N, N, N, N))
    for s in range(2):
        ob[s::2, s::2] = h
    for a, b, c, d in zip(*np.nonzero(g)):
        v = 0.5 * g[a, b, c, d]
        for s in range(2):
            for t in range(2):
                if 2 * a + s != 2 * b + t:
                    tb[2 * a + s, 2 * b + t, 2 * d + t, 2 * c + s] += v
    op = jordan_wigner(get_fermion_operator(InteractionOperator(0.0, ob, tb)))
    op.compress(1e-12)
    return op


def jw_from_tensors(h, g):
    """(n_terms incl. identity, lambda excl. identity) of jw_operator(h, g)."""
    op = jw_operator(h, g)
    lam = sum(abs(complex(c)) for t, c in op.terms.items() if t)
    return len(op.terms), lam


def sturmian(n_max, k):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        r = ss.SturmianCI(2, 2, n_max).solve(k=k)
    return jw_from_tensors(np.asarray(r["h1_ortho"]), np.asarray(r["eri_4d_ortho"])), r["energy"]


@pytest.mark.parametrize("n_max", [2, 3])
def test_sturmian_pauli_count_and_one_norm(n_max):
    (count, lam), _ = sturmian(n_max, 1.812)
    want_count, want_lam = EXPECTED[n_max]
    assert count == want_count, count
    assert abs(lam - want_lam) < 0.01, lam
    ratio = lam / HE_STANDARD_LAMBDA[n_max]
    assert round(ratio, 1) == {2: 2.3, 3: 3.2}[n_max], ratio


def test_qubit_hamiltonian_reproduces_the_ci_energy():
    """Closes the convention gap: the tensor route above uses the same index map as the registry's builder, so a
    shared convention error would pass the counts. Diagonalizing the JW operator in the two-electron sector at
    n_max = 2 must give SturmianCI's own CI energy (measured agreement 3e-15). Fire-tested (in jw_operator, the shared builder): a mis-weighted
    interaction (1.0 for 0.5) FIRES; a c<->d spin-pairing swap leaves this singlet energy unchanged and is caught
    instead by test_sturmian_pauli_count_and_one_norm."""
    from openfermion import get_sparse_operator
    from openfermion.linalg import jw_number_restrict_operator
    import scipy.sparse.linalg as sla
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        r = ss.SturmianCI(2, 2, 2).solve(k=1.812)
    h, g = np.asarray(r["h1_ortho"]), np.asarray(r["eri_4d_ortho"])
    n = h.shape[0]
    op = jw_operator(h, g)
    m = jw_number_restrict_operator(get_sparse_operator(op, n_qubits=2 * n), 2, n_qubits=2 * n)
    e0 = float(sla.eigsh(m, k=1, which="SA")[0][0])
    assert abs(e0 - float(r["energy"])) < 1e-8, (e0, r["energy"])


@pytest.mark.slow
def test_energy_optimal_k_ratio_n_max_3():
    (count, lam), e_opt = sturmian(3, 1.99907)
    assert count == 14047
    assert abs(lam - 265.82) < 0.05, lam
    assert round(lam / HE_STANDARD_LAMBDA[3], 1) == 3.7
    for k in (1.9, 2.1):                              # 1.999 is a local minimum of the CI energy in k
        _, e = sturmian(3, k)
        assert e > e_opt, (k, e, e_opt)


def test_energy_optimal_k_n_max_2_is_not_the_common_scale():
    """sec:he_ci: the 1-norms use a common k = 1.812, which is NOT the table's energy-optimal k; at n_max = 2 that is
    1.775 (E = -2.87544, the table's -2.8754). Checks 1.775 is a local minimum and lies below E(1.812). Rejects
    1.812 being the optimum and an optimum moved by 0.03."""
    def e(k):
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            return ss.SturmianCI(2, 2, 2).solve(k=k)["energy"]
    e0 = e(1.775)
    assert e0 < e(1.745) and e0 < e(1.805), e0
    assert e0 < e(1.812) - 1e-4
    assert abs(e0 - (-2.8754)) < 1e-4, e0
