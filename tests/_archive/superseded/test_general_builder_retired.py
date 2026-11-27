"""
ARCHIVED 2026-11-26 (superseded; CLAUDE.md sec. 14).
Origin: tests/test_general_builder.py (TestH2BondPairGeneralBuilder, TestHeGeneralBuilder,
and the skipped methods TestBeH2GeneralBuilder::test_h1_match, TestMolecularSpec::test_h2_bond_pair_spec_blocks,
test_he_spec_blocks, test_lih_pk_override).
Skip reasons (each block keeps its own @pytest.mark.skip reason): h2_bond_pair_spec / he_spec retired;
legacy build_composed_beh2 uses placeholder PK differing ~5 percent from the ab initio PK; hydride_spec
no longer accepts A_pk/B_pk. Method blocks are shown indented as they were inside their live classes
and are NOT runnable standalone; the two classes are, modulo the retired factories (None below).
"""
import numpy as np
import pytest

from geovac.composed_qubit import build_composed_hamiltonian, build_composed_beh2
from geovac.molecular_spec import lih_spec, beh2_spec

build_h2_bond_pair = None
h2_bond_pair_spec = None
he_spec = None


@pytest.mark.skip(
    reason="h2_bond_pair_spec and build_h2_bond_pair were retired; the H2 bond "
           "pair is now built via build_composed_hamiltonian with the inline "
           "MolecularSpec from the global tapering sprint. test_h2_bond_pair_qubit.py "
           "covers the production path."
)
class TestH2BondPairGeneralBuilder:
    """Verify H2 bond pair general builder reproduces the hardcoded builder.

    SUPERSEDED — h2_bond_pair_spec retired.
    """

    @pytest.fixture(scope='class')
    def results(self):
        old = build_h2_bond_pair(max_n=2, R=1.4, verbose=False)
        spec = h2_bond_pair_spec(max_n=2, R=1.4)
        new = build_composed_hamiltonian(spec, pk_in_hamiltonian=True, verbose=False)
        return old, new

    def test_qubit_count(self, results):
        old, new = results
        assert old['Q'] == new['Q'] == 10

    def test_pauli_count(self, results):
        old, new = results
        assert old['N_pauli'] == new['N_pauli'] == 112

    def test_h1_match(self, results):
        old, new = results
        np.testing.assert_allclose(old['h1'], new['h1'], atol=1e-14)

    def test_eri_match(self, results):
        old, new = results
        np.testing.assert_allclose(old['eri'], new['eri'], atol=1e-14)

    def test_nuclear_repulsion_match(self, results):
        old, new = results
        assert abs(old['nuclear_repulsion'] - new['nuclear_repulsion']) < 1e-12


@pytest.mark.skip(
    reason="he_spec was retired from composed_qubit; He is built directly via "
           "the VQE benchmark (build_geovac_he in vqe_benchmark.py) or via the "
           "atomic LatticeIndex path."
)
class TestHeGeneralBuilder:
    """Verify He general builder produces expected Pauli count.

    SUPERSEDED — he_spec retired.
    """

    @pytest.fixture(scope='class')
    def result(self):
        spec = he_spec(max_n=2)
        return build_composed_hamiltonian(spec, pk_in_hamiltonian=True, verbose=False)

    def test_qubit_count(self, result):
        assert result['Q'] == 10

    def test_pauli_count(self, result):
        # He via the composed pipeline (single block Z=2, no nuclear repulsion)
        # gives 112 Pauli terms -- different from VQE benchmark's 120 which
        # uses a different code path (build_geovac_he in vqe_benchmark.py).
        assert result['N_pauli'] == 112


class _RetiredMethods:
    """Container for retired methods (not collected: leading underscore)."""

    @pytest.mark.skip(
        reason="Intentional PK convention difference: legacy "
               "build_composed_beh2 uses Z^2-scaled placeholder PK "
               "(A=12.32, B=12.44 from Li2+) while the production "
               "build_composed_hamiltonian path uses ab initio PK "
               "(A=13.01, B=12.53) from Paper 17 / Track BI. "
               "Diagonals diverge by ~5% on bond-Be entries; with "
               "matching PK params the builders agree bit-identically. "
               "The legacy builder is deprecated (DeprecationWarning "
               "since v2.8.0) and preserved only as a backward-compat "
               "shim for external callers."
    )
    def test_h1_match(self, results):
        old, new = results
        np.testing.assert_allclose(old['h1'], new['h1'], atol=1e-14)

    @pytest.mark.skip(reason="h2_bond_pair_spec retired; see TestH2BondPairGeneralBuilder note")
    def test_h2_bond_pair_spec_blocks(self):
        spec = h2_bond_pair_spec()
        assert spec.name == 'H2'

    @pytest.mark.skip(reason="he_spec retired; see TestHeGeneralBuilder note")
    def test_he_spec_blocks(self):
        spec = he_spec()
        assert spec.name == 'He'

    @pytest.mark.skip(
        reason="hydride_spec() no longer accepts A_pk/B_pk overrides; PK values "
               "come from atomic_classifier (CLAUDE.md §6 atomic_classifier path)."
    )
    def test_lih_pk_override(self):
        spec = lih_spec(A_pk=10.0, B_pk=11.0)
        assert spec.blocks[1].pk_A == 10.0
        assert spec.blocks[1].pk_B == 11.0
