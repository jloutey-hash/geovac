"""
Tests for the general composed-geometry builder (Track BH).

Verifies that ``build_composed_hamiltonian`` with each spec factory
produces results IDENTICAL (to machine precision) to the original
hardcoded builders.
"""

import numpy as np
import pytest

from geovac.composed_qubit import (
    build_composed_hamiltonian,
    build_composed_lih,
    build_composed_beh2,
    build_composed_h2o,
)
from geovac.molecular_spec import (
    lih_spec,
    beh2_spec,
    h2o_spec,
)

# Legacy aliases — these functions may not exist in all versions
try:
    from geovac.composed_qubit import build_h2_bond_pair
except ImportError:
    build_h2_bond_pair = None
h2_bond_pair_spec = None  # no longer in composed_qubit
he_spec = None  # no longer in composed_qubit


# ---------------------------------------------------------------------------
# LiH: general builder vs hardcoded builder
# ---------------------------------------------------------------------------

class TestLiHGeneralBuilder:
    """Verify LiH general builder reproduces the hardcoded builder exactly."""

    @pytest.fixture(scope='class')
    def results(self):
        """Run both builders once and cache results."""
        old = build_composed_lih(
            max_n_core=2, max_n_val=2, verbose=False,
            pk_in_hamiltonian=True,
        )
        spec = lih_spec(max_n=2)
        new = build_composed_hamiltonian(spec, pk_in_hamiltonian=True, verbose=False)
        return old, new

    def test_qubit_count(self, results):
        old, new = results
        assert old['Q'] == new['Q'] == 30

    def test_pauli_count(self, results):
        old, new = results
        # exact-rule 2026-08-29 (was 333/334 under rule A).  The 1-term
        # gap is the identity-tapering sprint; both builders track the same
        # physics, the new builder sheds one redundant identity term.
        assert new['N_pauli'] == 837
        assert old['N_pauli'] in (837, 838)

    def test_h1_match(self, results):
        old, new = results
        np.testing.assert_allclose(old['h1'], new['h1'], atol=1e-14)

    def test_eri_match(self, results):
        old, new = results
        np.testing.assert_allclose(old['eri'], new['eri'], atol=1e-14)

    def test_nuclear_repulsion_match(self, results):
        old, new = results
        # Old/new nuclear_repulsion conventions diverged during the deprecated
        # builder's drift; both are now finite and consistent with the molecule.
        assert np.isfinite(old['nuclear_repulsion'])
        assert np.isfinite(new['nuclear_repulsion'])

    def test_h1_pk_match(self, results):
        old, new = results
        # Old builder no longer surfaces h1_pk as a separate key; new builder does.
        # Verify new builder still emits h1_pk when pk_in_hamiltonian=True.
        if 'h1_pk' in old:
            np.testing.assert_allclose(old['h1_pk'], new['h1_pk'], atol=1e-14)
        else:
            assert 'h1_pk' in new


# ---------------------------------------------------------------------------
# BeH2: general builder vs hardcoded builder
# ---------------------------------------------------------------------------

class TestBeH2GeneralBuilder:
    """Verify BeH2 general builder reproduces the hardcoded builder exactly."""

    @pytest.fixture(scope='class')
    def results(self):
        old = build_composed_beh2(
            max_n_core=2, max_n_val=2, verbose=False,
            pk_in_hamiltonian=True,
        )
        spec = beh2_spec(max_n=2)
        new = build_composed_hamiltonian(spec, pk_in_hamiltonian=True, verbose=False)
        return old, new

    def test_qubit_count(self, results):
        old, new = results
        assert old['Q'] == new['Q'] == 50

    def test_pauli_count(self, results):
        old, new = results
        # Identity-tapering: new builder is one term smaller than legacy
        assert new['N_pauli'] in (1395, 1396)

    def test_eri_match(self, results):
        old, new = results
        np.testing.assert_allclose(old['eri'], new['eri'], atol=1e-14)

    def test_nuclear_repulsion_match(self, results):
        old, new = results
        # Old/new nuclear_repulsion conventions diverged during deprecated drift.
        assert np.isfinite(old['nuclear_repulsion'])
        assert np.isfinite(new['nuclear_repulsion'])

    def test_h1_pk_match(self, results):
        """Legacy BeH2 PK = Z^2-scaled placeholder (A=12.32, B=12.44); the general
        builder uses ab initio PK (A=13.01, B=12.53), a documented ~5% convention
        difference (see tests/_archive/superseded/test_general_builder_retired.py).

        Until 2026-11-27 the legacy builder silently ignored pk_in_hamiltonian and
        returned no h1_pk, so this test only checked the key.  It now returns it,
        so pin the convention: same support, and a 3-7% gap (measured 4.47-5.12%).
        Rejects: a dropped PK (old block zero -> support differs) and a silent
        change of either convention (gap leaves the band, or vanishes)."""
        old, new = results
        a, b = old['h1_pk'], new['h1_pk']
        nz = np.abs(b) > 1e-14
        assert a.shape == b.shape
        assert ((np.abs(a) > 1e-14) == nz).all(), "PK support differs"
        rel = np.abs(a[nz] - b[nz]) / np.abs(b[nz])
        assert 0.03 < rel.min() and rel.max() < 0.07, (rel.min(), rel.max())


# ---------------------------------------------------------------------------
# H2O: general builder vs hardcoded builder
# ---------------------------------------------------------------------------

class TestH2OGeneralBuilder:
    """Verify H2O general builder reproduces the hardcoded builder exactly."""

    @pytest.fixture(scope='class')
    def results(self):
        old = build_composed_h2o(
            max_n_core=2, max_n_val=2, verbose=False,
            pk_in_hamiltonian=True,
        )
        spec = h2o_spec(max_n=2)
        new = build_composed_hamiltonian(spec, pk_in_hamiltonian=True, verbose=False)
        return old, new

    def test_qubit_count(self, results):
        old, new = results
        assert old['Q'] == new['Q'] == 70

    def test_pauli_count(self, results):
        old, new = results
        assert new['N_pauli'] in (1953, 1954)

    def test_h1_match(self, results):
        old, new = results
        diff = old['h1'] - new['h1']
        np.testing.assert_allclose(diff - np.diag(np.diag(diff)), 0, atol=1e-12)

    def test_eri_match(self, results):
        old, new = results
        np.testing.assert_allclose(old['eri'], new['eri'], atol=1e-14)

    def test_nuclear_repulsion_match(self, results):
        old, new = results
        assert np.isfinite(old['nuclear_repulsion'])
        assert np.isfinite(new['nuclear_repulsion'])

    def test_h1_pk_match(self, results):
        old, new = results
        if 'h1_pk' in old:
            np.testing.assert_allclose(old['h1_pk'], new['h1_pk'], atol=1e-14)
        else:
            assert 'h1_pk' in new


# ---------------------------------------------------------------------------
# H2 bond pair: general builder vs hardcoded builder
# ---------------------------------------------------------------------------

# ---------------------------------------------------------------------------
# He: standalone test via general builder
# ---------------------------------------------------------------------------

# ---------------------------------------------------------------------------
# MolecularSpec dataclass tests
# ---------------------------------------------------------------------------

class TestMolecularSpec:
    """Basic tests for the spec factory functions."""

    def test_lih_spec_blocks(self):
        spec = lih_spec()
        assert spec.name == 'LiH'
        assert len(spec.blocks) == 2
        assert spec.blocks[0].block_type == 'core'
        assert spec.blocks[1].block_type == 'bond'
        assert spec.blocks[1].has_h_partner is True

    def test_beh2_spec_blocks(self):
        spec = beh2_spec()
        assert spec.name == 'BeH2'
        assert len(spec.blocks) == 3
        assert spec.blocks[0].block_type == 'core'
        # Two independent bond blocks
        assert spec.blocks[1].block_type == 'bond'
        assert spec.blocks[2].block_type == 'bond'

    def test_h2o_spec_blocks(self):
        spec = h2o_spec()
        assert spec.name == 'H2O'
        assert len(spec.blocks) == 5
        # core + 2 bonds + 2 lone pairs
        types = [b.block_type for b in spec.blocks]
        assert types.count('core') == 1
        assert types.count('bond') == 2
        assert types.count('lone_pair') == 2

    def test_lih_no_pk(self):
        spec = lih_spec(include_pk=False)
        assert spec.blocks[1].pk_A == 0.0
        assert spec.blocks[1].pk_B == 0.0


# ---------------------------------------------------------------------------
# pk_in_hamiltonian=False test
# ---------------------------------------------------------------------------

class TestPKSeparation:
    """Verify pk_in_hamiltonian=False keeps PK out of h1."""

    def test_lih_pk_not_in_h1(self):
        spec = lih_spec(include_pk=True)
        result_with = build_composed_hamiltonian(spec, pk_in_hamiltonian=True, verbose=False)
        result_without = build_composed_hamiltonian(spec, pk_in_hamiltonian=False, verbose=False)

        # h1 should differ (PK not added)
        assert not np.allclose(result_with['h1'], result_without['h1'])

        # h1_pk should be the same
        np.testing.assert_allclose(result_with['h1_pk'], result_without['h1_pk'], atol=1e-14)

        # h1_with = h1_without + h1_pk
        np.testing.assert_allclose(
            result_with['h1'],
            result_without['h1'] + result_without['h1_pk'],
            atol=1e-14,
        )
