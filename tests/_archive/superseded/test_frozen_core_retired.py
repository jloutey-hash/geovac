"""
ARCHIVED 2026-11-26 (superseded; CLAUDE.md sec. 14).
Origin: tests/test_frozen_core.py (TestFromMolecular, TestPESScan)
Skip reasons (each block below carries its own @pytest.mark.skip reason):
FrozenCoreLatticeIndex.from_molecular depends on the retired LCAO MolecularLatticeIndex (raises NotImplementedError).
Moved out of the live file because the skip was unconditional. Not collected by default.
"""
import numpy as np
import pytest

@pytest.mark.skip(
    reason="FrozenCoreLatticeIndex.from_molecular depends on MolecularLatticeIndex "
           "(LCAO molecular FCI), which was retired during the natural-geometry "
           "migration; from_molecular now raises NotImplementedError. See "
           "CLAUDE.md §3 LCAO entry. Molecular frozen-core work belongs in the "
           "natural-geometry stack (composed_diatomic, balanced_coupled)."
)
class TestFromMolecular:
    """Test the from_molecular convenience constructor.

    SUPERSEDED — the convenience constructor's MolecularLatticeIndex backend is gone.
    """

    def test_from_molecular_lih(self):
        from geovac.frozen_core import FrozenCoreLatticeIndex
        fc = FrozenCoreLatticeIndex.from_molecular(
            Z_A=3, Z_B=1, nmax_A=3, nmax_B=3,
            R=3.015, n_core_A=2, n_core_B=0,
        )
        assert fc.n_frozen_el == 2

    def test_from_molecular_odd_core_raises(self):
        from geovac.frozen_core import FrozenCoreLatticeIndex
        with pytest.raises(ValueError, match="even"):
            FrozenCoreLatticeIndex.from_molecular(
                Z_A=3, Z_B=1, nmax_A=3, nmax_B=3,
                R=3.015, n_core_A=1, n_core_B=0,
            )


@pytest.mark.skip(
    reason="LiH PES scans via from_molecular depend on the retired LCAO molecular "
           "FCI; see CLAUDE.md §3."
)
class TestPESScan:
    """Test frozen-core PES at multiple R values.

    SUPERSEDED — uses from_molecular which now raises NotImplementedError.
    """

    def test_lih_pes_bound(self):
        """Frozen-core LiH should be bound (energy minimum exists)."""
        from geovac.frozen_core import FrozenCoreLatticeIndex

        R_values = [2.0, 3.015, 6.0, 10.0]
        energies = []
        for R in R_values:
            fc = FrozenCoreLatticeIndex.from_molecular(
                Z_A=3, Z_B=1, nmax_A=3, nmax_B=3,
                R=R, n_core_A=2, n_core_B=0,
            )
            E, _ = fc.solve()
            energies.append(E[0])

        print(f"\nFrozen-core LiH PES:")
        for R, E in zip(R_values, energies):
            print(f"  R={R:.3f}: E={E:.6f} Ha")

        # Should have a minimum (not monotonic)
        E_eq = energies[1]  # R=3.015
        E_far = energies[-1]  # R=10.0
        D_e = E_far - E_eq
        print(f"  D_e = {D_e:.6f} Ha ({D_e*627.5:.1f} kcal/mol)")
        assert D_e > 0, "LiH should be bound (D_e > 0)"
