"""
ARCHIVED 2026-11-26 (superseded; CLAUDE.md sec. 14).
Origin: tests/test_balanced_row2.py (TestFrozenCoreCrossNuclear)
Skip reasons (each block below carries its own @pytest.mark.skip reason):
_v_cross_frozen_core private helper removed; physics covered by tests/test_balanced_coupled_*.py.
Moved out of the live file because the skip was unconditional. Not collected by default.
"""
import numpy as np
import pytest

@pytest.mark.skip(
    reason="_v_cross_frozen_core was a private helper in an earlier "
    "balanced-coupled architecture and has been removed.  Cross-center "
    "V_ne is now computed via the balanced_coupled multipole machinery "
    "(geovac.shibuya_wulfman.compute_cross_center_vne).  These tests "
    "validate a removed primitive; the equivalent physics is exercised "
    "by tests/test_balanced_coupled_*.py."
)
class TestFrozenCoreCrossNuclear:
    """Test _v_cross_frozen_core function (REMOVED from production code)."""

    def test_finite_value(self):
        pass

    def test_larger_z_stronger(self):
        pass

    def test_long_range_limit(self):
        pass
