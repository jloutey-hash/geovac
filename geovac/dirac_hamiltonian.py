# Compatibility shim -- module archived to geovac/_archive/superseded/dirac_hamiltonian.py (2026-11-26).
# Legacy bipartite 2x2 Dirac-on-the-scalar-lattice (Feb 2026, 'experimental'); superseded by geovac/dirac_lattice.py (the (n, kappa, m_j) S^3 spinor lattice used by dirac_vertex, spectral_triple and graph_qed_propagator). No tests, no paper, no consumers; still exported by geovac/__init__.py, so a compatibility shim stays at the old path.
import warnings as _warnings

_warnings.warn(
    "geovac.dirac_hamiltonian is archived (superseded by geovac.dirac_lattice). Import from "
    "geovac._archive.superseded.dirac_hamiltonian. See docs/archived_code.md.",
    DeprecationWarning,
    stacklevel=2,
)

from geovac._archive.superseded.dirac_hamiltonian import *  # noqa: F401,F403,E402
