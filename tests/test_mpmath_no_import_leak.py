"""Importing a geovac module must not change mpmath's global precision.

Why: several QED modules (qed_two_loop, qed_three_loop, qed_vertex,
qed_flat_limit, qed_self_energy, dirac_vertex) used to run ``mpmath.mp.dps =
80`` (or 50) at import.  Importing one of them silently changed the precision
of unrelated code in the same process, so a result could depend on which
module happened to be imported first -- the class of leak fixed in two tests
at v6.7.11.  Those modules now raise precision only inside their own
functions (``mpmath.workdps``), and this guard keeps it that way.

What the probe does: in a fresh subprocess it imports every module under
``geovac/`` (skipping ``_archive``/caches), one at a time, resetting the
precision to mpmath's default before each import and comparing ``mp.dps`` and
``mp.prec`` after it.  A module imported transitively runs its import-time
code during an earlier step, so each module's import-time code runs exactly
once with the default precision in force; every net change is therefore seen.
Attribution: the context's ``dps``/``prec`` setters are wrapped to record the
module whose top-level code (frame ``<module>``) did the assignment.

Known, documented leaks by design (not fixed here, see KNOWN_IMPORT_LEAKS):
the Route C LiH stack in ``geovac/prolate_allelectron`` sets ``mp.dps = 60``
(``atomcentered_core``: 50) at import, its docstrings say so, and the LiH
golden energies depend on that chain.  The list is compared EXACTLY, so a
new leak fails the test and so does fixing one without removing it here.
"""
from __future__ import annotations

import json
import os
import subprocess
import sys

import pytest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

# Importing all ~250 modules takes several minutes (measured ~6 min).
pytestmark = pytest.mark.slow

# Import-time precision setters that are deliberate and documented in the
# module's own docstring (Route C LiH chain).  Exact set: see module docstring.
KNOWN_IMPORT_LEAKS = {
    "geovac.prolate_allelectron.analytic_fci",
    "geovac.prolate_allelectron.atomcentered_core",
    "geovac.prolate_allelectron.c4",
    "geovac.prolate_allelectron.energy_ladder",
    "geovac.prolate_allelectron.mixed_eri",
    "geovac.prolate_allelectron.routec",
}

PROBE = r'''
import importlib, inspect, json, os, sys, traceback
root = sys.argv[1]
sys.path.insert(0, root)
import mpmath

DEFAULT_PREC = 53
mp = mpmath.mp
cls = type(mp)
setter_log = []

def _wrap(attr):
    prop = inspect.getattr_static(mp, attr)
    def fset(self, value, _f=prop.fset):
        fr = sys._getframe(1)
        if fr.f_code.co_name == "<module>":
            setter_log.append(fr.f_globals.get("__name__", "?"))
        _f(self, value)
    setattr(cls, attr, property(prop.fget, fset))

_wrap("dps")
_wrap("prec")

names = []
pkg = os.path.join(root, "geovac")
for dirpath, dirnames, filenames in os.walk(pkg):
    dirnames[:] = sorted(d for d in dirnames
                         if d not in ("_archive", "__pycache__", "cache", "_cache"))
    rel = os.path.relpath(dirpath, root).replace(os.sep, ".")
    for fn in sorted(filenames):
        if not fn.endswith(".py"):
            continue
        stem = fn[:-3]
        names.append(rel if stem == "__init__" else rel + "." + stem)

leaks = []
errors = {}
for name in names:
    mp.prec = DEFAULT_PREC
    setter_log.clear()
    before = set(sys.modules)
    try:
        importlib.import_module(name)
    except BaseException as e:  # ImportError, SystemExit, anything at import
        errors[name] = type(e).__name__ + ": " + str(e)[:200]
    if mp.prec != DEFAULT_PREC:
        culprits = sorted(set(m for m in setter_log if m.startswith("geovac")))
        if not culprits:
            new = sorted(m for m in set(sys.modules) - before if m.startswith("geovac"))
            culprits = new or [name]
        leaks.append({"step": name, "culprits": culprits,
                      "dps": mp.dps, "prec": mp.prec})
print(json.dumps({"n_modules": len(names), "leaks": leaks, "errors": errors}))
'''


@pytest.fixture(scope="module")
def probe() -> dict:
    proc = subprocess.run(
        [sys.executable, "-c", PROBE, ROOT],
        cwd=ROOT, capture_output=True, text=True, timeout=1800,
    )
    assert proc.returncode == 0, proc.stderr[-3000:]
    last = [ln for ln in proc.stdout.splitlines() if ln.startswith("{")][-1]
    return json.loads(last)


def _culprits(probe: dict) -> set:
    out = set()
    for leak in probe["leaks"]:
        out.update(leak["culprits"])
    return out


def test_probe_covered_the_package(probe: dict) -> None:
    # The walk must actually reach the package (a broken walk would pass the
    # leak tests vacuously).
    assert probe["n_modules"] > 150
    assert "geovac.qed_vertex" not in probe["errors"]


def test_no_unexpected_import_time_precision_change(probe: dict) -> None:
    unexpected = _culprits(probe) - KNOWN_IMPORT_LEAKS
    detail = [lk for lk in probe["leaks"] if set(lk["culprits"]) & unexpected]
    assert not unexpected, f"import changes mpmath precision: {detail}"


def test_known_leak_list_is_exact(probe: dict) -> None:
    fixed = KNOWN_IMPORT_LEAKS - _culprits(probe)
    assert not fixed, (
        f"no longer leaking, remove from KNOWN_IMPORT_LEAKS: {sorted(fixed)}")


@pytest.mark.parametrize("name", [
    "geovac.qed_two_loop", "geovac.qed_three_loop", "geovac.qed_vertex",
    "geovac.qed_flat_limit", "geovac.qed_self_energy", "geovac.dirac_vertex",
    "geovac.two_loop_self_energy",
])
def test_formerly_leaking_qed_modules_are_clean(probe: dict, name: str) -> None:
    assert name not in _culprits(probe)
    assert name not in probe["errors"]
