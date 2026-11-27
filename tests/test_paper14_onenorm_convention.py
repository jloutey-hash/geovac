"""Paper 14 tab:onenorm: Gaussian He 1-norms are identity-EXCLUDED.

The GeoVac He rows of tab:onenorm are non-identity 1-norms.  Until
2026-11-26 the Gaussian rows beside them printed identity-INCLUDED values
(STO-3G 3.38, cc-pVDZ 42.95, cc-pVTZ 530.47 Ha), which overstated the
equal-qubit advantage (4.0x / 7.3x instead of 3.1x / 5.6x).

These tests rebuild the three Gaussian He qubit Hamiltonians from
geovac.gaussian_reference, take sum|c| minus |c_identity|, and check
  * the values printed in the paper's table (parsed from the .tex),
  * that the printed values are NOT the identity-included 1-norms,
  * the derived ratios printed in prose.

Wrong answers rejected: the identity-included 1-norm in any Gaussian row;
a table restated in one row only; ratios left at the identity-included
4.0x / 7.3x.
"""
from __future__ import annotations

import math
import re
from pathlib import Path
from typing import Dict, Tuple

import pytest

from geovac import gaussian_reference as g

ROOT = Path(__file__).resolve().parents[1]
TEX = ROOT / "papers" / "group4_quantum_computing" / "paper_14_qubit_encoding.tex"

# GeoVac non-identity 1-norms (registry he_n2_lambda / he_n3_lambda).
GEOVAC_N2 = 10.80048
GEOVAC_N3 = 72.58242

_ROWS = {
    "he_sto3g": ("Gauss He STO-3G", 2),
    "he_cc_pvdz": ("Gauss He cc-pVDZ", 10),
    "he_cc_pvtz": ("Gauss He cc-pVTZ", 28),
}


def _norms(name: str) -> Tuple[float, float]:
    """(identity-excluded, identity-included) Pauli 1-norm."""
    _, q, _ = g.build_qubit_hamiltonian(getattr(g, name)())
    total = sum(abs(c) for c in q.terms.values())
    ident = abs(q.terms.get((), 0.0))
    return total - ident, total


@pytest.fixture(scope="module")
def norms() -> Dict[str, Tuple[float, float]]:
    return {n: _norms(n) for n in _ROWS}


def _table_rows() -> Dict[str, list]:
    txt = TEX.read_text(encoding="utf-8")
    m = re.search(r"\\label\{tab:onenorm\}(.*?)\\end\{tabular\}", txt, re.S)
    assert m, "tab:onenorm not found"
    out = {}
    for line in m.group(1).splitlines():
        if not line.strip().startswith("Gauss"):
            continue
        cells = [c.strip() for c in line.rstrip("\\ ").split("&")]
        vals = []
        for c in cells[2:]:
            c = re.sub(r"\\gvq\{[^}]*\}\{([^}]*)\}", r"\1", c).replace("{,}", "")
            vals.append(float(c))
        out[cells[0]] = vals  # [lambda, lambda/Q, r(1e-3), r(1e-6)]
    return out


def test_identity_is_a_real_difference(norms):
    # control: the two conventions differ enough to be told apart at
    # the table's printed precision
    for name, (ex, inc) in norms.items():
        assert inc - ex > 0.5, name


@pytest.mark.parametrize("name", list(_ROWS))
def test_table_row_is_identity_excluded(name, norms):
    label, q = _ROWS[name]
    rows = _table_rows()
    assert label in rows, label
    lam, lam_q, r3, r6 = rows[label]
    ex, inc = norms[name]
    tol = 0.006  # printed to 2-3 decimals
    assert abs(lam - ex) <= tol * max(1.0, ex / 100), (label, lam, ex)
    assert abs(lam - inc) > 0.5, (label, "identity-included value printed")
    assert abs(lam_q - ex / q) <= 6e-4, (label, lam_q, ex / q)
    # caption formula r = ceil(lambda / sqrt(2 eps)) from the unrounded lambda
    assert r3 == math.ceil(ex / math.sqrt(2e-3)), (label, r3)
    assert r6 == math.ceil(ex / math.sqrt(2e-6)), (label, r6)


def test_prose_ratios(norms):
    txt = TEX.read_text(encoding="utf-8")
    r10 = norms["he_cc_pvdz"][0] / GEOVAC_N2
    r28 = norms["he_cc_pvtz"][0] / GEOVAC_N3
    assert f"{r10:.1f}" == "3.1" and f"{r28:.1f}" == "5.6"
    assert txt.count(r"\gvq{ratio_lambda_q10}{3.1}") >= 3
    assert txt.count(r"\gvq{ratio_lambda_q28}{5.6}") >= 4
    # the identity-included ratios survive only as labelled history
    for m in re.finditer(r"4\.0\\times|7\.3\\times", txt):
        window = txt[max(0, m.start() - 300): m.end() + 100]
        assert "identity-included" in window, txt[m.start() - 80: m.end() + 40]
