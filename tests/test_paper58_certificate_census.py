"""Paper 58 abstract / Sec. machinery: the bra/ket certificate on every census entry.

Claim (abstract: "certified by an exact bra/ket identity holding entrywise";
Sec. machinery: Eq. (braket_certificate) "holds as an exact rational equality
on a six-case panel and on every entry of the census configuration"):
for the census configuration (Z_A = 3, Z_B = 1, R = 3, n_max = 2) the identity
E_a S - Z_B I_B = E_b S - Z_A I_A holds exactly, coefficient-wise on both
exponential legs, for every cross-center matching-m entry (the 11 pairs, in the
census geometry and in its reflection, z -> R - z).  The m-mismatched entries
vanish by axial symmetry and the same-center blocks are not two-center
integrals, so no certificate applies to them.

The six-case panel at R = 1 is test_paper58_abelian_residue::
test_paper58_braket_certificate; this file covers the census entries that test
does not reach.

Route: the shared exact two-center machinery (prolate-spheroidal polynomial
integrals, exact U/V legs) of test_paper58_abelian_residue.  The identity is
checked symbolically to zero, not to a tolerance, and nothing is read back from
the paper.

Wrong answers this rejects: a wrong bra eigenvalue on any entry; I_A and I_B
interchanged; a census restricted to a subset of the 11 matching-m pairs or to
one direction; the wrong nuclear charges.  Fire-tested 2026-11-28 (see the
claim matrix row).
"""
from __future__ import annotations

import pytest

sp = pytest.importorskip("sympy")

import test_paper58_abelian_residue as t  # noqa: E402  (shared exact machinery)


def _census_entries():
    ZA, ZB, R = t._CENSUS_ZA, t._CENSUS_ZB, t._CENSUS_R
    out = []
    for (n1, l1, m1), (n2, l2, m2) in t._matching_m_pairs():
        out.append((ZA, n1, l1, ZB, n2, l2, m1, R))   # bra on A (Z = 3), ket on B (Z = 1)
        out.append((ZB, n2, l2, ZA, n1, l1, m1, R))   # reflected configuration (Z = 1 at the origin)
    return out


def test_paper58_braket_certificate_on_every_census_entry():
    entries = _census_entries()
    assert len(entries) == 22          # 11 matching-m cross pairs, both directions
    assert len(set(entries)) == 22     # ... and 22 distinct entries (no direction dropped)
    assert (t._CENSUS_ZA, t._CENSUS_ZB, t._CENSUS_R) == (3, 1, 3)
    assert all(e[7] == t._CENSUS_R for e in entries)
    assert all((e[0], e[3]) == (t._CENSUS_ZA, t._CENSUS_ZB) for e in entries[0::2])
    assert all((e[0], e[3]) == (t._CENSUS_ZB, t._CENSUS_ZA) for e in entries[1::2])
    for Z1, n1, l1, Z2, n2, l2, m, R in entries:
        res = t._certificate_residuals(Z1, n1, l1, Z2, n2, l2, m, R)
        # a != b on every census pair, so q != 0 and both exponential legs exist
        assert len(res) == 2, f"expected both legs at {(Z1, n1, l1, Z2, n2, l2, m)}: {res}"
        assert all(r == 0 for r in res), (
            f"certificate violated at Z1={Z1}({n1},{l1}) Z2={Z2}({n2},{l2}) m={m}: {res}")
