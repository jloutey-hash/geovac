"""Drift guards, second batch, from the /weave report docs/weave/2026-11-26_geovac.md
(group F: "the vertex selection rule is copied seven times, the Hurwitz D(s)
four to five times"; recommended-order item 5: "constants single-source").

Three objects implemented more than once in ``geovac/`` with nothing tying the
copies together.  They agree today; these tests make a future divergence fail.
Each test names, in its docstring, the wrong answer it rejects.

1. The SO(4) Dirac/QED vertex selection rule (seven callable copies plus two
   triple enumerators), each against the documented rule
   q >= 1, |n1 - n2| <= q <= n1 + n2, n1 + n2 + q odd (CH labels n >= 0).
2. The Dirac spectral zeta D(s) = sum_n g_n |lambda_n|^{-s}, g_n = 2(n+1)(n+2),
   lambda_n = n + 3/2 (Paper 18 eq:dirac_d4_value, D(4) = pi^2 - pi^4/12),
   every copy against the closed form
   D(s) = 2 (2^{s-2} - 1) zeta(s-2) - (2^s - 1)/2 zeta(s), evaluated by sympy.
3. The fine-structure constant: every hard-coded alpha / 1/alpha literal in
   geovac/ (AST scan) against a frozen table, each entry checked against its
   CODATA release to the digits it carries.

Not covered: inline copies of the vertex parity test inside loop bodies
(graph_qed_continuum_bridge.py ~l.470, qed_three_loop.py ~l.736) and the
inline Hurwitz D(s) inside qed_flat_limit (~l.369) and
qed_vertex.two_loop_min_weighted_hurwitz.T_k; they are not callable.

Note: qed_two_loop, qed_three_loop, qed_vertex and qed_flat_limit set
mpmath.mp.dps = 80 at import time (a global leak).  The imports here restore
the caller's precision afterwards and all evaluations use mpmath.workdps.
"""
from __future__ import annotations

import ast
import importlib
import inspect
from decimal import Decimal
from pathlib import Path
from typing import Callable, Dict, List, Set, Tuple

import mpmath
import pytest
import sympy as sp

REPO = Path(__file__).resolve().parents[1]
GEOVAC = REPO / "geovac"


def _imp(name: str):
    """Import geovac.<name> without letting its import-time mp.dps leak."""
    dps = mpmath.mp.dps
    try:
        return importlib.import_module(f"geovac.{name}")
    finally:
        mpmath.mp.dps = dps


# ---------------------------------------------------------------------------
# Guard 1: vertex selection rule
# ---------------------------------------------------------------------------

N_MAX_V = 5      # CH levels 0..5
Q_MAX_V = 12     # photon levels 0..12 (q = 0 included where the copy accepts it)


def _ref_vertex(n1: int, n2: int, q: int) -> bool:
    """The documented rule (qed_vertex module docstring)."""
    return q >= 1 and abs(n1 - n2) <= q <= n1 + n2 and (n1 + n2 + q) % 2 == 1


def _vertex_impls() -> Dict[str, Callable[[int, int, int], bool]]:
    return {
        "dirac_vertex._vertex_allowed": _imp("dirac_vertex")._vertex_allowed,
        "graph_qed_continuum_bridge._vertex_allowed":
            _imp("graph_qed_continuum_bridge")._vertex_allowed,
        "qed_anomalous_moment.vertex_allowed": _imp("qed_anomalous_moment").vertex_allowed,
        "qed_self_energy._vertex_allowed": _imp("qed_self_energy")._vertex_allowed,
        "qed_three_loop._vertex_allowed": _imp("qed_three_loop")._vertex_allowed,
        "qed_vertex._vertex_allowed": _imp("qed_vertex")._vertex_allowed,
        "hodge1_s3.vertex_coupling": _imp("hodge1_s3").vertex_coupling,
    }


def test_vertex_reference_pins() -> None:
    """The reference rule itself, pinned by hand and by count.

    Wrong answer rejected: a reference that drifts with the copies (e.g. even
    parity, or q = 0 admitted).  Hand-listed cases, plus a count derived
    independently: |n1 - n2| has the parity of n1 + n2, so the allowed q
    are |n1-n2|+1, |n1-n2|+3, ..., n1+n2-1 -- exactly min(n1, n2) of them
    per pair; summed over n1, n2 <= 5 that is 55.
    """
    assert _ref_vertex(1, 1, 1)          # 1+1+1 odd, triangle ok
    assert _ref_vertex(0, 1, 2) is False  # q > n1 + n2
    assert _ref_vertex(1, 2, 2)          # 5 odd
    assert not _ref_vertex(0, 0, 1)      # q > n1 + n2
    assert not _ref_vertex(1, 2, 1)      # 4 even
    assert not _ref_vertex(2, 2, 0)      # q = 0
    assert not _ref_vertex(3, 0, 1)      # q < |n1 - n2|
    for a in range(N_MAX_V + 1):
        for b in range(N_MAX_V + 1):
            per_pair = sum(_ref_vertex(a, b, q) for q in range(0, Q_MAX_V + 1))
            assert per_pair == min(a, b), (a, b, per_pair)
    assert sum(min(a, b) for a in range(N_MAX_V + 1) for b in range(N_MAX_V + 1)) == 55


@pytest.mark.parametrize("name", list(_vertex_impls().keys()))
def test_vertex_rule_copies_match_reference(name: str) -> None:
    """Each copy gives exactly the reference allowed set on n1, n2 <= 5,
    q <= 12 (q = 0 too, except hodge1_s3.vertex_coupling, whose documented
    domain is n_gamma >= 1 and which raises ValueError at q = 0 -- also checked).

    Wrong answer rejected: a copy whose parity flips (n1+n2+q even), which
    admits q = 0, which loses the lower triangle bound |n1 - n2| <= q, or
    which uses q < n1 + n2 instead of q <= n1 + n2.
    """
    f = _vertex_impls()[name]
    q_lo = 1 if name.startswith("hodge1_s3") else 0
    bad: List[Tuple[int, int, int]] = []
    for n1 in range(N_MAX_V + 1):
        for n2 in range(N_MAX_V + 1):
            for q in range(q_lo, Q_MAX_V + 1):
                if bool(f(n1, n2, q)) != _ref_vertex(n1, n2, q):
                    bad.append((n1, n2, q))
    assert not bad, f"{name} disagrees on {len(bad)} triples, e.g. {bad[:5]}"
    if q_lo == 1:
        with pytest.raises(ValueError):
            f(1, 1, 0)


def test_vertex_triple_enumerators() -> None:
    """qed_vertex.vertex_allowed_triples and
    graph_qed_continuum_bridge._enumerate_allowed_triples list the reference
    set; and the rule is exactly the support of qed_vertex.so4_channel_count
    (allowed <=> W > 0) on n <= 7, q <= 17.

    Wrong answer rejected: an enumerator whose q range is clipped (e.g.
    starting at |n1 - n2| + 1), and a rule that drifts away from the
    channel-count support it is used to gate (a W > 0 triple marked forbidden
    silently drops a coupling).
    """
    qv = _imp("qed_vertex")
    br = _imp("graph_qed_continuum_bridge")
    ref = {(a, b, q) for a in range(N_MAX_V + 1) for b in range(N_MAX_V + 1)
           for q in range(1, Q_MAX_V + 1) if _ref_vertex(a, b, q)}
    assert set(qv.vertex_allowed_triples(N_MAX_V, Q_MAX_V)) == ref
    ref_br = {(a, b, q) for a in range(N_MAX_V + 1) for b in range(N_MAX_V + 1)
              for q in range(1, 2 * N_MAX_V + 1) if _ref_vertex(a, b, q)}
    assert set(br._enumerate_allowed_triples(N_MAX_V)) == ref_br
    for n1 in range(8):
        for n2 in range(8):
            for q in range(0, 18):
                assert _ref_vertex(n1, n2, q) == (qv.so4_channel_count(n1, n2, q) > 0), (n1, n2, q)


# ---------------------------------------------------------------------------
# Guard 2: Dirac spectral zeta D(s)
# ---------------------------------------------------------------------------

S_VALUES = [4, 5, 6, 7, 8, 9]
D_TOL = mpmath.mpf("1e-40")   # Hurwitz copies, at 60 working digits


def _closed_form(s: int) -> sp.Expr:
    ss = sp.Integer(s)
    return 2 * (2 ** (ss - 2) - 1) * sp.zeta(ss - 2) - (2 ** ss - 1) / sp.Integer(2) * sp.zeta(ss)


def _ref_D(s: int) -> mpmath.mpf:
    return mpmath.mpf(str(sp.N(_closed_form(s), 70)))


def test_D_closed_form_pins() -> None:
    """Pins the reference: D(4) = pi^2 - pi^4/12 (Paper 18 eq:dirac_d4_value),
    D(5) = 14 zeta(3) - 31/2 zeta(5), D(6) = pi^4/3 - pi^6/30.

    Wrong answer rejected: a reference closed form with a drifted coefficient
    (e.g. (2^s + 1)/2), which would let every copy drift together.
    """
    z = sp.zeta
    assert sp.simplify(_closed_form(4) - (sp.pi ** 2 - sp.pi ** 4 / 12)) == 0
    assert sp.simplify(_closed_form(5) - (14 * z(3) - sp.Rational(31, 2) * z(5))) == 0
    assert sp.simplify(_closed_form(6) - (sp.pi ** 4 / 3 - sp.pi ** 6 / 30)) == 0
    with mpmath.workdps(40):   # direct sum, independent of zeta: tail < 1e-11 at s = 8
        direct = mpmath.nsum(lambda n: 2 * (n + 1) * (n + 2) / (n + mpmath.mpf(3) / 2) ** 8,
                             [0, mpmath.inf])
        assert abs(direct - _ref_D(8)) < mpmath.mpf("1e-30")


def _D_impls() -> Dict[str, Callable[[int], mpmath.mpf]]:
    tl = _imp("qed_two_loop")
    t3 = _imp("qed_three_loop")
    qv = _imp("qed_vertex")
    fl = _imp("qed_flat_limit")
    return {
        "qed_two_loop.dirac_dirichlet_series_hurwitz":
            lambda s: tl.dirac_dirichlet_series_hurwitz(s)["value"],
        "qed_three_loop._dirac_D": t3._dirac_D,
        "qed_vertex._dirac_D": qv._dirac_D,
        "qed_vertex._dirac_D_even+_dirac_D_odd": lambda s: qv._dirac_D_even(s) + qv._dirac_D_odd(s),
        "qed_flat_limit._dirac_D_hurwitz": fl._dirac_D_hurwitz,
    }


@pytest.mark.parametrize("name", list(_D_impls().keys()))
def test_D_hurwitz_copies_match_closed_form(name: str) -> None:
    """Each Hurwitz copy equals the sympy closed form at s = 4..9 to 1e-40
    (relative), working at 60 digits.

    Wrong answer rejected: a copy with the wrong Hurwitz shift (zeta(., 1/2)
    or (., 5/2): drops or adds the n = 0 mode), the wrong coefficient (-1/2
    -> -1/4, i.e. g_n = 2 lambda^2 - 1/4), or an even/odd split whose shift
    3/4 / 5/4 or 2^{-s} prefactor drifts.
    """
    f = _D_impls()[name]
    with mpmath.workdps(60):
        for s in S_VALUES:
            v = mpmath.mpf(f(s))
            ref = _ref_D(s)
            assert abs(v - ref) / ref < D_TOL, (name, s, v, ref)


def test_D_two_loop_decomposition_coefficients() -> None:
    """qed_two_loop's printed decomposition D(s) = a zeta(s-2) + b zeta(s)
    carries a = 2(2^{s-2}-1), b = -(2^s-1)/2, and its PSLQ decomposition at
    s = 4 reads pi^2 - pi^4/12.

    Wrong answer rejected: the coefficient pair drifting apart from the value
    it labels (the value test above cannot see it), or the PSLQ step
    returning a different rational combination.
    """
    tl = _imp("qed_two_loop")
    with mpmath.workdps(60):
        for s in S_VALUES:
            r = tl.dirac_dirichlet_series_hurwitz(s)
            assert r["coeff_zeta_R_s_minus_2"] == 2 * (2 ** (s - 2) - 1)
            assert r["coeff_zeta_R_s"] == -(2 ** s - 1) / 2
        d4 = tl.dirac_dirichlet_series_hurwitz(4)["decomposition"]
    # mpmath.fraction renders as a 60-digit decimal; recover the rational.
    rat = {k: sp.Rational(v).limit_denominator(10 ** 6) for k, v in d4.items()}
    assert rat == {"pi^2": 1, "pi^4": sp.Rational(-1, 12)}, d4


def test_D_truncated_sum_copies() -> None:
    """The two direct-sum copies converge to the same D(s):
    qed_two_loop.dirac_dirichlet_series_numerical(s, N = 500) and
    qed_vacuum_polarization.spectral_zeta_massive(s/2, 0, n_max = 3000)
    (zeta_{D^2}(s/2) = D(s), float).  Tolerances are the tail bounds
    ~ 2 N^{3-s}/(s-3) at s = 6, 8.

    Wrong answer rejected: a degeneracy drift (2(n+1)(n+2) -> (n+1)(n+2) or
    2(n+1)^2) or an eigenvalue drift (n + 3/2 -> n + 1/2) in either copy;
    each moves D by O(1) relative.
    """
    tl = _imp("qed_two_loop")
    vp = _imp("qed_vacuum_polarization")
    # (s, tol for N = 500 mpmath sum, tol for n_max = 3000 float sum)
    with mpmath.workdps(30):
        for s, tol_a, tol_b in [(6, 1e-7, 1e-9), (8, 1e-12, 1e-13)]:
            ref = float(_ref_D(s))
            a = float(tl.dirac_dirichlet_series_numerical(s, N=500)["partial_sum"])
            assert abs(a - ref) / ref < tol_a, (s, a, ref)
            b = vp.spectral_zeta_massive(s / 2.0, 0.0, n_max=3000)
            assert abs(b - ref) / ref < tol_b, (s, b, ref)


# ---------------------------------------------------------------------------
# Guard 3: fine-structure constant literals
# ---------------------------------------------------------------------------

ALPHA_2018 = "0.0072973525693"      # CODATA 2018: alpha = 7.2973525693(11)e-3
INV_ALPHA_2018 = "137.035999084"    # CODATA 2018: 1/alpha = 137.035999084(21)
INV_ALPHA_2022 = "137.035999177"    # CODATA 2022: 1/alpha = 137.035999177(21)

# (module path, literal as written, release).  Frozen 2026-11-26 by AST scan.
ALPHA_TABLE: List[Tuple[str, str, str]] = [
    ("composed_qubit.py", "0.0072973525693", "2018"),               # build_composed_hamiltonian(alpha_num=)
    ("composed_qubit_relativistic.py", "0.0072973525693", "2018"),  # build_composed_hamiltonian_relativistic(alpha_num=)
    ("dirac_ci.py", "0.0072973525693", "2018"),                     # _ALPHA_PHYSICAL
    ("dirac_vertex.py", "0.0072973525693", "2018"),                 # local in schwinger_convergence_state_resolved
    ("hyperfine_a_constant.py", "0.0072973525693", "2018"),         # ALPHA
    ("neon_core.py", "0.0072973525693", "2018"),                    # _ALPHA_PHYSICAL
    ("qed_anomalous_moment.py", "0.0072973525693", "2018"),         # _ALPHA_CODATA
    ("relativistic_tapering.py", "0.0072973525693", "2018"),        # relativistic_tapered_from_spec(alpha_num=)
    ("two_loop_self_energy.py", "137.035999084", "2018"),           # ALPHA = 1/mpf("137.035999084")
    # Deliberate exception: hopf_bundle compares Paper 2's observation
    # 4 pi^3 + pi^2 + pi against the latest measurement and labels it CODATA 2022.
    ("hopf_bundle.py", "137.035999177", "2022"),                    # ALPHA_INV_EXPERIMENT
]


def _scan_alpha_literals() -> List[Tuple[str, str]]:
    """Every float literal in [7.29e-3, 7.30e-3] or [137.0, 137.04], and every
    string literal that parses as such a number, in geovac/ (not _archive/)."""
    out: List[Tuple[str, str]] = []

    def near_alpha(x: float) -> bool:
        return 7.29e-3 <= x <= 7.30e-3 or 137.0 <= x <= 137.04

    for path in sorted(GEOVAC.rglob("*.py")):
        rel = path.relative_to(GEOVAC).as_posix()
        if rel.startswith("_archive/"):
            continue
        tree = ast.parse(path.read_text(encoding="utf-8"))
        for node in ast.walk(tree):
            if not isinstance(node, ast.Constant):
                continue
            v = node.value
            if isinstance(v, float) and near_alpha(v):
                out.append((rel, format(Decimal(repr(v)), "f")))
            elif isinstance(v, str) and len(v) < 40:
                try:
                    x = float(v)
                except ValueError:
                    continue
                if near_alpha(x):
                    out.append((rel, v))
    return out


def test_alpha_literals_match_frozen_table() -> None:
    """The AST scan of geovac/ finds exactly the frozen table of alpha
    literals -- no more, no fewer.

    Wrong answer rejected: a new hard-coded alpha (any release) added
    without review, or an existing one edited to another value (which
    changes its literal and so the table).
    """
    found = sorted(_scan_alpha_literals())
    expected = sorted((m, lit) for m, lit, _ in ALPHA_TABLE)
    assert found == expected, f"found {found}\nexpected {expected}"


def test_alpha_table_entries_match_their_codata_release() -> None:
    """Each table literal equals its CODATA release to the digits it carries:
    2018 alpha = 7.2973525693e-3 (11 digits), 1/alpha = 137.035999084;
    2022 1/alpha = 137.035999177 (hopf_bundle only).  And the 2018 alpha and
    1/alpha literals are mutually consistent: 1/0.0072973525693 rounds to
    137.035999084 at 12 significant digits.

    Wrong answer rejected: a CODATA 2022 alpha (7.2973525643e-3) or a
    truncated 1/137.036 entering a 2018-labelled slot; and a release label
    swapped in the table.
    """
    for mod, lit, rel in ALPHA_TABLE:
        ref = {"2018": (ALPHA_2018, INV_ALPHA_2018), "2022": (None, INV_ALPHA_2022)}[rel]
        assert lit in ref, (mod, lit, rel)
    inv = Decimal(1) / Decimal(ALPHA_2018)
    assert format(inv, ".12g") == INV_ALPHA_2018, inv
    assert sum(rel == "2022" for _, _, rel in ALPHA_TABLE) == 1


def test_alpha_runtime_values() -> None:
    """The importable alpha values equal the 2018 literal at runtime (the AST
    table checks the source; this checks what callers actually receive,
    including function defaults).

    Wrong answer rejected: a default argument or module constant overridden
    after its literal (e.g. ALPHA = ALPHA * (1 + 1e-9)), which the source
    scan cannot see.
    """
    a = float(ALPHA_2018)
    vals = {
        "composed_qubit.build_composed_hamiltonian(alpha_num)":
            inspect.signature(_imp("composed_qubit").build_composed_hamiltonian).parameters["alpha_num"].default,
        "composed_qubit_relativistic.build_composed_hamiltonian_relativistic(alpha_num)":
            inspect.signature(_imp("composed_qubit_relativistic").build_composed_hamiltonian_relativistic)
            .parameters["alpha_num"].default,
        "relativistic_tapering.relativistic_tapered_from_spec(alpha_num)":
            inspect.signature(_imp("relativistic_tapering").relativistic_tapered_from_spec)
            .parameters["alpha_num"].default,
        "dirac_ci._ALPHA_PHYSICAL": _imp("dirac_ci")._ALPHA_PHYSICAL,
        "hyperfine_a_constant.ALPHA": _imp("hyperfine_a_constant").ALPHA,
        "hyperfine_a_constant.1/INV_ALPHA": 1.0 / _imp("hyperfine_a_constant").INV_ALPHA,
        "neon_core._ALPHA_PHYSICAL": _imp("neon_core")._ALPHA_PHYSICAL,
        "qed_anomalous_moment._ALPHA_CODATA": _imp("qed_anomalous_moment")._ALPHA_CODATA,
        "two_loop_self_energy.ALPHA": float(_imp("two_loop_self_energy").ALPHA),
    }
    # two_loop_self_energy.ALPHA = 1/137.035999084 and 1/INV_ALPHA agree with
    # 7.2973525693e-3 only to the 11 digits the latter carries (rel 1e-11);
    # every other entry is the literal itself (rel 1e-15).
    loose = {"two_loop_self_energy.ALPHA", "hyperfine_a_constant.1/INV_ALPHA"}
    bad = {k: v for k, v in vals.items()
           if abs(v - a) / a > (1e-11 if k in loose else 1e-15)}
    assert not bad, bad
    assert _imp("hopf_bundle").ALPHA_INV_EXPERIMENT == float(INV_ALPHA_2022)
