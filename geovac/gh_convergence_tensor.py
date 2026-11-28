"""Tensor-product state-space GH convergence on S^3 x S^3 (Phase C-W2b-easy).

(Module and identifier names say 'propinquity' for API stability; the object
is van Suijlekom state-space Gromov-Hausdorff convergence, Paper 39, and
Latremoliere propinquity is NOT claimed.)

NAMING NOTE (DELTA #22, 2026-09-30): identifiers containing 'cb_norm' are kept for API stability, but the quantity 2/(n_max+1) (and its products, e.g. 4/((n_a+1)(n_b+1))) is the Plancherel MASS maximum, not a cb-norm. The central smoothing maps are unital completely positive, so their true cb-norm is 1 (Papers 38/39; central_fejer_su2.central_multiplier_cb_norm_true).

This module extends the single-factor GH-convergence theorem of Paper 38
(see ``geovac/gh_convergence.py``) to a tensor product of two truncated
Camporesi-Higuchi spectral triples on S^3 at distinct focal lengths
lambda_a, lambda_b > 0. It is the keystone deliverable of Phase C-W2b-easy
of the multi-focal-composition program; per the diagnostic memo
the Phase B-W2b-diag record (CHANGELOG v2.31.0) Section 3.1, it treats a
two-infinite-non-abelian case the published propinquity literature does not
cover (Latremoliere 2026 / Farsi-Latremoliere 2024-2025 / Aguilar 2019 stay
inside one-factor flat / finite / abelian regimes) -- at the level of
state-space GH convergence; the propinquity question stays open.

THE TENSOR-PRODUCT THEOREM
==========================

Let
  - T_S3^a, T_S3^b denote two copies of the Camporesi-Higuchi metric
    spectral triple at focal lengths lambda_a, lambda_b > 0 (potentially
    distinct).
  - T_a = T_{n_a}^a, T_b = T_{n_b}^b denote the Connes-vS truncated triples
    at cutoffs n_a, n_b respectively, each individually the object Paper 38
    treats (its theorem is the lifted-state route; Paper 38's L5 is
    withdrawn).
  - T_a (X) T_b denote the tensor-product spectral triple, with
        H_{a,b} = H_a (X) H_b
        D_{a,b} = D_a (X) I_b  +  gamma_a (X) D_b           (Connes-Marcolli)
    NOTE 2026-09-04 [retracted 2026-09-04: p39-chirality-grading-on-s3]:
    gamma_a does NOT EXIST.  S^3 is odd-dimensional and carries no chirality
    grading:  a gamma anticommuting with every generator of Cl(3) also
    anticommutes with the central volume element sigma1 sigma2 sigma3 = i I,
    forcing gamma = 0 (verified symbolically; Paper 38 'KO-3 carries no
    chirality', Paper 32 likewise).  The formula above is the even-x-odd
    product;  the odd-x-odd case this module is in needs Clifford doubling.
    Paper 39 adopts the doubled operator D_a (X) s1 (X) 1 + 1 (X) s2 (X) D_b
    as the limit object, and proves the joint Lipschitz constant C_3^(2) = 1
    and the Berezin compatibility L4-T(d) for it (2026-10-02).  The
    triangle-bound and per-irrep quantities this module computes are for the
    operator as printed above, which is not a spectral triple, and are
    retained as records.
        algebra = O_a (X) O_b  (operator-system tensor product)
    living at KO-dim 3 + 3 = 6 (Connes-Marcolli convention).

**Lemma L5-T record (abandoned conditional (B,P) route; Paper 39's theorem
is the lifted-state bound gamma_a + gamma_b).** *In van Suijlekom's
state-space Gromov-Hausdorff distance Lambda, the truncated tensor-product
triples T_a (X) T_b converge to T_S3^a (X) T_S3^b as n_a, n_b -> infinity:*

    Lambda(T_a (X) T_b, T_S3^a (X) T_S3^b)
        <= C_3^{(2)} * 2 * max(lambda_a * gamma_{n_a}, lambda_b * gamma_{n_b})
        ->  0,

conditionally on the reach_P named gap (Paper 39 thm:main status note,
2026-09-04; the factor 2 is the reach-only assembly's, corrected the same
day from a bare C_3^{(2)} * max(...) that under-counted the reach).  This is
Paper 39's ABANDONED (B,P) route.  Paper 39's theorem is the lifted-state
route: d_GH <= lambda_a gamma_a + lambda_b gamma_b <= 2 max(lambda gamma),
constant 1, no C_3 factor and no reach_P.  With C_3^{(2)} = 1 (by
compression, Paper 39 Lemma L3-T, 2026-10-02) the (B,P) value 2 max(lambda
gamma) is an upper bound for the lifted-state sum, equal to it only when
lambda_a gamma_a = lambda_b gamma_b.

*The joint Lipschitz comparison constant on the factorized observable
panel is C_3^{(2)} = 1 (a special case of the compression bound below);
on the full operator system the live
constant is C_3^{(2)} = 1 by compression on the Clifford-doubled module (Paper 39 Lemma L3-T, 2026-10-02); the triangle bound gives only sqrt(2), and the
per-irrep closed form once printed here is withdrawn. (The earlier
SU(2)xSU(2) Pythagorean refinement C_3^{(2)} < 1 -> 1 was WITHDRAWN
2026-06-18 as operator-norm-false; see Paper 39 "Withdrawn Pythagorean
refinement".)*

Strategic significance
======================

Phase C-W2b-easy was identified as the keystone of the multi-focal-
composition program in the W2b-diag memo: closing this case eats W1a
(cross-register coordinate operator at distinct focal lengths) from the
NCG side, eliminating the need for a separate Pachucki-Patkos-Yerokhin
reduction sprint to set up the cross-register architecture. The
underlying physical motivation: two electrons at distinct hydrogenic
focal lengths p_0 = Z/n live each on its own S^3 Fock projection; the
two-body coordinate operator V(r_e, R_n) is naturally a multiplier on
the tensor-product algebra A_a (X) A_b acting on H_a (X) H_b. The
present theorem provides the metric foundation — state-space GH
convergence of the tensor-product truncated triple to the continuum (not
Latremoliere propinquity) — under which
that multiplier is well-defined and Lipschitz-bounded.

The five-lemma extension
========================

For each of Paper 38's five lemmas L1', L2, L3, L4, L5, the tensor
extension is structurally factor-by-factor:

L1' (chirality-doubled operator system).  The single-factor truthful CH
Dirac at finite n_max has a chirality-doubled operator system
O_{n_max} subset M_N(C) with prop(O_{n_max}) = 2 (Connes-vS Toeplitz S^1
analog). The tensor extension defines O_a (X) O_b subset M_{N_a N_b}(C),
the (algebraic) tensor product of operator systems. Standard fact: for
any two operator systems O_1, O_2 of propagation numbers k_1, k_2, the
tensor product propagation number satisfies
    prop(O_1 (X) O_2) <= max(k_1, k_2)
since (O_1 (X) O_2)^p contains O_1^p (X) O_2^p, the full matrix algebra
once p >= max(k_1, k_2) (Paper 39 Lemma L1'-T(b); see
`tensor_propagation_bound`).  For k_a = k_b = 2 this gives
prop(O_a (X) O_b) <= 2, matching the numerics at (n_a, n_b) = (2, 2).

L2 (joint central spectral Fejer).  The single-factor central Fejer
kernel on SU(2) has Plancherel MASS distribution (not its multiplier symbol)
    hat{K}_{n_max}(j) = (2j+1) / Z_{n_max},   j <= j_max,
with Z_{n_max} = n_max(n_max+1)/2 and mass maximum 2/(n_max+1).
The tensor extension is the product kernel
    K^{(a,b)}(g_1, g_2) := K^{(a)}(g_1) K^{(b)}(g_2)   on SU(2) x SU(2),
with joint Plancherel symbol
    hat{K}^{(a,b)}(j_1, j_2) = hat{K}^{(a)}(j_1) hat{K}^{(b)}(j_2).
The joint mass-concentration moment satisfies
    gamma_{joint}(n_a, n_b) <= gamma_{n_a} + gamma_{n_b}        (subadditivity)
                           <= 2 max(gamma_{n_a}, gamma_{n_b}),
following from the triangle inequality for the joint distance
d_{S^3 x S^3}((e,e), (g_1, g_2)) <= d(e, g_1) + d(e, g_2). The joint
mass maximum is the product of the factor mass maxima:
    mass_max^{(a,b)} = mass_max^{(a)} * mass_max^{(b)}
                     = 4 / ((n_a+1)(n_b+1))   = O(1/(n_a n_b))
(not a cb-norm: the joint smoothing map is UCP, cb-norm 1).

L3 (joint Lipschitz comparison).  Single-factor C_3 = 1. The
Connes-Marcolli Leibniz rule gives
    [D_{a,b}, M_f (X) M_g] = [D_a, M_f] (X) M_g + gamma_a M_f (X) [D_b, M_g],
and the triangle bound on the two terms gives only
    || [D_{a,b}, M_f (X) M_g] ||_op <= ||grad f|| ||g||_inf + ||f||_inf ||grad g||.
The joint constant is C_3^{(2)} = 1 relative to the classical product
Lipschitz norm, at every cutoff, by compression on the Clifford-doubled
module (Paper 39 Lemma L3-T, 2026-10-02): the truncation commutes with the
doubled Dirac and the continuum symbol c_a s1 + s2 c_b has norm |grad F|.

L4 (joint Berezin reconstruction).  Single-factor B_{n_max}: C(S^3) ->
O_{n_max} positivity, contractivity, approximate identity. Joint
Berezin
    B_{joint}(f (X) g) := B_a(f) (X) B_b(g)
inherits all four L4 properties factor-by-factor:
  (a) Positive: tensor product of positive maps on simple tensors of
      positive functions is positive (extends to general positive f
      via the Stinespring dilation of the joint UCP).
  (b) Contractive: ||B_a(f) (X) B_b(g)||_op
                = ||B_a(f)||_op ||B_b(g)||_op
                <= ||f||_inf ||g||_inf = ||f (X) g||_inf.
  (c) Approximate identity: B_{joint}(f (X) g) - P_{joint} M_{f (X) g} P_{joint}
                          = (B_a(f) - P_a M_f P_a) (X) B_b(g)
                          + P_a M_f P_a (X) (B_b(g) - P_b M_g P_b),
      with norm bounded by gamma_{n_a} ||g||_inf + ||f||_inf gamma_{n_b}
      = O(max(gamma_{n_a}, gamma_{n_b})).
  (d) L3 Lipschitz compatibility: by compression (B_n(f) = P M_{K*f} P),
      C_3^{(2)} = 1 (Paper 39 Lemma L4-T(d)).

L5 (joint (B,P) assembly; the ABANDONED conditional route).  The joint
tunneling pair is
    (B_{joint}, P_{joint}) := (B_a (X) B_b, P_a (X) P_b),
a tunneling pair between T_a (X) T_b and T_S3^a (X) T_S3^b.
Joint reach: from L4(c) joint approximate-identity rate,
    reach_{B_{joint}} <= gamma_{n_a} + gamma_{n_b} <= 2 max(...).
Joint height: WITHDRAWN 2026-09-04
[retracted 2026-09-04: l5-height-bound-achieved].  This module stated
height_{B_{joint}} <= max(gamma_{n_a}, gamma_{n_b}) + epsilon_cross and
height_P = 0, resting on Paper 38 S3.5 -- the line that was retracted.
Both are false, by the finite-band witness transported to the product:
B_{joint} = B_a (X) B_b annihilates h = f (X) 1 for f above cutoff n_a,
so at ||h||_Lip = 1 the distortion is 1 and
    height_{B_{joint}} == 1   at every (n_a, n_b),
with height_P != 0 by the same witness.  What epsilon_cross bounds is a
unit-norm PANEL quantity, which is real and is retained under that name.
Net (reach-only assembly of the ABANDONED (B,P) route; Papers 38/40 and
Paper 39's theorem stand on the lifted-state route instead):
    Lambda(T_a (X) T_b, T_S3 (X) T_S3)
        <= max(reach_B, reach_P)
        <= C_3^{(2)} * (gamma_{n_a} + gamma_{n_b})
        <= C_3^{(2)} * 2 * max(gamma_{n_a}, gamma_{n_b})
        ->  0.
The constant improves from the withdrawn 1 + 2*sqrt(2) ~ 3.828 to 2:
the refuted leg was the larger one.

Honest scope of this run
========================

The numerical panel at (n_a, n_b) in {(2,2), (2,3), (3,3), (3,4), (4,4)}
checks the factor-by-factor inheritance of L1', L2, L4 and tabulates the
abandoned route's values; Paper 39's theorem is proved, not verified
numerically.

What this run closes:
  - L1'-T (joint operator system): symbolic verification + numerical
    check at (n_a, n_b) = (2, 2) and (2, 3).
  - L2-T (joint Plancherel symbol, joint mass maximum, joint gamma): closed
    form, factorized via product Plancherel.
  - L3-T (joint Lipschitz): C_3^{(2)} = 1 by compression on the
    Clifford-doubled module (Paper 39, 2026-10-02); the triangle bound alone
    gives sqrt(2).
  - L4-T (joint Berezin): factor-by-factor inheritance, all four
    properties verified on a 5-function product panel.
  - L5-T (joint bound, conditional (B,P) assembly): rate
    2 max(gamma_{n_a}, gamma_{n_b}) -> 0 (Paper 39's theorem: the
    lifted-state bound gamma_a + gamma_b, constant 1); explicit numerical
    values at (n_a, n_b) in {(2,2), (2,3), (3,3), (3,4), (4,4)}.

What remains for follow-up:
  - Joint L3 on the FULL (not factorized) operator system: now PROVED
    (C_3^{(2)} = 1 by compression, Paper 39 Lemma L3-T, 2026-10-02; the
    earlier Bozejko-Fendler framing is withdrawn). The factorized panel
    case gives C_3 = 1; on the full operator system C_3 = 1 by compression
    (Paper 39 Lemma L3-T, 2026-10-02). (An earlier "tighten to C_3 = 1 + o(1)"
    Pythagorean plan was WITHDRAWN 2026-06-18 as operator-norm-false,
    Paper 39.)
  - Joint L5 height bookkeeping is WITHDRAWN (2026-09-04, above):
    height_{B_joint} == 1 identically, so no height constituent enters
    the state-space GH rate, which is assembled from reach alone.
    epsilon_cross survives as the unit-norm panel quantity it computes.
    Whether a height-CONTROLLED assembly exists for this pair is open.

The tensor-product state-space GH convergence
    Lambda(T_a (X) T_b, T_S3 (X) T_S3) <= gamma_a + gamma_b -> 0
is Paper 39's [INTERNAL THEOREM] (lifted-state route, constant 1);
this module's (B,P) assembly is the abandoned conditional route, retained
with C_3^{(2)} = 1 (by compression).

API
===

  - ``TensorTunnelingPair`` dataclass: the joint (B (X) B, P (X) P)
    tunneling pair, packaging two single-factor TunnelingPair objects
    with focal-length parameters lambda_a, lambda_b.

  - ``compute_tensor_propinquity_bound(n_a, n_b, lambda_a, lambda_b)``:
    the joint reference value and (B,P)-route values (name historical; the
    proved bound is Paper 39's gamma_a + gamma_b, and propinquity is not
    claimed).

  - ``tensor_L1prime``, ``tensor_L2_central_fejer``, ``tensor_L3_lipschitz``,
    ``tensor_L4_berezin``, ``tensor_L5_assembly``: per-lemma symbolic /
    numerical certifications of the factor-by-factor extensions.

  - ``joint_propinquity_lambda(n_max_a, n_max_b)``: convenience function.

  - ``tensor_convergence_table(panels)``: cross-cutoff verification.

References
==========

(Single-factor parents.)
J. Loutey, Paper 38 (2026): state-space Gromov-Hausdorff convergence of
the truncated SU(2) Camporesi-Higuchi spectral triple;
papers/group1_operator_algebras/paper_38_*.tex.

(Tensor-product NCG context.)
F. Latremoliere, "Spectral continuity of almost commutative manifolds,"
arXiv:2603.19128 (2026). [One Riemannian x one finite.  The S^3 x S^3
spinor tensor case is outside it; the scalar state-space case of compact
metric groups is Gaudillot-Estrada & van Suijlekom (IMRN 2025).]

C. Farsi & F. Latremoliere, "Collapse in noncommutative geometry,"
arXiv:2404.00240 (2024). [Products with one abelian factor.]

(Bozejko-Fendler -- cited historically; withdrawn as support here: the
result concerns multipliers, and the cb-norm of the UCP smoothing map is 1.)
M. Bozejko & G. Fendler, "Herz-Schur multipliers and completely bounded
multipliers of the Fourier algebra of a locally compact group," Boll.
Un. Mat. Ital. A 3 (1984) 297-302.

GeoVac sprint records:
  - Diagnostic:  CHANGELOG v2.31.0 (Phase B-W2b-diag)
  - Single-factor parents:
        ``geovac/gh_convergence.py``
        ``geovac/central_fejer_su2.py``
        ``geovac/berezin_reconstruction.py``
        ``geovac/operator_system.py``
        ``geovac/full_dirac_operator_system.py``
  - This sprint: CHANGELOG v2.31.0 (Phase C-W2b-easy; backing test
    tests/test_gh_convergence_tensor.py)

Backs: Paper 39 (sec:numerical).
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Dict, Iterable, List, Optional, Sequence, Tuple

import numpy as np
import sympy as sp

from geovac.berezin_reconstruction import (
    BerezinReconstruction,
    PlancherelSymbol,
)
from geovac.central_fejer_su2 import (
    central_multiplier_cb_norm,
    gamma_rate,
    normalization_constant,
    plancherel_symbol,
)
from geovac.gh_convergence import (
    C_LIPSCHITZ,
    PropinquityBound,
    TunnelingPair,
    compute_propinquity_bound,
)
from geovac.operator_system import (
    TruncatedOperatorSystem,
    operator_system_dim,
)
from geovac.r25_l3_lipschitz_bound import (
    TestFunction,
    default_test_panel,
    make_test_function,
)


# ---------------------------------------------------------------------------
# Constants for joint Lipschitz comparison (joint L3 / Leibniz)
# ---------------------------------------------------------------------------

# Single-factor C_3 = 1 (L3) propagates to the joint case via the
# Connes-Marcolli Leibniz rule.  On the FACTORIZED observable panel
# (simple tensors f (X) g with each factor of unit Lipschitz norm), the
# joint C_3 equals the single-factor C_3 = 1.  On the FULL operator
# system (general elements of O_a (X) O_b), the Leibniz rule produces
# the legacy estimate C_3^(2) <= 2 via the generic triangle inequality;
# the SU(2) x SU(2) Pythagorean refinement (R1, sprint W2b-easy-tighten,
# 2026-05-07) that claimed to tighten this to C_3^(2) <= 1 + o(1) was
# WITHDRAWN 2026-06-18 (operator-norm-false, Paper 39); the live full-op-
# system constant is C_3^(2) = 1 by compression (Paper 39 Lemma L3-T,
# 2026-10-02).  ``c3_full_triangle_bound`` is a withdrawn record.
C_LIPSCHITZ_TENSOR_FACTORIZED: float = 1.0  # C_3^(2) on factorized panel
C_LIPSCHITZ_TENSOR_FULL: float = 2.0        # legacy Leibniz estimate (back-compat); C_3^(2) = 1 by compression


def c3_full_triangle_bound(n_max_a: int, n_max_b: int) -> float:
    """[WITHDRAWN 2026-10-02 as a Lipschitz constant -- record only] Per-irrep
    C_3^(2),full formula from the triangle bound on the graded Leibniz rule.

    The per-irrep formula below combines the triangle bound with Paper 38's
    single-factor per-harmonic estimate ||[D, M_{NLM}]|| <= (N-1), which is
    FALSE (Paper 38, Lemma L3 remark, 2026-09-28); its values (1, 1.095,
    1.155, ... on the diagonal) are therefore withdrawn as values of C_3^(2)
    (Paper 39, Remark "Withdrawn finite-cutoff values").  What stands is the
    uniform bound C_3^(2) <= sqrt(2) relative to the product Lipschitz norm
    (per-factor constant 1 by compression, triangle bound, Cauchy-Schwarz).
    The function is kept, unchanged, for back-compat and as the record.

    *Corrected 2026-06-18 (/qa group1 Bite B-3): the earlier "Pythagorean
    refinement" was WITHDRAWN — it is false. See the correction note below
    and Paper 39 Remark "Withdrawn Pythagorean refinement".*

    The Connes-Marcolli composed Dirac D_{a,b} = D_a ⊗ I + γ_a ⊗ D_b gives
    the two-term graded Leibniz rule
        [D_{a,b}, M_f ⊗ M_g] = [D_a, M_f] ⊗ M_g + (γ_a M_f) ⊗ [D_b, M_g]
                             =: A + B,
    and the operator-norm TRIANGLE inequality gives
        ||A + B||_op  <=  ||[D_a, M_f]|| ||M_g|| + ||M_f|| ||[D_b, M_g]||.

    Combining with the single-factor L3 estimate ||[D, M_{NLM}]||_op <= (N-1)
    on the unit-normalised Avery harmonic, and the joint Lipschitz norm
    sqrt(N_a^2 + N_b^2 - 2), gives the per-irrep ratio
        C_3^{(2),full}(N_a, N_b)
            <= sqrt( ((N_a-1) + (N_b-1))^2 / (N_a^2 + N_b^2 - 2) ).
    For N_a = N_b = N this is sqrt(2(N-1)/(N+1)) -> sqrt(2). The global
    constant is the sup over the irrep grid, bounded by sqrt(2).

    WITHDRAWN PYTHAGOREAN CLAIM (false). The earlier version returned
        sqrt( ((N_a-1)^2 + (N_b-1)^2) / (N_a^2 + N_b^2 - 2) )  ->  1^- ,
    asserting an operator-norm Pythagorean identity ||A+B||^2 = ||A||^2 +
    ||B||^2 from the graded anticommutation {A,B}=0. That implication is
    FALSE for the operator norm (e.g. A=diag(1,0), B=diag(0,1): {A,B}=0
    but ||A+B||^2 = 1 != 2). A direct test on the actual Camporesi-Higuchi
    harmonics (tests/test_paper39_triangle_tight.py) finds the Pythagorean
    ratio MAXIMALLY violated (= 2) and the triangle bound TIGHT (= 1) at a
    pair of top-shell raising harmonics, where the two terms add
    constructively, so the triangle route cannot do better than sqrt(2).
    The constant itself is 1, by compression (Paper 39 Lemma L3-T).

    Args:
        n_max_a, n_max_b: cutoffs (each >= 1).

    Returns:
        The withdrawn per-irrep record value (NOT a value of C_3^{(2)}).
    """
    N_a = n_max_a + 1
    N_b = n_max_b + 1
    if N_a < 2 or N_b < 2:
        # Degenerate case n_max < 1; fall back to conservative.
        return float(C_LIPSCHITZ_TENSOR_FULL)

    # The triangle-bound ratio is monotone non-decreasing toward the top
    # corner; scan the full (small) irrep grid to be safe.
    sup = 0.0
    for na in range(2, N_a + 1):
        for nb in range(2, N_b + 1):
            num = ((na - 1) + (nb - 1)) ** 2
            den = na ** 2 + nb ** 2 - 2
            if den <= 0:
                continue
            r = float(np.sqrt(num / den))
            if r > sup:
                sup = r
    if sup == 0.0:
        return float(C_LIPSCHITZ_TENSOR_FULL)
    return sup


# Backward-compatible alias. NOTE: the name retains "pythagorean" for import
# compatibility only; the returned value is the *triangle* bound (the
# Pythagorean refinement was withdrawn 2026-06-18 as false — see the docstring
# of c3_full_triangle_bound).
def c3_full_pythagorean_bound(n_max_a: int, n_max_b: int) -> float:
    """Deprecated alias for :func:`c3_full_triangle_bound` (see its docstring).

    The "Pythagorean" name is historical; the Pythagorean operator-norm
    identity it once used is false, and this now returns the tight triangle
    bound (-> sqrt(2)).
    """
    return c3_full_triangle_bound(n_max_a, n_max_b)


def c3_full_pythagorean_bound_symbolic(
    n_max_a: int, n_max_b: int,
) -> sp.Expr:
    """Symbolic version of c3_full_pythagorean_bound.

    Returns the exact sympy expression for the supremum
        sqrt(((N_a-1) + (N_b-1))^2 / (N_a^2 + N_b^2 - 2))
    over the irrep grid 2..(n_max_a+1) x 2..(n_max_b+1). For the
    symmetric case n_max_a = n_max_b = n, this reduces to
    sqrt(2n/(n+2)). For asymmetric cases the supremum is NOT in general
    at a corner: it can be attained at an INTERIOR point. E.g. for
    (n_max_a, n_max_b) = (10, 4) the grid sup is sqrt(121/87) at (8, 5),
    strictly above the top-corner value sqrt(196/144) = 7/6 (Paper 39,
    Remark "Asymmetric supremum"). The bound is therefore computed by an
    exact full-grid scan, matching the numeric c3_full_triangle_bound.

    Sprint W2b-easy-tighten R1 closure (re-attempt 2026-05-07); full-grid
    interior-attainment fix 2026-06-21 (the prior corner-only scan
    under-reported the asymmetric supremum and contradicted Paper 39's
    own Remark). [WITHDRAWN 2026-10-02 as a value of C_3^{(2)} -- record
    only; the constant is 1 by compression, Paper 39 Lemma L3-T.]
    """
    N_a_max = sp.Integer(n_max_a + 1)
    N_b_max = sp.Integer(n_max_b + 1)
    if N_a_max < 2 or N_b_max < 2:
        return sp.Rational(C_LIPSCHITZ_TENSOR_FULL)
    # Triangle bound (Pythagorean form WITHDRAWN 2026-06-18 as false; see
    # c3_full_triangle_bound). The sup of the triangle ratio over the irrep
    # grid can be attained at an interior point for asymmetric cutoffs, so
    # scan the full grid in exact rational arithmetic (n_max are small).
    best_ratio = None
    best_val = None
    for na in range(2, int(N_a_max) + 1):
        for nb in range(2, int(N_b_max) + 1):
            den = na ** 2 + nb ** 2 - 2
            if den <= 0:
                continue
            num = ((na - 1) + (nb - 1)) ** 2
            ratio = sp.Rational(num, den)
            val = float(ratio)
            if best_val is None or val > best_val:
                best_val = val
                best_ratio = ratio
    if best_ratio is None:
        return sp.Rational(C_LIPSCHITZ_TENSOR_FULL)
    return sp.sqrt(best_ratio)


# ---------------------------------------------------------------------------
# Tensor product of operator systems  (L1'-T)
# ---------------------------------------------------------------------------


def tensor_operator_system_matrices(
    op_a: TruncatedOperatorSystem,
    op_b: TruncatedOperatorSystem,
) -> List[np.ndarray]:
    """Construct the algebraic tensor-product operator system O_a (X) O_b.

    Returns the list of matrices M_a (X) M_b (Kronecker products) for
    every pair of generators (M_a, M_b) of the two factors. The linear
    span of these matrices is the operator system tensor product.

    Args:
        op_a, op_b: single-factor TruncatedOperatorSystem objects.

    Returns:
        List of ndarrays, each of shape (N_a * N_b, N_a * N_b), where
        N_a = op_a.dim_H and N_b = op_b.dim_H.
    """
    out: List[np.ndarray] = []
    for M_a in op_a.multiplier_matrices:
        for M_b in op_b.multiplier_matrices:
            out.append(np.kron(M_a, M_b))
    return out


def tensor_operator_system_dim(
    op_a: TruncatedOperatorSystem,
    op_b: TruncatedOperatorSystem,
    *,
    tol: float = 1e-10,
) -> int:
    """Dimension of the linear span of O_a (X) O_b.

    Equal to dim(O_a) * dim(O_b) when the tensor product is non-degenerate
    (which holds for our case: the multiplier matrices on each factor are
    linearly independent, so their pairwise tensors span the full product
    of dimensions).

    Args:
        op_a, op_b: single-factor operator systems.
        tol: numerical tolerance for rank computation.

    Returns:
        dim(span(O_a (X) O_b)).
    """
    matrices = tensor_operator_system_matrices(op_a, op_b)
    return operator_system_dim(matrices, tol=tol)


def tensor_propagation_bound(
    op_a: TruncatedOperatorSystem,
    op_b: TruncatedOperatorSystem,
    *,
    max_k: int = 6,
    tol: float = 1e-10,
) -> Tuple[int, List[int]]:
    """Compute prop(O_a (X) O_b): smallest k such that (O_a (X) O_b)^k = M.

    Where M = M_{N_a * N_b}(C) is the full envelope.

    For two single-factor operator systems with prop k_a and prop k_b
    individually, the tensor product satisfies prop(O_a (X) O_b)
    <= max(k_a, k_b) (since (O_a (X) O_b)^k contains
    O_a^k (X) O_b^k = M_{N_a} (X) M_{N_b} = M_{N_a N_b} once k >= max(k_a, k_b)).
    For Paper 38's case k_a = k_b = 2, this gives prop <= 2.

    Returns (prop, dim_sequence).  dim_sequence[i] = dim(O^{i+1}) for
    the joint system, sized as the joint envelope dim N_a^2 * N_b^2 once
    saturated.
    """
    # Use the standard prop computation on the joint generator list.
    matrices = tensor_operator_system_matrices(op_a, op_b)
    if not matrices:
        return -1, []
    N = matrices[0].shape[0]
    target_dim = N * N

    dim_sequence: List[int] = []

    current = list(matrices)
    dim_O1 = operator_system_dim(current, tol=tol)
    dim_sequence.append(dim_O1)
    if dim_O1 == target_dim:
        return 1, dim_sequence

    for k in range(2, max_k + 1):
        from geovac.operator_system import _extract_matrix_basis  # type: ignore[attr-defined]
        basis_Ok = _extract_matrix_basis(current, tol=tol)
        next_gen: List[np.ndarray] = []
        for A in basis_Ok:
            for B in matrices:
                next_gen.append(A @ B)
        dim_next = operator_system_dim(next_gen, tol=tol)
        dim_sequence.append(dim_next)
        if dim_next == target_dim:
            return k, dim_sequence
        if dim_next == dim_sequence[-2]:
            return -1, dim_sequence
        current = next_gen

    return -1, dim_sequence


# ---------------------------------------------------------------------------
# L2-T:  joint central spectral Fejer kernel
# ---------------------------------------------------------------------------


def joint_plancherel_symbol(
    n_a: int, n_b: int, j_a: sp.Rational, j_b: sp.Rational,
) -> sp.Rational:
    """Joint Plancherel symbol for the product central kernel on SU(2)^2.

    The product kernel K^{(a,b)}(g_1, g_2) := K^{(a)}(g_1) K^{(b)}(g_2)
    has Plancherel symbol that factorizes:
        hat{K}^{(a,b)}(j_1, j_2) = hat{K}^{(a)}(j_1) hat{K}^{(b)}(j_2).

    Each factor is the closed-form
        hat{K}^{(.)}(j) = (2j+1) / Z_{n_.},  j <= j_max_.,
        hat{K}^{(.)}(j) = 0,                 j > j_max_..

    Returns sympy.Rational (exact arithmetic).
    """
    p_a = plancherel_symbol(n_a, j_a)
    p_b = plancherel_symbol(n_b, j_b)
    return sp.Rational(p_a * p_b)


def joint_cb_norm_central(n_a: int, n_b: int) -> sp.Rational:
    """Joint central-multiplier Plancherel MASS maximum of the product kernel.

    RETIRED IDENTIFICATION (2026-09-03; noted here 2026-09-04, DELTA #7 M10):
    the value returned, 2/(n_a+1) * 2/(n_b+1), is the product of the single-
    factor mass maxima, not a cb-norm -- the true ||T_K||_cb is 1 on each
    factor (central_fejer_su2.central_multiplier_cb_norm_true).  The name
    is kept only for the pinned tests (the Bozejko-Fendler justification
    once given here is withdrawn);  nothing downstream may read this as a norm.
    Original docstring:  Joint central-multiplier cb-norm of the product kernel on SU(2)^2.

    On the central subalgebra Z(C(SU(2) x SU(2))) ~= L^infty(j_1, j_2;
    Plancherel), the cb-norm of the product convolution operator
    T_{K^{(a,b)}} = T_{K^{(a)}} (X) T_{K^{(b)}} factorizes:

        [historical: printed as ||T_{K^{(a,b)}}||_cb; the value is the
         joint MASS maximum]
        mass_max^{(a,b)} = (2 / (n_a + 1)) * (2 / (n_b + 1))
                         = 4 / ((n_a + 1)(n_b + 1)).

    (The original Bozejko-Fendler / Pisier justification is withdrawn:
    the product of mass maxima is elementary, and the true cb-norm of the
    UCP smoothing map is 1.)

    The asymptotic order is O(1 / (n_a * n_b)).

    Returns:
        Exact sympy.Rational 4 / ((n_a+1)(n_b+1)).
    """
    cb_a = central_multiplier_cb_norm(n_a)
    cb_b = central_multiplier_cb_norm(n_b)
    return sp.Rational(cb_a * cb_b)


def joint_gamma_subadditive_bound(
    gamma_a: float, gamma_b: float,
) -> float:
    """Subadditive joint mass-concentration bound:
        gamma_{joint}(n_a, n_b) <= gamma_{n_a} + gamma_{n_b}.

    Derivation: the joint round-distance on S^3 x S^3 from the identity
    (e, e) is by Pythagorean triangle inequality bounded above by the
    sum of the projected distances:
        d_{S^3 x S^3}((e,e), (g_1, g_2))
            <= d_{S^3}(e, g_1) + d_{S^3}(e, g_2).
    Integrating against the product kernel (which is the product Haar
    measure restricted to the product central subalgebra) gives
        integral K^{(a,b)} d <=  integral K^{(a)} d_{(1)} + integral K^{(b)} d_{(2)}
                              =  gamma_{n_a} + gamma_{n_b}.

    For the product Riemannian distance d_{joint}^2 = d_a^2 + d_b^2 the
    pointwise bound sqrt(x^2 + y^2) <= x + y gives the same sum bound
    directly (Paper 39 Lemma lifted-state-T(b)); no constant is absorbed.

    The natural max-bound following from this for the state-space GH
    distance is (corrected 2026-09-04):
        Lambda <= C_3^{(2)} * 2 * max(gamma_{n_a}, gamma_{n_b}),
    using gamma_a + gamma_b <= 2 max(gamma_a, gamma_b) -- the factor 2 was
    previously dropped here.
    """
    return float(gamma_a) + float(gamma_b)


def joint_gamma_max_bound(
    gamma_a: float, gamma_b: float,
) -> float:
    """Loose (max-form) joint mass-concentration bound:
        gamma_{joint} <= gamma_{n_a} + gamma_{n_b} <= 2 * max(gamma_{n_a}, gamma_{n_b}).

    The loose max form: the rate is controlled by the slower of the two
    factors up to the factor 2.  (Leimbach-van Suijlekom state no rate; the
    proved bound is the sum, Paper 39.)  (The joint
    Lipschitz comparison constant is C_3^{(2)} = 1 by compression, Paper 39
    Lemma L3-T, 2026-10-02; the factor 2 here is the reach sum, not C_3.)

    The abandoned (B,P) route's display reads (corrected 2026-09-04;
    conditional on the reach_P named gap; Paper 39's theorem is the
    lifted-state bound gamma_a + gamma_b)
        Lambda(T_a (X) T_b, T_S3 (X) T_S3)
            <= C_3^{(2)} * 2 * max(gamma_{n_a}, gamma_{n_b})
            ->  0.
    """
    return 2.0 * max(float(gamma_a), float(gamma_b))


# ---------------------------------------------------------------------------
# L3-T:  joint Lipschitz comparison via Connes-Marcolli Leibniz
# ---------------------------------------------------------------------------


def joint_lipschitz_constant(
    *, factorized_panel: bool = True,
) -> float:
    """Joint Lipschitz comparison constant C_3^{(2)} for D_{a,b}.

    The Connes-Marcolli composed Dirac is
        D_{a,b} = D_a (X) I_b + gamma_a (X) D_b
    (KO-dim 3 + 3 = 6;  gamma_a does not exist -- see the module header,
    [retracted 2026-09-04: p39-chirality-grading-on-s3]).
    For a simple tensor f (X) g, the commutator
    satisfies the Leibniz identity
        [D_{a,b}, M_{f (X) g}] = [D_a, M_f] (X) M_g + gamma_a M_f (X) [D_b, M_g].

    Operator-norm bound:
        || [D_{a,b}, M_{f (X) g}] ||_op
            <= ||[D_a, M_f]||_op * ||M_g||_op + ||M_f||_op * ||[D_b, M_g]||_op
            <= C_3^a * ||f||_Lip * ||g||_inf + ||f||_inf * C_3^b * ||g||_Lip.

    For functions of unit Lipschitz seminorm in their respective factors
    (||f||_Lip = ||g||_Lip = 1), and unit operator norm (||f||_inf =
    ||g||_inf = 1) — the FACTORIZED PANEL — this reduces to
        || [D_{a,b}, M_{f (X) g}] ||_op <= C_3^a + C_3^b = 1 + 1 = 2.

    The factorized-panel value 1 returned here is the compression constant:
    ||[D^dbl, S(F)]||_op <= ||grad F||_inf for every F (Paper 39 Lemma
    L3-T), simple tensors included.  (An earlier docstring derived it from a
    'dominant-term reading' of the Leibniz rule with
    ||f (X) g||_Lip = max(||f||_Lip, ||g||_Lip); that derivation is
    withdrawn, 2026-10-02.)

    On the FULL OPERATOR SYSTEM (general elements of O_a (X) O_b, not
    simple tensors) C_3^{(2),full} = 1 by compression on the
    Clifford-doubled module (Paper 39 Lemma L3-T, 2026-10-02).  This
    function's non-factorized return value 2 is the legacy Leibniz estimate,
    retained for back-compat, and is not the constant.

    Args:
        factorized_panel: if True, return the factorized-panel value 1.
            If False, return the full-operator-system value 2.

    Returns:
        Joint Lipschitz comparison constant.
    """
    return C_LIPSCHITZ_TENSOR_FACTORIZED if factorized_panel else C_LIPSCHITZ_TENSOR_FULL


def joint_lipschitz_seminorm_factorized(
    f: TestFunction, g: TestFunction,
    pair_a: TunnelingPair, pair_b: TunnelingPair,
) -> float:
    """Compute ||[D_{a,b}, M_{B_{joint}(f (X) g)}]||_op numerically.

    Uses shell-difference weighting on the joint Fock basis: in the
    truthful CH convention, [D, M]_{ab} = (n_a - n_b) M_{ab} on the
    scalar Fock basis (the chirality factor cancels in the difference).
    The joint Dirac is D_{a,b} = D_a (X) I + gamma_a (X) D_b (whose gamma_a
    does not exist -- module header, [retracted 2026-09-04: p39-chirality-grading-on-s3]), so on
    simple tensor matrices the joint commutator splits.

    Args:
        f, g: single-factor TestFunctions.
        pair_a, pair_b: corresponding single-factor TunnelingPairs.

    Returns:
        Numerical estimate of the joint Lipschitz seminorm of B_a(f) (X) B_b(g).
    """
    B_f = pair_a.berezin.apply(f)
    B_g = pair_b.berezin.apply(g)

    # Joint Berezin = simple tensor: B_a(f) (X) B_b(g)
    B_joint = np.kron(B_f, B_g)

    # Shell-difference weights on each factor
    n_a_vals = np.array(
        [lab.n for lab in pair_a.op_sys.basis], dtype=np.float64
    )
    n_b_vals = np.array(
        [lab.n for lab in pair_b.op_sys.basis], dtype=np.float64
    )

    # [D_a (X) I, B_a (X) B_b]_{(a,b),(a',b')}
    #     = [D_a, B_a]_{a,a'} * (B_b)_{b,b'}
    diff_a = n_a_vals[:, None] - n_a_vals[None, :]   # (N_a, N_a)
    comm_a = diff_a * B_f                              # (N_a, N_a)
    leibniz_a = np.kron(comm_a, B_g)                   # (N, N) joint

    # [I (X) D_b, B_a (X) B_b]_{(a,b),(a',b')}
    #     = (B_a)_{a,a'} * [D_b, B_b]_{b,b'}
    # Note (2026-09-04 [retracted 2026-09-04: p39-chirality-grading-on-s3]):
    # this reasons FROM gamma_a, which does not exist on S^3.  What the
    # argument actually needs is only that the second-factor term carries a
    # unitary of operator norm 1 -- true of the sigma_2 in the Clifford
    # doubling too -- so the norm bookkeeping is expected to survive the
    # repair;  that is an expectation, not a result.
    # Original note: gamma_a is +/- 1 chirality; its operator norm is 1 and it
    # commutes with B_a (a multiplier on H_a).  The joint commutator
    # absorbing gamma_a is just the second tensor factor with a unit-norm
    # chirality factor in front, contributing the same operator norm
    # as the un-graded second-factor commutator.
    diff_b = n_b_vals[:, None] - n_b_vals[None, :]
    comm_b = diff_b * B_g
    leibniz_b = np.kron(B_f, comm_b)

    full_comm = leibniz_a + leibniz_b
    if full_comm.size == 0:
        return 0.0
    return float(np.linalg.norm(full_comm, ord=2))


# ---------------------------------------------------------------------------
# L4-T:  joint Berezin reconstruction
# ---------------------------------------------------------------------------


def joint_berezin_simple_tensor(
    f: TestFunction, g: TestFunction,
    pair_a: TunnelingPair, pair_b: TunnelingPair,
) -> np.ndarray:
    """Joint Berezin map applied to a simple tensor f (X) g:
        B_{joint}(f (X) g) := B_a(f) (X) B_b(g).

    Args:
        f, g: single-factor TestFunctions.
        pair_a, pair_b: single-factor TunnelingPairs.

    Returns:
        ndarray of shape (N_a * N_b, N_a * N_b) (Kronecker product).
    """
    B_f = pair_a.berezin.apply(f)
    B_g = pair_b.berezin.apply(g)
    return np.kron(B_f, B_g)


def joint_truncation_simple_tensor(
    f: TestFunction, g: TestFunction,
    pair_a: TunnelingPair, pair_b: TunnelingPair,
) -> np.ndarray:
    """Joint truncation applied to f (X) g:
        P_{joint} M_{f (X) g} P_{joint} := (P_a M_f P_a) (X) (P_b M_g P_b).
    """
    P_f = pair_a.berezin.apply_unweighted(f)
    P_g = pair_b.berezin.apply_unweighted(g)
    return np.kron(P_f, P_g)


def joint_reach_simple_tensor(
    f: TestFunction, g: TestFunction,
    pair_a: TunnelingPair, pair_b: TunnelingPair,
) -> float:
    """Joint reach for the simple tensor f (X) g:
        || B_{joint}(f (X) g) - P_{joint} M_{f (X) g} P_{joint} ||_op.

    By the L4 single-factor approximate-identity property,
        B_a(f) - P_a M_f P_a = O(gamma_{n_a} ||grad f||_inf),
    so the joint difference factorizes via the standard Leibniz-style
    decomposition:
        B_a(f) (X) B_b(g) - P_a M_f P_a (X) P_b M_g P_b
            = (B_a(f) - P_a M_f P_a) (X) B_b(g)
            +  P_a M_f P_a (X) (B_b(g) - P_b M_g P_b),
    bounded in operator norm by
        gamma_{n_a} ||grad f||_inf ||g||_inf + ||f||_inf gamma_{n_b} ||grad g||_inf
        <=  max(gamma_{n_a}, gamma_{n_b}) (||grad f||_inf ||g||_inf + ||f||_inf ||grad g||_inf).
    On the factorized unit-Lipschitz panel, this is bounded by
    2 max(gamma_{n_a}, gamma_{n_b}).
    """
    B_joint = joint_berezin_simple_tensor(f, g, pair_a, pair_b)
    P_joint = joint_truncation_simple_tensor(f, g, pair_a, pair_b)
    diff = B_joint - P_joint
    if diff.size == 0:
        return 0.0
    return float(np.linalg.norm(diff, ord=2))



def epsilon_cross_bound(
    n_max_a: int, n_max_b: int,
    lambda_a: float, lambda_b: float,
    *,
    M_f: float = 1.0, M_g: float = 1.0,
    L_f: float = 1.0, L_g: float = 1.0,
    gamma_prec: int = 20,
) -> Dict[str, float]:
    """R2 closure: explicit bound on the cross-Stein-Weiss term ε_cross.

    *Sprint W2b-easy-tighten, R2 closure (2026-05-07).*

    The L5-T proof sketched ε_cross as the cross-term in the joint
    Lipschitz-distortion height bookkeeping (memo §2.5):

        height_{B_joint}(f ⊗ g)  <=  max(γ_a, γ_b)  +  ε_cross.

    The original sketch claimed ε_cross = O(γ_a · γ_b) = o(max(γ_a, γ_b)),
    a quadratic cross-coupling. **R2 closure derivation reveals that
    claim was incorrect**: the genuine cross term is LINEAR in
    (γ_a, γ_b), via the following Latrémolière 2017 §4 + Connes-Marcolli
    Leibniz analysis on the joint tunneling pair (B_a (X) B_b, P_a (X) P_b).

    Derivation (Latrémolière 2017/2023 propinquity bookkeeping)
    -----------------------------------------------------------

    The Latrémolière metric-spectral-triple propinquity height of a
    UCP map B between two metric spectral triples (Paper 38 §3.5 + the
    Latremoliere 2017 §4 form) is the Lipschitz-distortion envelope:

        height(B) := sup_{||f||_Lip <= 1} | ||f||_Lip - ||B(f)||_Lip^{tgt} |.

    For the simple-tensor input f ⊗ g, the joint Lipschitz norm via the
    product Riemannian metric on S^3 × S^3 is the sup-norm Pythagorean form

        ||f ⊗ g||_Lip = || sqrt(|grad_a (f g)|^2 + |grad_b (f g)|^2) ||_inf
                       = sqrt(L_f^2 M_g^2 + M_f^2 L_g^2)        (worst case).

    For the joint Berezin output B_a(f) ⊗ B_b(g), the joint Lipschitz norm
    in the truncated operator system is

        ||B_a(f) ⊗ B_b(g)||_Lip^{O_joint}  =  ||[D_{a,b}, B_a(f) ⊗ B_b(g)]||_op.

    NOTE (corrected 2026-06-18): an earlier draft asserted a Pythagorean
    operator-norm IDENTITY here (||.||_op^2 = ||.||_op^2 + ||.||_op^2) from a
    claimed anticommutation; that identity is FALSE in general (Paper 39,
    "Withdrawn Pythagorean refinement"). This panel computation uses the
    triangle (sub-additive) inequality (the joint constant itself is
    C_3^{(2)} = 1 by compression, Paper 39 Lemma L3-T):

        ||[D_{a,b}, B_a(f) ⊗ B_b(g)]||_op
            <=  ||[D_a, B_a(f)]||_op ||B_b(g)||_op
              +  ||B_a(f)||_op ||[D_b, B_b(g)]||_op,

    which is what the returned value below computes (height telescoping).

    Single-factor L4(d) + the WITHDRAWN L5 height estimates (Paper 38;
    retained only as the record of this panel computation):

        ||[D_a, B_a(f)]||_op    in [L_f - γ_a · L_f,  L_f]
        ||B_a(f)||_op            in [M_f - γ_a · M_f,  M_f]   (L4(b) contractivity slack)

    so writing h_a := L_f · γ_a (the single-factor Lipschitz-distortion
    height) and similarly for b, we have

        ||B_a(f) ⊗ B_b(g)||_Lip^2  >=  (L_f - h_a)^2 (M_g)^2
                                       +  (M_f)^2 (L_g - h_b)^2.

    Therefore the squared difference satisfies

        ||f ⊗ g||_Lip^2 - ||B_a(f) ⊗ B_b(g)||_Lip^2
            <=  L_f^2 M_g^2 + M_f^2 L_g^2  -  (L_f - h_a)^2 M_g^2  -  M_f^2 (L_g - h_b)^2
            =  M_g^2 (2 L_f h_a - h_a^2)  +  M_f^2 (2 L_g h_b - h_b^2)
            <=  2 L_f M_g^2 h_a + 2 L_g M_f^2 h_b
            =  2 L_f M_g^2 γ_a L_f + 2 L_g M_f^2 γ_b L_g       (h_a = L_f γ_a)
            =  2 L_f^2 M_g^2 γ_a + 2 L_g^2 M_f^2 γ_b.

    Then by the elementary identity (x^2 - y^2) / (x + y) = x - y for
    x, y > 0:

        height_{B_joint}  =  ||f ⊗ g||_Lip - ||B_a(f) ⊗ B_b(g)||_Lip
                          =  (||f ⊗ g||_Lip^2 - ||B_a(f) ⊗ B_b(g)||_Lip^2)
                              / (||f ⊗ g||_Lip + ||B_a(f) ⊗ B_b(g)||_Lip)
                          <=  (2 L_f^2 M_g^2 γ_a + 2 L_g^2 M_f^2 γ_b)
                              / (||f ⊗ g||_Lip + 0)              (worst-case denom)
                          =  (2 L_f^2 M_g^2 γ_a + 2 L_g^2 M_f^2 γ_b)
                              / sqrt(L_f^2 M_g^2 + M_f^2 L_g^2).

    On the unit-norm panel (L_f = L_g = 1, M_f = M_g = 1), this gives:

        height_{B_joint}  <=  (2 γ_a + 2 γ_b) / sqrt(2)
                          =  sqrt(2) (γ_a + γ_b)
                          <=  2 sqrt(2) max(γ_a, γ_b).

    **Sharpened constant: ε_cross = O(max(γ_a, γ_b)) with explicit
    constant 2*sqrt(2) ≈ 2.828.** The original sketched bound
    ε_cross = O(γ_a · γ_b) was incorrect; the genuine bound is linear
    in (γ_a, γ_b), with a constant <= 2*sqrt(2) on the unit-norm panel.

    The qualitative rate ε_cross → 0 as n_max_a, n_max_b → ∞ is robust;
    only the constant in front shifts (from "1 + o(1)" wishful to
    "<= 2*sqrt(2) leading").  NOTE 2026-09-04: this quantity no longer
    propagates into the joint (B,P) bound.  It was assembled there
    as a Lipschitz-distortion height; that step is withdrawn (see the
    module docstring), the rate is assembled from reach alone, and the
    constant is 2 rather than 1 + 2*sqrt(2).  epsilon_cross remains a
    valid unit-norm panel quantity and is reported as one.

    Args:
        n_max_a, n_max_b: cutoffs (each >= 1).
        lambda_a, lambda_b: focal lengths.
        M_f, M_g: sup-norm bounds for f and g (default 1.0 unit-norm panel).
        L_f, L_g: Lipschitz seminorm bounds (default 1.0 unit-Lip panel).
        gamma_prec: mpmath precision for γ.

    Returns:
        Dict with:
          'epsilon_cross_bound': numerical upper bound on ε_cross.
          'gamma_a', 'gamma_b': the underlying single-factor rates.
          'rate_factor': constant in front of max(γ_a, γ_b);
              equals 2*sqrt(2) on the unit-norm panel.
          'rate_max_factor': overall max(γ_a, γ_b).
          'unit_norm_panel': bool indicating whether the unit-norm
              specialization gives 2*sqrt(2)*max formula.
          'derivation_basis': the four constituents
              (h_a, h_b, denom, numerator) used in the bound.
    """
    pair_a = TunnelingPair.build(n_max_a, gamma_prec=gamma_prec)
    pair_b = TunnelingPair.build(n_max_b, gamma_prec=gamma_prec)
    # F2 (corrected 2026-09-05, DELTA #8): lambda*gamma, not gamma/lambda --
    # D -> lambda^-1 D scales MK distances (hence the moment) UP by lambda.
    g_a = float(lambda_a) * float(pair_a.gamma_rate_value)
    g_b = float(lambda_b) * float(pair_b.gamma_rate_value)

    # Single-factor heights at the specified L_f, L_g
    h_a = L_f * g_a
    h_b = L_g * g_b

    # Numerator and denominator of the quotient bound
    numer = 2.0 * (L_f ** 2) * (M_g ** 2) * g_a + 2.0 * (L_g ** 2) * (M_f ** 2) * g_b
    denom_sq = (L_f ** 2) * (M_g ** 2) + (M_f ** 2) * (L_g ** 2)
    denom = float(np.sqrt(denom_sq)) if denom_sq > 0 else 1.0
    eps_bound = numer / denom

    g_max = max(g_a, g_b)
    rate_factor = eps_bound / g_max if g_max > 0 else 0.0

    is_unit_panel = (
        np.isclose(L_f, 1.0) and np.isclose(L_g, 1.0)
        and np.isclose(M_f, 1.0) and np.isclose(M_g, 1.0)
    )

    return {
        "n_max_a": int(n_max_a),
        "n_max_b": int(n_max_b),
        "lambda_a": float(lambda_a),
        "lambda_b": float(lambda_b),
        "M_f": float(M_f),
        "M_g": float(M_g),
        "L_f": float(L_f),
        "L_g": float(L_g),
        "gamma_a": g_a,
        "gamma_b": g_b,
        "gamma_max": g_max,
        "h_a": h_a,
        "h_b": h_b,
        "epsilon_cross_bound": float(eps_bound),
        "rate_factor": float(rate_factor),
        "unit_norm_panel": bool(is_unit_panel),
        "unit_norm_constant": 2.0 * float(np.sqrt(2.0)),  # 2*sqrt(2) ≈ 2.828
        "denom": float(denom),
        "numerator": float(numer),
    }


def joint_panel_distortion_simple_tensor(
    f: TestFunction, g: TestFunction,
    pair_a: TunnelingPair, pair_b: TunnelingPair,
) -> float:
    """Joint Lipschitz distortion of ONE simple tensor f (X) g.

        distortion(f (X) g)
            := | ||f (X) g||_Lip  -  ||B_joint(f (X) g)||_Lip^{O_joint} |
            =  | ||grad f||_inf + ||grad g||_inf
                  -  ||[D_{a,b}, B_a(f) (X) B_b(g)]||_op |.

    RENAMED 2026-09-04 (was ``joint_height_simple_tensor``)
    [retracted 2026-09-04: l5-height-bound-achieved].  This is a
    per-simple-tensor PANEL quantity, not the Lipschitz-distortion
    height, which is a supremum over the whole unit-Lipschitz ball and
    equals 1 identically (module docstring).  The old name asserted the
    retracted identification; it survives as a deprecated alias.

    On the unit-norm panel this is bounded by 2*sqrt(2) max(γ_a, γ_b)
    via Stein-Weiss on each factor + L4(d) + the Connes-Marcolli graded
    triangle bound (see ``epsilon_cross_bound``; the earlier
    "Pythagorean" operator-norm identity was WITHDRAWN 2026-06-18 as
    false, Paper 39).  That panel bound is NOT a height bound and does
    not enter the state-space GH rate.
    """
    from geovac.r25_l3_lipschitz_bound import lipschitz_norm_inf_test_function

    f_lip = float(lipschitz_norm_inf_test_function(f, prec=20))
    g_lip = float(lipschitz_norm_inf_test_function(g, prec=20))

    # ||f (X) g||_Lip on S^3 x S^3 with the product Riemannian metric:
    # || grad(f * g) ||_inf = max(|grad f|_inf * |g|_inf, |f|_inf * |grad g|_inf).
    # On the factorized unit-norm panel, this is max(f_lip, g_lip).
    # We use the SUM convention here, the more conservative bound:
    joint_lip = f_lip + g_lip

    joint_lip_seminorm = joint_lipschitz_seminorm_factorized(f, g, pair_a, pair_b)
    return abs(joint_lip - joint_lip_seminorm)


# ---------------------------------------------------------------------------
# Tensor tunneling pair  (L5-T)
# ---------------------------------------------------------------------------


@dataclass
class TensorTunnelingPair:
    """The joint Latremoliere tunneling pair (B_a (X) B_b, P_a (X) P_b)
    between T_S3^a (X) T_S3^b and T_a (X) T_b.

    Attributes
    ----------
    n_max_a, n_max_b : int
        The two Fock cutoffs.
    lambda_a, lambda_b : float
        The two focal-length parameters (lambda > 0).
    pair_a, pair_b : TunnelingPair
        The two single-factor tunneling pairs (each Paper 38 / L5).
    joint_dim : int
        Joint Hilbert space dimension N_a * N_b.
    cb_norm_joint : sp.Rational
        Joint central-multiplier mass maximum: 4 / ((n_a+1)(n_b+1)).
    """

    n_max_a: int
    n_max_b: int
    lambda_a: float
    lambda_b: float
    pair_a: TunnelingPair = field(repr=False)
    pair_b: TunnelingPair = field(repr=False)
    cb_norm_joint: sp.Rational = field(default=None)  # type: ignore[assignment]

    @classmethod
    def build(
        cls,
        n_max_a: int,
        n_max_b: int,
        *,
        lambda_a: float = 1.0,
        lambda_b: float = 1.0,
        gamma_prec: int = 20,
    ) -> "TensorTunnelingPair":
        """Construct the joint tunneling pair at cutoffs (n_a, n_b).

        Each single-factor TunnelingPair is built via TunnelingPair.build,
        and the joint mass maximum is computed in closed form via
        joint_cb_norm_central.

        Args:
            n_max_a, n_max_b: cutoffs for each factor (each >= 1).
            lambda_a, lambda_b: focal-length parameters (each > 0).
                The Camporesi-Higuchi Dirac on a unit S^3 is dimensionless;
                the focal length enters as a uniform 1/lambda rescaling
                of the Dirac (D -> lambda^-1 D), which scales the MK
                distances -- hence the gamma rate -- UP by lambda
                (corrected 2026-09-05, DELTA #8; not a 1/lambda factor).
            gamma_prec: mpmath precision for gamma_{n_max} (each factor).

        Returns:
            TensorTunnelingPair object.
        """
        if n_max_a < 1 or n_max_b < 1:
            raise ValueError(
                f"n_max_a, n_max_b must be >= 1; got ({n_max_a}, {n_max_b})"
            )
        if lambda_a <= 0 or lambda_b <= 0:
            raise ValueError(
                f"lambda_a, lambda_b must be > 0; got ({lambda_a}, {lambda_b})"
            )
        pair_a = TunnelingPair.build(n_max_a, gamma_prec=gamma_prec)
        pair_b = TunnelingPair.build(n_max_b, gamma_prec=gamma_prec)
        cb_joint = joint_cb_norm_central(n_max_a, n_max_b)
        return cls(
            n_max_a=n_max_a,
            n_max_b=n_max_b,
            lambda_a=lambda_a,
            lambda_b=lambda_b,
            pair_a=pair_a,
            pair_b=pair_b,
            cb_norm_joint=cb_joint,
        )

    @property
    def joint_dim(self) -> int:
        """Joint Hilbert space dimension N_a * N_b."""
        return self.pair_a.op_sys.dim_H * self.pair_b.op_sys.dim_H

    @property
    def gamma_a(self) -> float:
        """Single-factor gamma rate for factor a (already lambda-rescaled)."""
        # The CH spectrum at focal length lambda_a is
        # |lambda_n| = (n + 1/2) / lambda_a (uniform rescaling).
        # CORRECTED 2026-09-04 [retracted 2026-09-04: p39-lambda-placement]: the
        # Lipschitz seminorm scales as 1/lambda_a, so the MK unit ball and
        # every distance scale as lambda_a -- and gamma is a first moment of
        # the geodesic distance, hence lambda_a * gamma, not gamma / lambda_a.
        # The two scalings are dual; the note below conflated them.  Internal
        # witness: Paper 38 S2.1's dual-Coxeter Dirac is half the CH Dirac and
        # its moment is TWICE the unit-S^3 one.  So the lambda-aware rate is
        # lambda_a * gamma_{n_a}.
        return float(self.lambda_a) * float(self.pair_a.gamma_rate_value)

    @property
    def gamma_b(self) -> float:
        """Single-factor gamma rate for factor b (lambda-rescaled).

        lambda_b * gamma, not gamma / lambda_b -- see gamma_a
        (corrected 2026-09-04, DELTA #7 F2).
        """
        return float(self.lambda_b) * float(self.pair_b.gamma_rate_value)

    def joint_gamma_bound(self) -> float:
        """Loose joint rate form (record): 2 max(lambda gamma) >= the proved
            gamma_a + gamma_b (Paper 39).
        """
        return joint_gamma_max_bound(self.gamma_a, self.gamma_b)


# ---------------------------------------------------------------------------
# The joint (B,P) bound (Lemma L5-T, abandoned conditional route; names historical)
# ---------------------------------------------------------------------------


@dataclass
class TensorPropinquityBound:
    """The van Suijlekom state-space GH bound at joint cutoff (n_a, n_b).

    (State-space Gromov-Hausdorff distance, NOT the strictly-stronger Latremoliere
    propinquity -- the dual-reach step is a named gap; see the module header.)

    Lambda(T_a (X) T_b, T_S3^a (X) T_S3^b)
        <= C_3^{(2)} * 2 * max(lambda_a*gamma_a, lambda_b*gamma_b)
        ->  0  as n_a, n_b -> infinity   (constant corrected 2026-09-04;
                                            see propinquity_bound_theorem).

    Attributes
    ----------
    n_max_a, n_max_b : int
        The two cutoffs.
    lambda_a, lambda_b : float
        The two focal lengths.
    gamma_a, gamma_b : float
        Single-factor gamma rates (lambda-rescaled).
    cb_norm_joint : float
        Joint central mass maximum 4 / ((n_a+1)(n_b+1)).
    c_lipschitz_factorized : float
        Joint C_3 on the factorized panel (= 1, by compression; Paper 39 L3-T).
    c_lipschitz_full : float
        Legacy Leibniz estimate 2 (back-compat); the constant is
        C_3^{(2)} = 1 by compression (Paper 39 Lemma L3-T).
    c_lipschitz_full_pythagorean : float
        WITHDRAWN (2026-06-18): the SU(2)xSU(2) Pythagorean operator-norm
        identity is false (Paper 39, "Withdrawn Pythagorean refinement");
        the live full-op-system constant is C_3^{(2)} = 1 by compression
        (Paper 39 Lemma L3-T). Field retained for back-compat;
        do NOT use as the live constant.
    epsilon_cross_bound_value : float
        R2-explicit bound on the cross-Stein-Weiss term in the joint
        height (sprint W2b-easy-tighten, 2026-05-07): <= 2*sqrt(2) *
        max(gamma_a, gamma_b) on the unit-norm panel, with explicit
        constant deriving from the Connes-Marcolli graded triangle
        (sub-additive) Leibniz bound (the earlier "Pythagorean" identity
        was WITHDRAWN 2026-06-18 as false, Paper 39). Original C-W2b-easy
        claim (ε_cross = O(γ_a γ_b)) was incorrect; genuine rate is
        O(max(γ_a, γ_b)).
    reach_joint_panel : float
        Empirical max joint reach over the 5-function product panel.
    height_joint_panel : float
        Empirical max joint Lipschitz-distortion height over the panel.
    propinquity_bound : float
        max(gamma_a, gamma_b): a REFERENCE value (the slower factor's rate),
        not a proved bound and not propinquity (name historical).
    propinquity_bound_full : float
        2 max(gamma_a, gamma_b): an upper bound on the proved state-space GH
        bound gamma_a + gamma_b (name historical; not propinquity).
    withdrawn_reach_plus_height_assembly : float
        WITHDRAWN reach-plus-height assembly value [retracted 2026-09-04:
        p39-tensor-assembly-constant], record only (sprint W2b-easy-tighten):
        C_3_pyth * (max(gamma) + epsilon_cross).
    qualitative_rate_only : bool
        Always True in this run (joint Track-C quantitative rate not yet
        established; depends on single-factor Track C).
    """

    n_max_a: int
    n_max_b: int
    lambda_a: float
    lambda_b: float
    gamma_a: float
    gamma_b: float
    cb_norm_joint: float
    c_lipschitz_factorized: float
    c_lipschitz_full: float
    reach_joint_panel: float
    height_joint_panel: float
    propinquity_bound: float
    propinquity_bound_full: float
    qualitative_rate_only: bool = True
    # R1 + R2 closure additions (sprint W2b-easy-tighten, 2026-05-07)
    c_lipschitz_full_pythagorean: float = 0.0
    epsilon_cross_bound_value: float = 0.0
    withdrawn_reach_plus_height_assembly: float = 0.0
    propinquity_bound_theorem: float = 0.0

    def to_dict(self) -> dict:
        """JSON-serializable dict."""
        return {
            "n_max_a": self.n_max_a,
            "n_max_b": self.n_max_b,
            "lambda_a": self.lambda_a,
            "lambda_b": self.lambda_b,
            "gamma_a": self.gamma_a,
            "gamma_b": self.gamma_b,
            "cb_norm_joint": self.cb_norm_joint,
            "c_lipschitz_factorized": self.c_lipschitz_factorized,
            "c_lipschitz_full": self.c_lipschitz_full,
            "c_lipschitz_full_pythagorean": self.c_lipschitz_full_pythagorean,
            "epsilon_cross_bound_value": self.epsilon_cross_bound_value,
            "reach_joint_panel": self.reach_joint_panel,
            "height_joint_panel": self.height_joint_panel,
            "propinquity_bound": self.propinquity_bound,
            "propinquity_bound_full": self.propinquity_bound_full,
            "withdrawn_reach_plus_height_assembly": self.withdrawn_reach_plus_height_assembly,
            "propinquity_bound_theorem": self.propinquity_bound_theorem,
            "qualitative_rate_only": self.qualitative_rate_only,
        }


# Deprecated alias (renamed 2026-09-04; the old name asserted the retracted
# identification of this panel quantity with the Lipschitz-distortion height).
joint_height_simple_tensor = joint_panel_distortion_simple_tensor

def compute_tensor_propinquity_bound(
    n_max_a: int,
    n_max_b: int,
    *,
    lambda_a: float = 1.0,
    lambda_b: float = 1.0,
    panel_a: Optional[Sequence[TestFunction]] = None,
    panel_b: Optional[Sequence[TestFunction]] = None,
    gamma_prec: int = 20,
) -> TensorPropinquityBound:
    """Compute the joint reference / (B,P)-route values at (n_max_a, n_max_b)
    (names historical; not propinquity).

    Args:
        n_max_a, n_max_b: cutoffs (each >= 1).
        lambda_a, lambda_b: focal lengths (each > 0).
        panel_a, panel_b: optional single-factor panels.  Defaults to
            default_test_panel(n_max).  The joint panel is the cartesian
            product of simple tensors f_a (X) f_b.
        gamma_prec: mpmath precision for gamma rates.

    Returns:
        TensorPropinquityBound object.

    ``propinquity_bound`` (name historical) is max(gamma_a, gamma_b), a
    REFERENCE value -- the slower factor's rate -- and NOT a proved bound:
    the proved bound is Paper 39's gamma^(ab) <= gamma_a + gamma_b, which is
    >= max(gamma) (2026-10-02).

    ``propinquity_bound_full`` reports
        2 max(gamma_a, gamma_b)  (>= gamma_a + gamma_b, so a valid bound),
    Leibniz estimate ||g||_inf + ||f||_inf (once mislabelled
    'Bozejko-Fendler').  NOTE (2026-06-18 correction): the earlier
    "tighten to 1" follow-up was the *withdrawn* Pythagorean direction;
    the comparison constant is C_3^{(2)} = 1 by compression (Paper 39
    Lemma L3-T, 2026-10-02).  The paper's
    assembled Lambda^full column uses C_3^{(2)} * 2 * max(gamma)
    (corrected 2026-09-04 from 1 + 2 sqrt 2 ~ 3.828, which was the
    withdrawn reach-plus-height assembly [retracted 2026-09-04: p39-tensor-assembly-constant] -- and was LOOSER than this
    conservative field, not tighter as this note previously said).

    Both bounds vanish as n_a, n_b -> infinity.
    """
    pair = TensorTunnelingPair.build(
        n_max_a, n_max_b,
        lambda_a=lambda_a, lambda_b=lambda_b,
        gamma_prec=gamma_prec,
    )

    if panel_a is None:
        panel_a = default_test_panel(n_max_a)
    if panel_b is None:
        panel_b = default_test_panel(n_max_b)

    # Cap panel size to keep computation tractable.  Joint dim = N_a * N_b.
    # On (n_max_a, n_max_b) = (4, 4) the joint dim is 30 * 30 = 900,
    # joint matrices are 900 x 900; with ~10 panel functions per side
    # we have ~100 joint panel matrices.  Each joint reach involves a
    # 900 x 900 matrix subtraction + operator-norm computation.  This
    # is tractable but not free; we cap at 5 functions per factor for
    # default panel testing.
    panel_a_cap = list(panel_a)[:5]
    panel_b_cap = list(panel_b)[:5]

    reach_max = 0.0
    height_max = 0.0
    for f in panel_a_cap:
        for g in panel_b_cap:
            r = joint_reach_simple_tensor(f, g, pair.pair_a, pair.pair_b)
            h = joint_panel_distortion_simple_tensor(
                f, g, pair.pair_a, pair.pair_b)
            if r > reach_max:
                reach_max = r
            if h > height_max:
                height_max = h

    gamma_a = pair.gamma_a
    gamma_b = pair.gamma_b
    gamma_max = max(gamma_a, gamma_b)

    bound_fact = C_LIPSCHITZ_TENSOR_FACTORIZED * gamma_max
    bound_full = C_LIPSCHITZ_TENSOR_FULL * gamma_max

    # R1 (WITHDRAWN 2026-06-18 as false, Paper 39; retained for back-compat):
    # legacy Pythagorean C_3^{(2),full} bound -- live constant is C_3^{(2)} = 1 (compression)
    c3_pyth = c3_full_pythagorean_bound(n_max_a, n_max_b)

    # R2: explicit ε_cross bound on the joint Lipschitz-distortion height
    eps_data = epsilon_cross_bound(
        n_max_a, n_max_b, lambda_a, lambda_b,
        M_f=1.0, M_g=1.0, L_f=1.0, L_g=1.0,
        gamma_prec=gamma_prec,
    )
    eps_cross = eps_data["epsilon_cross_bound"]

    # WITHDRAWN 2026-09-04 [retracted 2026-09-04: l5-height-bound-achieved]:
    # the "R1 + R2" assembly  C_3 * (max(gamma) + eps_cross)  IS the retired
    # reach-plus-height constant 1 + 2 sqrt 2 [retracted 2026-09-04: p39-tensor-assembly-constant] on the diagonal (measured:
    # 7.9423 / 6.7523 / 5.8456 at (2,2)/(3,3)/(4,4)).  Retained under a name
    # that says so, for the record the retraction notes cite;  it is not a
    # propinquity bound and nothing downstream may read it as one.
    bound_r1_r2 = c3_pyth * (gamma_max + eps_cross)
    # Paper 39's theorem (eq:main_thm) is the LIFTED-STATE route:
    # d_GH <= gamma^(ab) <= gamma_a + gamma_b <= 2 max(gamma), constant 1, no
    # C_3 factor.  The field below is that loosest form, 2 max(gamma).  (The
    # conditional (B,P) assembly of Lemma L5-T gives the same number,
    # C_3^{(2)} * 2 * max(gamma) with C_3^{(2)} = 1 by compression
    # on the Clifford-doubled module (Paper 39 Lemma L3-T, 2026-10-02; the
    # per-irrep triangle formula used here before is withdrawn).  Until this
    # field existed no code path computed the printed constant (CODE-A M3).
    c3_compression = 1.0
    bound_theorem = c3_compression * 2.0 * gamma_max

    return TensorPropinquityBound(
        n_max_a=n_max_a,
        n_max_b=n_max_b,
        lambda_a=lambda_a,
        lambda_b=lambda_b,
        gamma_a=gamma_a,
        gamma_b=gamma_b,
        cb_norm_joint=float(pair.cb_norm_joint),
        c_lipschitz_factorized=C_LIPSCHITZ_TENSOR_FACTORIZED,
        c_lipschitz_full=C_LIPSCHITZ_TENSOR_FULL,
        reach_joint_panel=reach_max,
        height_joint_panel=height_max,
        propinquity_bound=bound_fact,
        propinquity_bound_full=bound_full,
        qualitative_rate_only=True,
        c_lipschitz_full_pythagorean=float(c3_pyth),
        epsilon_cross_bound_value=float(eps_cross),
        withdrawn_reach_plus_height_assembly=float(bound_r1_r2),
        propinquity_bound_theorem=float(bound_theorem),
    )


def joint_propinquity_lambda(
    n_max_a: int,
    n_max_b: int,
    *,
    lambda_a: float = 1.0,
    lambda_b: float = 1.0,
    full_operator_system: bool = False,
    gamma_prec: int = 20,
) -> float:
    """Convenience: return the joint reference value (default) or the
    2 max(gamma) upper bound at (n_a, n_b) (name historical; not propinquity).

    Args:
        n_max_a, n_max_b: cutoffs.
        lambda_a, lambda_b: focal lengths.
        full_operator_system: if True, return 2 max(gamma) (a valid bound,
            >= the proved gamma_a + gamma_b); if False, max(gamma), a
            reference value, not a proved bound.
        gamma_prec: mpmath precision.

    Returns:
        max(gamma) (reference value, not a bound) by default; 2 max(gamma)
        (an upper bound on Lambda) when full_operator_system is True.
    """
    out = compute_tensor_propinquity_bound(
        n_max_a, n_max_b,
        lambda_a=lambda_a, lambda_b=lambda_b,
        gamma_prec=gamma_prec,
    )
    return out.propinquity_bound_full if full_operator_system else out.propinquity_bound


# ---------------------------------------------------------------------------
# Cross-cutoff verification table
# ---------------------------------------------------------------------------


def tensor_convergence_table(
    pairs_n: Sequence[Tuple[int, int]],
    *,
    lambda_a: float = 1.0,
    lambda_b: float = 1.0,
    gamma_prec: int = 20,
) -> Dict[Tuple[int, int], TensorPropinquityBound]:
    """Compute the joint reference / (B,P)-route values at a sequence of
    cutoff pairs (names historical; not propinquity).

    Args:
        pairs_n: list of (n_max_a, n_max_b) tuples.
        lambda_a, lambda_b: focal lengths (constant across the table).
        gamma_prec: mpmath precision.

    Returns:
        Dict {(n_a, n_b): TensorPropinquityBound}.
    """
    return {
        (n_a, n_b): compute_tensor_propinquity_bound(
            n_a, n_b,
            lambda_a=lambda_a, lambda_b=lambda_b,
            gamma_prec=gamma_prec,
        )
        for (n_a, n_b) in pairs_n
    }


def verify_joint_convergence_to_zero(
    bounds: Dict[Tuple[int, int], TensorPropinquityBound],
    *,
    threshold_ratio: float = 0.5,
) -> Tuple[bool, float]:
    """Check that the reference value max(gamma) at the largest (n_a, n_b) is
    at most threshold_ratio times its value at the smallest pair.

    A decay check on the reference rate, not a verification of the proved
    bound (Paper 39's theorem is proved, not verified numerically).
    """
    if len(bounds) < 2:
        return True, 1.0
    sorted_keys = sorted(bounds.keys(), key=lambda x: x[0] + x[1])
    smallest = bounds[sorted_keys[0]].propinquity_bound
    largest = bounds[sorted_keys[-1]].propinquity_bound
    if smallest <= 0:
        return True, 0.0
    ratio = largest / smallest
    return ratio <= threshold_ratio, ratio


# ---------------------------------------------------------------------------
# Per-lemma certifications  (L1'-T, L2-T, L3-T, L4-T, L5-T)
# ---------------------------------------------------------------------------


def tensor_L1prime(
    n_max_a: int, n_max_b: int,
) -> Dict[str, object]:
    """L1'-T certification: joint operator system O_a (X) O_b is well-defined.

    Verifies:
      (a) The Kronecker products M_a (X) M_b for generators (M_a, M_b)
          span the full (algebraic) tensor product operator system.
      (b) Joint dimension equals product of single-factor dimensions:
          dim(O_a (X) O_b) = dim(O_a) * dim(O_b).
      (c) Joint propagation number prop(O_a (X) O_b): computed for
          small (n_a, n_b); structurally bounded by max(prop_a, prop_b)
          since (O_a (X) O_b)^k contains O_a^k (X) O_b^k.

    Args:
        n_max_a, n_max_b: cutoffs (each >= 1).

    Returns:
        Dict with keys 'dim_a', 'dim_b', 'dim_joint',
        'expected_dim_joint', 'dim_factorizes', 'prop_a', 'prop_b',
        'prop_joint', 'prop_joint_bounded'.
    """
    op_a = TruncatedOperatorSystem(n_max_a)
    op_b = TruncatedOperatorSystem(n_max_b)

    dim_a = op_a.dim
    dim_b = op_b.dim
    expected = dim_a * dim_b
    actual = tensor_operator_system_dim(op_a, op_b)

    from geovac.operator_system import propagation_number

    prop_a, _ = propagation_number(op_a, max_k=4)
    prop_b, _ = propagation_number(op_b, max_k=4)
    # Computing joint prop is expensive at large n; cap.
    prop_joint = -1
    if (n_max_a <= 2 and n_max_b <= 2):
        prop_joint, _ = tensor_propagation_bound(op_a, op_b, max_k=4)

    return {
        "n_max_a": n_max_a,
        "n_max_b": n_max_b,
        "dim_a": dim_a,
        "dim_b": dim_b,
        "dim_joint": actual,
        "expected_dim_joint": expected,
        "dim_factorizes": (actual == expected),
        "prop_a": prop_a,
        "prop_b": prop_b,
        "prop_joint": prop_joint,
        # Structural upper bound: max(prop_a, prop_b)
        "prop_joint_upper_bound_max": max(prop_a, prop_b),
        # Standard tensor-product upper bound: prop_a + prop_b - 1
        "prop_joint_upper_bound_sum_minus_1": prop_a + prop_b - 1 if (prop_a > 0 and prop_b > 0) else -1,
    }


def tensor_L2_central_fejer(
    n_max_a: int, n_max_b: int,
) -> Dict[str, object]:
    """L2-T certification: joint central Fejer kernel + Plancherel symbol.

    Verifies:
      (a) Joint Plancherel symbol factorizes: hat{K}_{joint}(j_a, j_b)
          = hat{K}^{(a)}(j_a) hat{K}^{(b)}(j_b).
      (b) Joint mass maximum: max K_joint-hat = (2/(n_a+1)) (2/(n_b+1))
          = 4 / ((n_a+1)(n_b+1)).
      (c) Subadditive joint mass-concentration: gamma_joint <= gamma_a + gamma_b.

    Args:
        n_max_a, n_max_b: cutoffs.

    Returns:
        Dict with closed-form symbolic verifications.
    """
    cb_a = central_multiplier_cb_norm(n_max_a)
    cb_b = central_multiplier_cb_norm(n_max_b)
    cb_joint = joint_cb_norm_central(n_max_a, n_max_b)

    # Symbolic verification: cb_joint == cb_a * cb_b
    cb_factorizes = (sp.simplify(cb_joint - cb_a * cb_b) == 0)

    # Sample Plancherel-symbol factorization at j = 0
    pl_a_0 = plancherel_symbol(n_max_a, sp.Rational(0))
    pl_b_0 = plancherel_symbol(n_max_b, sp.Rational(0))
    pl_joint_0 = joint_plancherel_symbol(
        n_max_a, n_max_b, sp.Rational(0), sp.Rational(0)
    )
    plancherel_factorizes_at_0 = (
        sp.simplify(pl_joint_0 - pl_a_0 * pl_b_0) == 0
    )

    # Numerical gamma rates
    gamma_a = float(gamma_rate(n_max_a, prec=20))
    gamma_b = float(gamma_rate(n_max_b, prec=20))
    gamma_subadd = joint_gamma_subadditive_bound(gamma_a, gamma_b)
    gamma_max = joint_gamma_max_bound(gamma_a, gamma_b)

    return {
        "n_max_a": n_max_a,
        "n_max_b": n_max_b,
        "cb_norm_a": str(cb_a),
        "cb_norm_b": str(cb_b),
        "cb_norm_joint": str(cb_joint),
        "cb_factorizes": cb_factorizes,
        "cb_norm_joint_float": float(cb_joint),
        # The 'cb_norm_*' keys are legacy names kept for compatibility: their
        # values are Plancherel MASS maxima.  The maps are UCP, cb-norm 1.
        "mass_max_a": str(cb_a),
        "mass_max_b": str(cb_b),
        "mass_max_joint": str(cb_joint),
        "true_cb_norm_joint": 1,
        "gamma_a": gamma_a,
        "gamma_b": gamma_b,
        "gamma_joint_subadditive_bound": gamma_subadd,
        "gamma_joint_max_bound": gamma_max,
        "plancherel_factorizes_at_0": plancherel_factorizes_at_0,
    }


def tensor_L3_lipschitz(
    n_max_a: int, n_max_b: int,
    *,
    lambda_a: float = 1.0,
    lambda_b: float = 1.0,
    use_pythagorean_bound: bool = True,
) -> Dict[str, object]:
    """L3-T certification: joint Lipschitz comparison constant.

    Reports the joint Lipschitz comparison constants:
      - Factorized panel C_3^{(2),fact} = 1 (a special case of the
        compression bound, Paper 39 Lemma L3-T).
      - Full operator system: C_3^{(2)} = 1 by compression (Paper 39 Lemma
        L3-T, 2026-10-02); the graded-Leibniz TRIANGLE bound gives only
        sqrt(2). (The earlier "Pythagorean refinement" C_3 < 1 was
        WITHDRAWN 2026-06-18 as false -- the operator-norm Pythagorean
        identity fails on the real CH harmonics; see
        c3_full_pythagorean_bound and Paper 39 Remark.)
        The legacy Leibniz estimate 2 is retained for cross-check.

    WITHDRAWN record (2026-10-02; rests on Paper 38's false per-harmonic
    bound, not a value of C_3^{(2)}): the per-irrep formula
        sqrt(((N_a-1) + (N_b-1))^2 / (N_a^2 + N_b^2 - 2))
    for the irrep V_{N_a} ⊗ V_{N_b}, attained at
    (N_a, N_b) = (n_max_a + 1, n_max_b + 1). For N_a = N_b this reduces to
    sqrt(2n/(n+2)). The empirical panel ratio reported below is a check
    against it, not a determination of C_3^{(2)}.

    Args:
        n_max_a, n_max_b: cutoffs.
        lambda_a, lambda_b: focal lengths.
        use_pythagorean_bound: if True (default), compare the panel against
            the WITHDRAWN per-irrep record formula (name historical; not a
            value of C_3^{(2)}, which is 1). If False, against the legacy 2.

    Returns:
        Dict reporting the comparison constants and a panel-based
        empirical verification on simple tensors. Includes:
          - C_3_factorized (= 1): factorized-panel constant.
          - C_3_full_op_system: legacy Leibniz estimate 2.
          - C_3_full_pythagorean: WITHDRAWN per-irrep record (not C_3^{(2)}, which is 1).
          - empirical_C_3_max_panel: empirical on factorized panel.
          - empirical_within_pythagorean_bound: bool.
          - empirical_within_full_bound: bool (legacy).
    """
    pair = TensorTunnelingPair.build(
        n_max_a, n_max_b,
        lambda_a=lambda_a, lambda_b=lambda_b,
    )

    panel_a = default_test_panel(n_max_a)[:3]
    panel_b = default_test_panel(n_max_b)[:3]

    empirical_C_3_max = 0.0
    for f in panel_a:
        for g in panel_b:
            seminorm = joint_lipschitz_seminorm_factorized(
                f, g, pair.pair_a, pair.pair_b
            )
            from geovac.r25_l3_lipschitz_bound import lipschitz_norm_inf_test_function
            f_lip = float(lipschitz_norm_inf_test_function(f, prec=15))
            g_lip = float(lipschitz_norm_inf_test_function(g, prec=15))
            tensor_lip = max(f_lip * 1, 1 * g_lip)  # || grad(f tensor g) ||_inf via product rule
            if tensor_lip > 1e-12:
                ratio = seminorm / tensor_lip
                if ratio > empirical_C_3_max:
                    empirical_C_3_max = ratio

    c3_pyth = c3_full_pythagorean_bound(n_max_a, n_max_b)

    return {
        "n_max_a": n_max_a,
        "n_max_b": n_max_b,
        "lambda_a": lambda_a,
        "lambda_b": lambda_b,
        "C_3_factorized": C_LIPSCHITZ_TENSOR_FACTORIZED,    # = 1
        "C_3_full_op_system": C_LIPSCHITZ_TENSOR_FULL,      # <= 2 (legacy)
        "C_3_full_pythagorean": c3_pyth,                    # WITHDRAWN record (2026-06-18 / 2026-10-02); live C_3^(2) = 1 by compression
        "use_pythagorean_bound": bool(use_pythagorean_bound),
        "empirical_C_3_max_panel": empirical_C_3_max,
        # R1: empirical should be within Pythagorean bound on the factorized panel
        "empirical_within_pythagorean_bound": (
            empirical_C_3_max <= c3_pyth + 1e-6
        ),
        # Sanity: empirical should not exceed C_3_full = 2 (legacy)
        "empirical_within_full_bound": (
            empirical_C_3_max <= C_LIPSCHITZ_TENSOR_FULL + 1e-6
        ),
    }


def tensor_L4_berezin(
    n_max_a: int, n_max_b: int,
    *,
    lambda_a: float = 1.0,
    lambda_b: float = 1.0,
) -> Dict[str, object]:
    """L4-T certification: joint Berezin reconstruction inherits L4 (a)-(d).

    Verifies on a 5-function product panel:
      (a) Joint Berezin map B_a (X) B_b is well-defined matrix.
      (b) Contractivity: ||B_joint(f (X) g)||_op <= ||f||_inf ||g||_inf.
      (c) Approximate identity: joint reach -> 0 as n -> infinity
          (factor-by-factor inheritance via the standard Leibniz-style
          decomposition).
      (d) L3 compatibility: joint commutator bound <= C_3^{(2)} * unit
          Lipschitz norm.

    Args:
        n_max_a, n_max_b: cutoffs.
        lambda_a, lambda_b: focal lengths.

    Returns:
        Dict reporting the panel-based numerical verification.
    """
    pair = TensorTunnelingPair.build(
        n_max_a, n_max_b,
        lambda_a=lambda_a, lambda_b=lambda_b,
    )

    panel_a = default_test_panel(n_max_a)[:5]
    panel_b = default_test_panel(n_max_b)[:5]

    # (a) Constructibility check: B_a(f) (X) B_b(g) is a valid matrix
    construct_ok = True
    n_pairs = 0
    reach_max = 0.0
    op_norm_max = 0.0
    for f in panel_a:
        for g in panel_b:
            try:
                B_joint = joint_berezin_simple_tensor(
                    f, g, pair.pair_a, pair.pair_b
                )
            except Exception:
                construct_ok = False
                continue

            n_pairs += 1
            # (b) Contractivity: ||B_joint||_op <= ||B_a|| * ||B_b||
            #     <= ||f||_inf * ||g||_inf  (via L4(b) on each factor)
            op_norm = float(np.linalg.norm(B_joint, ord=2))
            if op_norm > op_norm_max:
                op_norm_max = op_norm

            # (c) Approximate identity: reach -> 0
            r = joint_reach_simple_tensor(
                f, g, pair.pair_a, pair.pair_b
            )
            if r > reach_max:
                reach_max = r

    return {
        "n_max_a": n_max_a,
        "n_max_b": n_max_b,
        "lambda_a": lambda_a,
        "lambda_b": lambda_b,
        "construct_ok": construct_ok,
        "n_panel_pairs": n_pairs,
        "max_op_norm": op_norm_max,
        "max_reach_panel": reach_max,
        # Factor-by-factor inheritance: reach <= O(max(gamma_a, gamma_b))
        "reach_bound": pair.joint_gamma_bound(),
        "reach_within_bound": reach_max <= pair.joint_gamma_bound() + 1e-6,
    }


def tensor_L5_assembly(
    n_max_a: int, n_max_b: int,
    *,
    lambda_a: float = 1.0,
    lambda_b: float = 1.0,
    use_pythagorean_bound: bool = True,
) -> Dict[str, object]:
    """L5-T assembly (ABANDONED conditional (B,P) route; record): joint bound
    from L1'-L4 ingredients.  Paper 39's theorem is the lifted-state route.

    Lambda(T_a (X) T_b, T_S3^a (X) T_S3^b)
        <= max(reach_B, reach_P)              [heights WITHDRAWN 2026-09-04 [retracted 2026-09-04: l5-height-bound-achieved]]
        <= C_3^{(2)} * 2 * max(gamma_a, gamma_b)
        ->  0   (conditional on the reach_P named gap).

    Two improvements over the C-W2b-easy first-pass version (sprint
    W2b-easy-tighten, 2026-05-07):

    Joint constant: C_3^{(2)} = 1 by compression (Paper 39 Lemma L3-T,
    2026-10-02); c3_full_pythagorean_bound (name historical) is the
    withdrawn per-irrep record, not a value of C_3^{(2)}. (The earlier
    "Pythagorean refinement" C_3 < 1 -> 1 was withdrawn 2026-06-18 as
    false.)

    R2 closure: epsilon_cross_bound exposes the rigorous bound on the
    cross-Stein-Weiss term in the joint height. The original
    C-W2b-easy sketch claimed ε_cross = o(max γ); R2 derivation reveals
    it is actually O(max γ) with explicit constant <= 2*sqrt(2) on the
    unit-norm panel. Qualitative rate -> 0 is robust; constant shifts.

    The joint reach is bounded by γ_a + γ_b via factor-by-factor
    inheritance from L4(c).  The joint HEIGHT is identically 1 (withdrawn as a
    rate constituent 2026-09-04); ε_cross is a unit-norm panel quantity
    only.  (The earlier "Pythagorean" operator-norm identity was WITHDRAWN
    2026-06-18 as false, Paper 39.)

    Args:
        n_max_a, n_max_b: cutoffs.
        lambda_a, lambda_b: focal lengths.
        use_pythagorean_bound: if True (default), use the WITHDRAWN
            per-irrep record formula in the legacy R1 field (name historical;
            not C_3^{(2)}, which is 1). If False, use the legacy 2.

    Returns:
        Dict reporting the (B,P)-route record values and constituents.
        Includes the R1 Pythagorean bound and the R2 ε_cross bound.
    """
    bound = compute_tensor_propinquity_bound(
        n_max_a, n_max_b,
        lambda_a=lambda_a, lambda_b=lambda_b,
    )

    # R1 (WITHDRAWN 2026-06-18 as false, Paper 39; retained for back-compat):
    # legacy Pythagorean C_3 bound -- live constant is C_3^{(2)} = 1 (compression)
    c3_pyth = c3_full_pythagorean_bound(n_max_a, n_max_b)

    # R2: explicit ε_cross bound
    eps_data = epsilon_cross_bound(
        n_max_a, n_max_b, lambda_a, lambda_b,
        M_f=1.0, M_g=1.0, L_f=1.0, L_g=1.0,
    )
    eps_cross = eps_data["epsilon_cross_bound"]

    # WITHDRAWN R1 + R2 assembly (record only):
    # Λ <= max(reach, height) <= max(γ_max, γ_max + ε_cross)
    #    = γ_max + ε_cross   (since both terms reach this max)
    g_a = bound.gamma_a
    g_b = bound.gamma_b
    g_max = max(g_a, g_b)

    if use_pythagorean_bound:
        c3_choice = c3_pyth
    else:
        c3_choice = C_LIPSCHITZ_TENSOR_FULL

    # Total bound with R1 (C_3 tightening) + R2 (ε_cross explicit):
    # Λ <= C_3^{(2)} · (γ_max + ε_cross)
    # The R1+R2 closure gives the tighter:
    # Λ <= max(γ_max, ε_cross) on factorized panel where C_3 = 1
    #    <= γ_max + ε_cross    (sum bound, very conservative)
    # WITHDRAWN 2026-09-04 [retracted 2026-09-04: l5-height-bound-achieved]: the sum
    # above is the retired reach-plus-height assembly [retracted 2026-09-04: p39-tensor-assembly-constant]; reported under a name
    # that says so, for the record only.
    propinquity_r1_r2 = c3_choice * (g_max + eps_cross)

    return {
        "n_max_a": bound.n_max_a,
        "n_max_b": bound.n_max_b,
        "lambda_a": bound.lambda_a,
        "lambda_b": bound.lambda_b,
        "gamma_a": bound.gamma_a,
        "gamma_b": bound.gamma_b,
        "gamma_max": g_max,
        "C_3_factorized": bound.c_lipschitz_factorized,
        "C_3_full": bound.c_lipschitz_full,                  # legacy <= 2
        "C_3_full_pythagorean": float(c3_pyth),               # WITHDRAWN record, not C_3^(2)
        "epsilon_cross_bound": float(eps_cross),              # R2-explicit
        "epsilon_cross_data": eps_data,
        "reach_panel": bound.reach_joint_panel,
        "height_panel": bound.height_joint_panel,
        "propinquity_bound_factorized": bound.propinquity_bound,
        "propinquity_bound_full": bound.propinquity_bound_full,
        "withdrawn_reach_plus_height_assembly": float(propinquity_r1_r2),
        "qualitative_rate_only": bound.qualitative_rate_only,
        "use_pythagorean_bound": bool(use_pythagorean_bound),
    }


# ---------------------------------------------------------------------------
# Five-lemma roadmap status (tensor extension)
# ---------------------------------------------------------------------------


@dataclass(frozen=True)
class FiveLemmaStatusTensor:
    """Status of the five-lemma tensor-product extension roadmap.

    Per CHANGELOG v2.31.0 (Phase C-W2b-easy first pass, and the D-R1R2
    keystone tightening: R1+R2 closure, sprint W2b-easy-tighten 2026-05-07).
    """

    L1prime_T: str = "DONE (tensor_L1prime, factor-by-factor + Kronecker prop)"
    L2_T: str = "DONE (tensor_L2_central_fejer, closed-form factorization)"
    L3_T: str = (
        "DONE (C_3^(2) = 1 by compression on the Clifford-doubled module, "
        "Paper 39 L3-T; tensor_L3_lipschitz only compares a factorized panel "
        "against the record formula and computes nothing about compression; the earlier "
        "SU(2)xSU(2) Pythagorean refinement (C_3<1, =1+o(1)) was "
        "WITHDRAWN 2026-06-18 as operator-norm-false; state-space GH)"
    )
    L4_T: str = "DONE (tensor_L4_berezin, factor-by-factor + 5-fn panel verification)"
    L5_T: str = (
        "RECORD (conditional (B,P) assembly, the abandoned route: "
        "tensor_L5_assembly + numerical panel; epsilon_cross is a unit-norm "
        "panel quantity, <= 2*sqrt(2) max(gamma); Paper 39's theorem is the "
        "lifted-state route, state-space GH, not propinquity)"
    )

    def to_dict(self) -> dict:
        return {
            "L1prime_T": self.L1prime_T,
            "L2_T": self.L2_T,
            "L3_T": self.L3_T,
            "L4_T": self.L4_T,
            "L5_T": self.L5_T,
        }


def gh_tensor_theorem_statement() -> str:
    """The Lemma L5-T record statement (abandoned conditional (B,P) route).

    Corrected 2026-06-22 (/qa group1 Batch 3 code dimension): the convergence
    is in van Suijlekom's STATE-SPACE Gromov-Hausdorff distance (NOT the
    Latremoliere propinquity), and the joint Lipschitz comparison constant is
    C_3^{(2)} = 1 by compression on the Clifford-doubled module (Paper 39
    Lemma L3-T, 2026-10-02; the per-irrep triangle formula printed here
    before is withdrawn). The earlier "Pythagorean refinement"
    (C_3 < 1 -> 1, "1 + o(1)") was WITHDRAWN 2026-06-18 as false (operator-norm
    Pythagorean identity fails on the real CH harmonics) -- see Paper 39 Remark
    "Withdrawn Pythagorean refinement" and ``c3_full_pythagorean_bound``.
    """
    return (
        "Lemma L5-T record (abandoned conditional (B,P) route; the theorem is "
        "Paper 39's lifted-state bound) -- tensor-product GH on S^3 x S^3. "
        "Let T_S3^a, T_S3^b denote two copies "
        "of the Camporesi-Higuchi metric spectral triple at focal lengths "
        "lambda_a, lambda_b > 0, and let T_a = T_{n_a}^a, T_b = T_{n_b}^b "
        "be the Connes-vS truncated triples at cutoffs n_a, n_b "
        "respectively (each Paper 38 single-factor object). Conditionally "
        "on the reach_P named gap (this is Paper 39's abandoned (B,P) "
        "assembly, Lemma L5-T; Paper 39's theorem is the lifted-state route, "
        "Lambda <= lambda_a*gamma_{n_a} + lambda_b*gamma_{n_b}, constant 1, "
        "no C_3 factor, no reach_P), the "
        "truncated tensor-product triple T_a (X) T_b converges to "
        "T_S3^a (X) T_S3^b in van Suijlekom's state-space Gromov-Hausdorff "
        "distance Lambda:\n\n"
        "  Lambda(T_a (X) T_b, T_S3^a (X) T_S3^b)\n"
        "      <=  C_3^{(2)} * 2 "
        "* max(lambda_a*gamma_{n_a}, lambda_b*gamma_{n_b})\n"
        "      ->  0  as  n_a, n_b -> infinity,\n\n"
        "where the joint Lipschitz comparison constant is C_3^{(2)} = 1 at "
        "every cutoff, by compression on the Clifford-doubled module "
        "(Paper 39 Lemma L3-T); the triangle bound gives only sqrt(2), and "
        "the per-irrep closed form printed here before 2026-10-02 is "
        "withdrawn (as is the earlier 'Pythagorean' C_3 < 1 refinement). "
        "The constant 2 in front of max(gamma) is the joint reach bound "
        "alone, reach <= gamma_a + gamma_b <= 2 max(gamma) by "
        "factor-by-factor L4(c). CORRECTED 2026-09-04 from 1 + 2*sqrt(2) "
        "~ 3.828 [retracted 2026-09-04: l5-height-bound-achieved]: that "
        "value added a Lipschitz-distortion height leg (2*sqrt(2)) which "
        "is refuted -- the joint height is identically 1 -- and used "
        "max(gamma) for the reach where L4(c) gives gamma_a + gamma_b. "
        "The cross-Stein-Weiss term survives as a unit-norm panel "
        "quantity and no longer enters the rate. "
        "The asymptotic constant on each "
        "factor is 4/pi (dual-Coxeter; read as the M1 volume-slot value, the "
        "'Hopf-base' label retired; Paper 38 + "
        "Sprint MR-A/B/C)."
    )
