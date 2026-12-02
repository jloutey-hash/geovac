# Paper 60 — claim inventory

Created 2026-11-24 by /qa paper_60 (loop run 1 under v6.14.0). Line numbers are the run's snapshot; search by quoted
text. L0b grades prior-art sentences against the L0a source notes below.

## L0a source notes (2026-11-24; two fresh Opus citation reviewers, PM-verified)

Primary text read by the PM this run: Avery's PhD thesis (DIKU 2011, open access), whose appendix reprints the
Avery & Avery chapter "The Generalized Sturmian Method" (thesis PDF pp.182-209).

| key | what the source covers | verdict / action |
|---|---|---|
| averyphd | Ch.6 reprint: Goscinski weighted equation, weighted orthonormality (6.10), atomic secular eq. (6.35), T' pure numbers. p.12: "The Goscinskian basis is unsuitable for calculating ground states of the heliumlike isoelectronic series to high precision (see Section 6.3) ... Values calculated using 102 isoenergetic configurations based on Coulomb Sturmians ... Table F.1 ... -2.90250 Hartrees", in "a different generalized Sturmian basis". Sec. 6.3: the Goscinskian limit for many electrons is the bare-nucleus V0. Sec. 6.3 eqs. 6.46-6.61: isoenergetic configurations from Coulomb Sturmians, [T - k S]B = 0 with a generalized Shibuya-Wulfman matrix. | PM-verified (pp.10-12, 23-25). The paper's "ordinary variational CI, HC = ESC" (relayed) contradicted it: FIXED (C16 `p60-avery102-ordinary-ci`). |
| avery2006 | Book; not reachable. Table F.1 holds the 102-configuration result. | UNREADABLE |
| avery2017 | Book; not reachable this run. The corpus read it directly 2026-10-09 (CHANGELOG v5.20.7): general-V0 = eqs. (7.13), (7.59); identity-form molecular secular equation in "Molecular spectra"; SW integrals as (n/k)<chi'|1/r_a|chi>. | Kept on the 2026-10-09 direct read. Note: averyphd's molecular N-electron equation (15.1.12) and the chapter's (6.61) carry a metric; these are atom-centred / Coulomb-Sturmian constructions, consistent with the paper's split (identity form only for molecular-Sturmian configurations). |
| (uncited) in-out / split-shell mechanism credited to Avery (l.~395, ack, Avery map l.158, l.327) | No readable Avery text contains it. Source in the corpus record: a PI-relayed source with book access (memory `avery_method_and_prior_art_gaps` item 4; CHANGELOG v5.10.13). | UNREADABLE. Raised to the PI (Avery-facing). |
| avery1989 | J. Avery alone, hyperspherical harmonics (1989); cited at l.158 for "the generalized-Sturmian method of Avery and Avery". | SMALL (debt) |
| averymsc | Title per Herbst et al. 2019 ref. [52]: "The generalised Sturmian method", M.Sc. thesis, Copenhagen 2008. The bibitem's subtitle was unverified. | FIXED (subtitle deleted) |
| goscinski2002 | Uppsala Report 217 (1968) republished; Avery credits Goscinski with eq. 6.9. | CORRECT |
| herbst2019, calderini2012 | Atoms-only CS Hartree-Fock; CS vs Slater. | CORRECT / UNREADABLE (abstract) |
| babbush2018, su2021, babbush2019, koridon2021 | Plane-wave / first-quantized / localized-orbital resource papers. | CORRECT (su2021's O(eta log N) qubits from the body, not read) |
| lowchuang2019 | Qubitization. | CORRECT |
| liang2022 | Variational GE solver; error factor 1/lambda_min(B); no qubitization or T-gate analysis. | Cited for qubitization cost (l.185): FIXED (dropped). "block-encoded" (l.759): FIXED. |
| baek2023 | NOQE: HC = ESC solved classically, S thresholded below 1e-4. | "block-encoded" (l.759): FIXED |
| rajchel2025 | Rajchel-Mieldzioc, Plis, Zak; singular-value-minimum scan; PRR 8, 023192 (2026). | CORRECT (W7 clean) |
| gslw2019, cks2017 | GSLW Thm. 73 lower bound, Cor. 67 x^{-c}; CKS linear systems. | CORRECT |
| monkhorst_jeziorski1979 | Abstract: "instabilities due to overcompleteness ... do not appear at all". Body unread (the paper says so). | CORRECT (abstract) / UNREADABLE (body) |
| amos_hall1961, king1967, lowdin1955, prosser_hagstrom1968, burton2021 | Corresponding orbitals; nonorthogonal determinant algebra. | CORRECT (abstracts) |
| shibuya1965, wulfman_takahata1967 | Records only; Avery's own historical note credits SW integrals to Shibuya-Wulfman 1965. | UNREADABLE (disclosed). Ack "as are the Shibuya-Wulfman integrals": FIXED (credited to shibuya1965). |
| red_weatherford2004 | General formula for the SW matrix in a CS basis. | CORRECT |
| jordan1875, bjorck_golub1973, halmos1969, bottcher_spitkovsky2010, loring2014 | Principal angles; two-subspace theory; Loring's 1/2 sin 2theta. | CORRECT |
| eijkhout_vassilevski1991 | CBS constant gamma; cond = (1+gamma)/(1-gamma). | "condition number is the CBS constant": FIXED (sigma_max is the constant) |
| kac_murdock_szego1953 | Pure Toeplitz extreme eigenvalue, c_1 = pi^2 (via Boettcher-Widom). | Scope FIXED ("stated there for Toeplitz sections") |
| bottcher_widom2005 | STATE eq. (1) (proofs KMS/Parter/Widom); c_alpha as Dirichlet eigenvalue; Wirtinger-Sobolev. | "proves" / "needs" / "their observation": FIXED |
| dlmf | 10.32.10, 10.40.2; the pi/4 is the branch phase. | CORRECT |
| ahmad2018 | Banded-Toeplitz pencils T_n(g)^{-1}T_n(f), asymptotic expansion (secondary description; full text not reachable). | "exactly this preconditioned pencil" OVERSTATED: FIXED (banded-Toeplitz analogue; tau identity stated as such, not attributed) |
| serra1997, hartman_wintner1954, jaffard1990, grochenig_leinert2006, slater_koster1954, lowdin1950 | Secondary-consistent; primaries paywalled. | UNREADABLE; Loewdin "is the property" -> "underlies": FIXED |
| batenkov_demanet_goldman_yomdin2019 | 1-D sinc Gramian; lambda_min order 2(l-1); SIMAX 41 (2020). | "cluster-size phenomenon of BDGY" -> collinear case only: FIXED |
| driscoll_fornberg2002, barthelme_usevich2021, klappenecker2001, rokob2008 | Flat RBF limit; DCT/DST quantum; Loewdin symmetry conditions. | CORRECT |

Metadata debt (SMALL): BDGY journal version; Boettcher-Widom volume (OT 171?); rokob2008 issue/pages; first-page-only
page ranges (15 items).

## L0b inventory (2026-11-24; three fresh Opus claims reviewers, l.1-721 / 722-1220 / 1221-end; PM-verified)

Rows not listed graded MATCHES (backing loci in the reviewers' compact lists; the snapshot is the v6.14.2 tree plus
the L0a fixes). Verified non-MATCHES rows on load-bearing text, fixed as OWNER-LARGE under the families rule:

| family | loci | backing | verdict | fix (C16) |
|---|---|---|---|---|
| A. sublinearity "belongs to the growth rule rather than to the construction" | abstract, l.90, l.476-488, l.608, Conclusion; synthesis x2, INDEX, claims register | `test_paper60_full_shell_family.py`: full-shell total stays below 1 (0.867 -> 0.911) | CONTRADICTS | strength and trend depend on the growth rule (`p60-sublinear-not-construction`) |
| B. "the conditioning law has an exact derivation"; "exponent is exactly 2" | l.854, l.878, l.887-889 | KMS / Boettcher-Widom for Toeplitz sections; the symbol fails the hypothesis (test_bottcher_widom_smoothness_hypothesis_fails) | OVERSTATES (tier) | leading-order reading confirmed by measurement; eq. now "\simeq", round 5 (`p60-sigma-law-exact-derivation`) |
| C. "the metric does not compound / one-electron, not N-electron" | abstract, sec:manyelectron title + body, l.1650, Conclusion; Paper 58 l.1100; Avery map; matrix row; archive | compound-matrix identity holds for the PRODUCT metric; the N-electron GS metric is V_0-weighted (a sum); the SW half of `test_paper60_manyelectron_metric_does_not_compound` takes compounds of I | OVERSTATES (scope leap) | product-metric identity only; N-electron step not made (`p60-metric-one-electron`); matrix row BACKED-WEAK, test owed |
| D. lever "established for M = 2 and non-collinear M = 3" | abstract, l.934, l.1401, l.1526, Conclusion; synthesis, INDEX, matrix | preconditioner built only on water's bent A_1 (`test_lever_transfers_to_water_A1_block`); mcentre test measures orders only | OVERSTATES (quantifier) | M = 2 and water's bent A_1 (`p60-noncollinear-m3-established`) |
| E. abstract "circuit is analysed, not compiled" | abstract l.135 | owner Scope: "standard but not laid out here" | STRONGER | "cited, not compiled" (`p60-circuit-analysed`) |

SMALLs fixed inside the opened units: l.771 general-V0 collapse tagged [SYMBOLIC] by eq:W_diagonal (C8.15); sigma-basis
"no preconditioner of that kind exists" -> "none tested helps; centre-block-diagonal provably cannot" (body, abstract,
Conclusion); l.1636 "validated at" -> "to be validated at"; the acknowledgments' credit/citation mismatch (L0a edit).

All other non-MATCHES rows (SMALL / NIT / UNBACKED) are in `docs/qa/paper_60.debt.md`, run-1 L0b block.


## L0a source notes, loop run 3 (2026-11-30; scoped to citations new/re-worded since v6.17.0; one Opus citation reviewer)

0 WRONG; 1 OVERSTATED (SMALL, fixed before L0b: abstract "Avery and Avery's remedy" -> "... for the two-center
density expansion applied here to the metric", copying body l.1207-1210). The avery2017 book was unreachable this
run; its new citing sentences agree with the 2026-10-09 direct read (CHANGELOG v5.20.7/v5.20.8).

| key | what the source covers | verdict / action |
|---|---|---|
| li2025effective | arXiv:2510.08088 (v1 2025-10-09, v3 2026-08-29), Li, Ong, Lin, Chen, Lin, Hsieh. Abstract: Feshbach effective-Hamiltonian subspace eigenvalue algorithm; eigenvalues via "a local secant fixed-point search" needing O(log log(1/eps)) evaluations "under stated local regularity conditions". Body unread. | CORRECT (l.771-773) |
| hartman_wintner1954 | Amer. J. Math. 76 (1954) 867-882. Secondaries (Basor-Boettcher-Ehrhardt, Bull. AMS 59 (2022)) credit it with: spectrum of a selfadjoint Toeplitz operator = convex hull of the symbol's essential range. Primary paywalled. | CORRECT on secondaries / primary UNREADABLE (l.1181-1185). Debt: page range. |
| avery2017 (new l.1628, l.1639-1647; restated l.149-156, l.1805-1807, l.1859-1862) | Book unreachable this run. Agrees with the 2026-10-09 read: identity-form molecular secular equation keeps T0 diagonal with numerically found beta; general-V0 form = (7.13)/(7.59). Normalization and T0/T' definitions agree with averyphd (6.10), (6.35). Faithful TB = p N B is eq:general_v0 normalized; not claimed as new. | UNREADABLE this run; attribution split CORRECT on the prior read. NIT: cite placement after "T0 included" (l.1640). |
| avery2017 (H2+ table, l.328-333) | Ch. 8, column a, 11 values R = 0.1-8 (tests/test_paper60_avery_h2p_table.py); v5.20.7 read. | UNREADABLE this run; agrees with the record |
| avery2017/avery2013 remedy (abstract) | Phase-out of smallest eigenvectors is Avery's remedy for the two-centre density expansion; body l.1207-1210 scoped. | OVERSTATED (SMALL) -> fixed |
| serra1997 (re-worded l.1341-1343, l.1357-1359) | Math. Comp. 66 (1997) 651-665; band-Toeplitz preconditioners sharing the symbol's zeros. Paper applies the argument to Toeplitz-minus-Hankel without attributing that case to Serra. | UNREADABLE (primary), secondaries consistent; CORRECT scoping |
| loutey_paper8 (internal) | Paper 8 sec. "The beta_k Eigenvalue Problem". | CORRECT |
| loutey_paper58 (internal) | Paper 58 sec:continuous. | CORRECT |
| kac_murdock_szego1953, bottcher_widom2005 (re-worded) | Run-1 note stands; rewording narrows. | CORRECT |


## L0b inventory, loop run 3 (2026-11-30; scoped to the hunks since v6.17.0 + whole-paper absences/later records)

~50 result sentences in the changed ranges (abstract l.104-163, l.328-333, 770-776, 883-925, 1177-1184, 1328-1375,
1543-1546, the new Avery molecular-Sturmian H2/LiH material l.1628-1735, 1753-1809, Conclusion 1859-1873).
All MATCHES except:
- l.1808-1809 OVERSTATES, OWNER-LARGE (C8#31): H2 crossing restated against LiH's "favours the standard posing"
  without the energy gap. FIXED (adds "the standard CI there still 1 to 8 mHa lower", copied from body l.1727;
  backing tests/data/avery_h2_l3.json gaps 1.56-7.94 mHa). C16 p60-h2-crossing-no-energy-gap.
- l.1726-1728 CONTRADICTS (SMALL, number vs stored data; fixed in the unit the LARGE opened): "both lie 14 to 21 mHa
  above the exact energy" -> 11 to 21 (setup A standard CI above the crossing 11.2-12.2 mHa above E_exact(R=2.0) =
  -1.638133; Avery max 20.9 mHa at R=1.4). The same wrong summary stands in the dated record
  docs/predictions/2026-11-27_avery_h2_L3.md l.157 (record, not edited).
- SMALL to debt: "cond(N) rises with K" (abstract l.155, body l.1651) dips ~1e-6 at several steps; abstract and
  Conclusion drop "evaluated at the identity-form energy" for the faithful norms.
- NITs to debt: "within 1.5%" is 1.53% at R1.4_nb3; "costs 50-64x the 1-norm" (raw 1-norm ratio is 3.3-15.2;
  cost-model qualifier covers it); Conclusion "beyond the range measured" understates LiH (r > 1 everywhere);
  introduction roadmap omits sec:manyelectron; two of three mixed-scale ERI checks record-only (l.1641-1643).
Absences: credit, tier tags and hypotheses of the Avery results reach abstract and Conclusion; acknowledgments
claim only the measurements. Later records: H2 MH -> robust -> faithful -> L3 -> span; LiH L1 -> L2 -> plateau ->
L3; the paper reflects the latest of each.

## Loop run 5 (2026-12-02): units merged from the archived Paper 8

L0a: no new citations (none added by the merge). L0b (fresh Opus, changed units + summary-surface absences): 29 rows,
15 MATCHES, 2 OVERSTATES, 6 UNBACKED, 1 CONTRADICTS, 5 absences; 0 OWNER-LARGE. Dispositions:
- sec:he_ci "six configuration weights" -> "six distinct" (test counts distinct values).
- sec:he_ci Sturmian Pauli counts 280 / 14,047 and 1-norms 25.3 / 235 / 265.8 (k = 1.812; 1.999): UNBACKED -> BUILD
  `tests/test_paper60_he_sturmian_qubit.py` (OpenFermion tensor route, independent of the registry's debug builder;
  280 / 25.3312, 14047 / 234.7945 reproduced); comparator named (hydrogenic encoding, fixed Z = 2, physical h1); k = 1.999 printed.
- sec:he_ci generalized variant vs the Conclusion's "no self-consistency": named as the self-consistent trial-energy
  implementation of geovac/sturmian_solver.py, distinct from Eq. secular.
- sec:dmatrix_model overlaps -0.47 / -0.52 / +0.35: UNBACKED values -> BUILD
  `test_paper8_overlap_cross_n.py::test_cross_n_overlap_values_at_lih_distance`; p0 = 1 stated.
- LiH paragraph: "4e-5" -> "relative, four shells per center" (record L1b); 1pi route stated (prolate solver).
- Absences (abstract / roadmap / conclusion / acknowledgments omit the guardrail and He CI): SMALL / NIT -> debt.
