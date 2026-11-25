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
