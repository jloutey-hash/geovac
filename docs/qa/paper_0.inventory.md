# Paper 0 -- claim inventory and source notes (`/qa paper_0`)

Loop run 1, 2026-12-04. Line numbers are pre-fix (HEAD v6.27.19).

## L0a source notes (fresh Opus citation-reviewer, web)

All 12 external bibitems resolve with correct metadata (Fock Z. Phys. 98, 145; Bargmann Z. Phys. 99, 576;
Malkin-Man'ko JETP Lett. 2, 146 (1965); Fronsdal PR 156, 1665; Barut-Kleinert PR 156, 1541; de Broglie
Ann. Phys. (Paris) 3, 22; Bohr Phil. Mag. 26, 1; Brouwer-Haemers 2012; Biedenharn-Louck 1981; Kac AMM 73, 1;
Milnor PNAS 51, 542; Gordon-Webb-Wolpert BAMS 27, 134).

| Line | Sentence | Source covers | Verdict |
|---|---|---|---|
| 151 | sum (2l+1) = n^2 standard SO(3) | textbook | CORRECT |
| 152-154 | accidental degeneracy / S^3 established by Fock and Bargmann | Fock: 4D rotation group, n^2 subspace; Bargmann: L, A obey so(4) for E<0 | CORRECT |
| 155-161 | "What is new here is the specific packing algorithm" | no prior art found (one search) | UNREADABLE (novelty unprovable; low risk, scoped) |
| 532-548 | Fock projection; kernel eigenvalue 2 pi^2/n, p0 = Z/n | Fock eq. with lambda = Z/p0 = n | CORRECT |
| 671-675 | Kac / Milnor 16-d tori / GWW planar domains | as stated | CORRECT |
| 46, 772 | "bipartite bound lambda_max -> 2 d_max" | bound is textbook (Anderson-Morley; Brouwer-Haemers Cor. 3.9.2) | ABSENCE of credit (SMALL, debt); the paper's tagged result is the saturation, not the bound |
| 777-785 | [PRIOR ART] Cartesian-product path spectra | B-H Secs. 1.4.4, 1.4.6 | CORRECT |
| 926-928 | Bohr L = n hbar; de Broglie wavelengths | Bohr p. 15; de Broglie thesis Ch. 3 | CORRECT |
| 929-933 | Fock S^3 / SO(4); Bargmann algebraic | as stated | CORRECT |
| 933-937 | Malkin-Man'ko, Fronsdal SO(4,2); Barut-Kleinert transition probabilities | secondary sources (APS/JETP paywalled): Barut-Kleinert also introduced SO(4,2) | CORRECT, under-credit (SMALL, debt) |
| 937-939 | Biedenharn-Louck | 1981 monograph | CORRECT |

## L0b inventory (fresh Opus claims-reviewer)

~95 result sentences listed. All MATCHES except the rows below; the honest-scope sentences of W1-W6
(count vs label, n and spin, lambda_max one-sided pattern not monotone, kappa matched, E_n via Fock, the wall)
all MATCH their backing.

| Line | Verdict | Disposition |
|---|---|---|
| 1038 BeH+ R_eq 3.25 | CONTRADICTS (Paper 17 tab:beh 3.22; registry p17_beh_req_bohr) | **L1 OWNER-LARGE, fixed**: `\gvq{p17_beh_req_bohr}{3.22}` (C21 now holds it) |
| 58-64, 127-142, 155-161, 477-487, Table II rows 3-5 + caption, 576-582, 598-599, 604-611, 617-634, 641, 675-680 | OVERSTATES / CONTRADICTS: "full (l, m) labeling, 2l+1 states per l" at Level 3 and in every Level-5 fiber; Paper 13's basis is L = 0, l1 = l2 = l, m summed; Paper 17's core fiber is that solve; Paper 15 is (l1,m1,l2,m2), m1+m2=0 | **L2 OWNER-LARGE, fixed** (copy owners: Level 1 full; Level 4 + valence per-electron (l, m); Level 3 + core l alone; Level 2 m only). C16 `p0-level3-full-lm-label` |
| 882 "Fock-Jacobian factor 1/16" | CONTRADICTS Paper 7 (Jacobian = Omega^3; 1/16 = Omega(0)^-4) | **L3 OWNER-LARGE, fixed** (copy l.761). Family: Papers 18 (x3), 24, group3 synthesis, two test files fixed. C16 `p0-fock-jacobian-one-sixteenth` |
| 580-582 "Paper 13 implements this as a fiber bundle" | OVERSTATES Paper 13 ("uses no fiber bundle machinery") | **L4 fixed** with L2 (copy owner) |
| 144-146 "foundational to the series" | UNBACKED interpretation | S1, rode along in the L2 unit: deleted |
| 205-209, 235-238 "necessitates / requires" circles | CONTRADICTS own notes (W2) | S2, debt |
| 418-419 "traces back to two sources" | CONTRADICTS l.435 | S3, debt |
| 981-984 "regardless ... geometric packing" | CONTRADICTS l.364-368 | S4, debt |
| 43-45, 539-542, 825-830, 968-970 Casimir / label set | ABSENCE: no [PRIOR ART] credit (Paper 7 item 1 credits Pauli, Bargmann) | S5, debt |
| NITs | l.104 heading; l.376 quantifier; l.777 binary-default scope; l.796 "27 at 70" untested; l.800 subject; l.954 "feature, not a limitation"; l.590/841/1036/1040 dropped owner qualifiers; missing tier tags (abstract WALL, Conclusions); Step 1 geometry | debt |

Upgrade candidates (not applied; body-backed, PM may raise later): l.903 linear-spacing [OBSERVATION] ->
[SYMBOLIC PROOF]; lambda_max itself monotone in n_max (C_sat,n is not).
