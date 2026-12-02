# Paper 8 claim inventory (L0b, loop run 1, 2026-12-01)

Source: one fresh Opus claims-reviewer read the whole paper (161 result sentences): MATCHES 85, OVERSTATES 25,
CONTRADICTS 23, UNBACKED 17, PENDING-SOURCES 11 (graded below against L0a). The reviewer had no write tool; the PM
saved this file. MATCHES rows are not repeated here (re-run the inventory on changed sections only); line numbers
are pre-fix (HEAD ff206b20 + v6.27.10).

## L0a source notes (fresh Opus citation-reviewer with web, 2026-12-01)

| key | what the source covers | verdict | disposition |
|---|---|---|---|
| Fock1935 | Z. Phys. 98, 145; momentum-space H, O(4)/S^3 | CORRECT | - |
| Shibuya1965 | PRSA 286, 376; hydrogenic basis in Fock projective momentum space, H2+ (abstract only) | UNREADABLE body; "single S^3 with two poles" OVERSTATED vs own L375 | reworded to "expanded in Fock's projected momentum space, on one S^3, in the hydrogenic functions of both centers" |
| Aquilanti1986 | JCP 85, 1362; tree hyperspherical coordinates for triatomic nuclear dynamics | WRONG for "SO(4) D-matrices, R <-> pole separation" | removed from that bullet; kept for hyperspherical nuclear dynamics in the convergent-discovery paragraph |
| Aquilanti1990 (= 1996, Chem. Phys. 209, 405) | parabolic/Stark Sturmian bases for diatomics, SW via angular-momentum algebra, H2+ (abstract) | CORRECT for that; R <-> gamma not confirmed | credited for that; gamma(R) map not credited to it |
| Aquilanti2001 (= 2003, IJQC 92, 212) | elliptic (prolate-spheroidal) Sturmians in momentum space | CORRECT | now credited at Sec. beta_k (prolate separation) |
| Avery2006 / avery_book | same Kluwer 2000 book, two keys | DUPLICATE | avery_book deleted, cites merged |
| DeFazio2003 | hyperquantization: discrete polynomials, reactive n-body scattering on hyperspheres | OVERSTATED ("on S^3", "converging with GeoVac") | "on hyperspheres"; "compare GeoVac's label-first construction" |
| AquilantiCapecchi2000 | TCA 104, 183; subtitle "From semiclassical angular momentum theory to the hyperquantization algorithm" | WRONG subtitle | corrected |
| "same mathematical structure" (convergent discovery) | two Aquilanti programmes (Fock-S^3 Sturmians; nuclear hyperquantization) | OVERSTATED | split into the two strands; C16 p8-aquilanti-same-structure |
| Avery2004 (JPCA 108, 8848) | generalized Sturmian review, atomic spectra | CORRECT | - |
| Avery2004IJQC, RedWeatherford2004 | SW integrals via Fock HH; explicit SW formula | CORRECT | - |
| HerbstAveryDreuw2019 | PRA 99, 012512; CS HF, 2nd/3rd-row ATOMS; no two-centre overlap content | MISATTRIBUTED ("cross-n overlap structure is that of") | clause deleted; C16 p8-herbst-cross-n-overlap. CLAUDE.md sec. 3.5 repeats it (PI-owned) |
| Bander1966 | RMP 38, 330; O(4) of H | CORRECT | - |
| Biedenharn1981 | metadata only | UNREADABLE content | debt |
| shull_lowdin, rotenberg | JCP 30, 617; AAMP 6, 233 (coined "Sturmians") | CORRECT | "Introduced by" |
| aquilanti_avery | CPL 267, 1 (1997), later extension | OVERSTATED ("established by") | "generalized by Avery and by Aquilanti and Avery" |
| Bader1990 | QTAIM (3,-1) point (secondary) | CORRECT | - |
| Boys1970 | counterpoise/BSSE; orphan | ORPHAN | now cited at the BSSE mention |
| "Neither group previously combined these bases with qubit encoding" | no counterexample found; Paper 14 uses hydrogenic bases | UNREADABLE (negative) | "To our knowledge ... Paper 14 explores with hydrogenic bases" |
| Runge-Lenz alignment (Contribution 2) | parabolic basis of Aquilanti 1996 already A_z-aligned | OVERSTATED novelty | credited; "what is added here is that the dynamics forces it" |
| two-term identity / beta_k via prolate separation | Avery molecular Sturmians, Aquilanti 2003 elliptic Sturmians | UNREADABLE bodies | Aquilanti 2003 credited at Sec. beta_k; identity credit -> debt |

## Non-MATCHES rows and dispositions (L0b; PM-verified)

OWNER-LARGE (fixed, families gate-first in C16):
- L885-889 corollary (threshold 1.581, mixed beta conventions, contradicted by test_molecular_sturmian::test_h1s_beta_above_threshold) -> DELETED. C16 p8-failure-threshold-1581.
- L841-847 thm:failure quantifier (every k > 1; counterexample Z_A=2, Z_B=1, p0=2) -> restated conditionally on p0^2/2 > Z_B p0 + Z_A/p0 (LiH). Proof's mixed-convention "For binding ... beta_eff" sentence replaced by the exact condition. C16 p8-failure-unscoped.
- L892-897 "independent of the number of electrons ... exhaustively verifies" -> DELETED.
- L1123-1129 "the Sturmian approach fails for heteronuclear molecules ... all ... due to this p0 incompatibility" -> scoped to the single-n shared-p0 model, LiH.
- L1422-1426 Conclusion "no shared p0 ..." + "verified across 15 versions by the predicted mechanism" -> DELETED.
- L1100 cor:dual_p0 universal -> restated as the v0.9.34 LiH record; "geometric mean" -> "one value". C16 p8-no-shared-p0-universal (Paper 11 L143 restatement fixed).
- L905-937 thm:uniform: proof applies the one-centre virial theorem to the two-centre V_mol (PM re-derived: <V> = -p0^2/(beta + R beta')) -> scoped to one-center Coulomb Sturmians (what test_diagonal_theorem_virial_and_value backs); molecular case: first equality only. C16 p8-uniform-diagonal-molecular (synthesis "generalized eigenvalues eps_k = ..." fixed).
- L1002 thm:structural "orthonormal Sturmians, S = 1" -> "held constant in the model" (abstract/conclusion premise); identity "taken to obey". C16 p8-structural-orthonormal-premise. Premise copied into Contribution 8 and the intro.
- L1297 / L123 multi-electron "extends" -> "a multi-electron analog" (body L1237). C16 p8-multi-electron-extends.
- L202, L115, L837 Contribution 6 / intro / section title -> scoped ("Why atom-centered Sturmians fail in the single-n model").
- L371, L396 (molecular field "acts as an SO(4) rotation"; "does not couple different n-shells") -> scoped to the model.
- L1112 "hydrogenic basis, where the block-diagonality constraint forbids cross-n coupling" -> DELETED.
- L487 "full SO(4) symmetry" (homonuclear) -> DELETED (contradicts L397 and record SY).
- s-p cluster (L229, L426, L474-479, L1360-1365, L1400) -> scoped to thm:selection (2s with 2p0).

UNBACKED -> BUILD: H2+ energy -1.1026 (independent CS route): `tests/test_paper8_lih_beta.py::test_h2plus_energy_by_the_coulomb_sturmian_route`, fire-tested 2/2. Prose now states what the tests check; "all n=3 > 2.3" -> "lowest n=3 sigma > 2.3".

SMALL fixed in opened units: L385 "exactly" -> "one known cost"; L978-987 "exhaustively ... explains why" -> "tested ... proves a structural theorem"; egg "prolate spheroid with a fat end" (L189, L501, L1395) -> "egg-shaped".

Open (to L1 / debt): prolate-equation signs L758-777 (verify against code); ERI counts 107 / 3800 (UNBACKED, BUILD candidate); beta spread 0.85-2.55 (UNBACKED); L1294 ceilings (UNBACKED, He only); L1305 (d) "nonorthogonal bases structurally disadvantaged" (one basis); L1243 "no variant overcomes the tradeoff"; L579 Fiedler sentence missing [UNVERIFIED]; L94 vs L1441 "resolution"; L1258 Paper 7 vs Paper 22 credit; L1449 H2+ "machine precision" next to R_eq; Sturmian Pauli count unregistered; k of the He table's CS energies unstated; standard FCI uses optimized Z_eff (unstated); p0 not printed in thm:lih_beta; two-term identity credit (Avery); loutey_fci cited for FCI-M material; nits per reviewer list.
