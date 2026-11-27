---
description: End-of-sprint protocol — canonical memo, CHANGELOG, CLAUDE.md §2 one-liner, paper edits, MEMORY index
---

Close the sprint we just completed. Walk the protocol below. If a step does not apply, say so explicitly and skip it (do not silently omit).

**1. Canonical memo.** One memo per sprint, ≤ 5000 words, in `debug/sprint_<name>_memo.md`. If a memo already exists, extend it; do not create a second memo for the same sprint. If multiple sub-sprints landed in parallel, one memo per sub-sprint OR one umbrella memo with subsections (PI judgment).

**2. CHANGELOG.md entry.** Append under a new `## [vX.Y.Z]` heading with `### Added` / `### Changed` / `### Closed` subsections as appropriate. Full prose is fine here; CHANGELOG.md is the chronicle home (per CLAUDE.md §13.11).

**3. CLAUDE.md §2 one-liner.** Format:\ `**Sprint NAME (YYYY-MM-DD):** Verdict in one sentence. See debug/MEMO.md.` Strict ≤ 30 words. Do NOT compose a multi-thousand-word §2 bullet — that's the technical debt §13.11 is fighting.

**4. CLAUDE.md §3 dead-end row (only if a negative result landed).** Strict ≤ 2 sentences + memo link, in the failed-approaches table.

**5. Paper edits (only if structural findings worth keeping landed).** Edit papers in-place per §13.8. If a paper grew/shrank pages, note the diff (e.g.\ "Paper 50:\ 15 → 16 pages, three-pass clean"). Compile to verify three-pass clean before committing.

**6. MEMORY.md index entry (only if a cross-session-worthy fact landed).** Strict ≤ 200 chars in MEMORY.md, full content in a new `memory/*.md` file. Do NOT auto-create memory files for sprint outcomes — those go in CHANGELOG.md. Reserve memory for facts not derivable from the corpus.

**7. Reference tables.** If the sprint added new benchmarks, add rows to `docs/validation_benchmarks.md` (NOT to CLAUDE.md §10). If the sprint added new topic→paper mappings, add rows to `docs/topic_to_paper_lookup.md` (NOT to CLAUDE.md §11). These files are the canonical homes for those tables.

**8. Verification.** Run `/regression touched` after the sprint's code edits (cheap, 30s–2min, mechanical diff → consumer-test selection).  For sprints that span more than 2–3 modules or touched cross-cutting infrastructure (composed_qubit, inter_fiber_coupling, ecosystem_export, the JW pipeline), prefer `/regression full` — slow (~10–15 min) but catches the cross-cutting consumer rot that the diff-derived selection might miss.  Has every new equation in a paper edit got a verification test (§13.4a)?  Has the PM not modified anything in the hard-prohibitions list (§13.5)?  `/regression` is a recommended discipline, not a hard gate; surface its result honestly in the §2 one-liner and let the PI decide whether to revise the sprint scope before `/checkpoint`.

**8a. Weave the diff (added 2026-11-26, PI-approved).** Run `/weave diff` over the effort's changes: internal prior art for every new or changed unit, answered questions still marked "open" elsewhere, and missing links (module ↔ paper ↔ record). Fix the small findings in this close-out and list them; propose the larger ones. *Why:* record MH rebuilt Avery's molecular Sturmian machinery while Paper 8's solver already existed and Paper 60's own module still called the question open; the full `/weave geovac` sweep then found the same pattern corpus-wide. The connectedness check belongs at close, where the dropped thread forms.

**9. Honest scope check.** What was closed at theorem grade? What is structural sketch? What is numerical observation? What are the named open follow-ons? Write these into the memo §6 ("Honest scope") section explicitly.

After completing the protocol, summarize what you did and what is ready for `/checkpoint`.
