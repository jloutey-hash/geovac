---
description: The /weave pass -- a corpus-tightening sweep. Listens for the same object played in different keys across code, papers and records, and proposes how to tie them together. Proposes only; the PM executes what the PI approves. Usage: /weave <scope> (e.g. /weave geovac, /weave sturmian, /weave paper_60).
---

# /weave -- tie the corpus together

PI-invoked. Created 2026-11-26 after record MH: Avery's molecular secular matrix was rebuilt from scratch while
`geovac/molecular_sturmian.py` (v0.9.34, Paper 8) already solved its one-electron problem exactly and Paper 60's own
module called the question open. QA asks whether a claim is right; /weave asks whether the corpus is whole.
The always-on companion is the memory rule `feedback_internal_prior_art.md`; /weave is the periodic sweep.

## What it looks for (four kinds of finding)

1. **Dropped threads.** An "open", "future work", "not tested" or "owed" item (in a paper, a docstring, a record, the
   debt files) whose answer, or whose machinery, already exists elsewhere in the corpus.
2. **Duplicates.** Two or more modules computing the same object (same integral, same eigenproblem, same basis),
   possibly to different accuracy or scope. Recommend: merge, make one call the other, or keep both as a deliberate
   cross-check (and add the cross-check test).
3. **Missing links.** Two papers, or a paper and a module, using the same object or result without citing each
   other; a module whose docstring names no paper, or a paper result whose backing module is not cited.
4. **Strengthening openings.** A place where an existing module would let a claim be tested by a second
   independent route, or upgraded from MEASURED to SYMBOLIC, or extended (another geometry, basis, molecule) at
   little cost.

Out of scope: correctness of individual claims (that is /qa), new physics proposals with no existing machinery
(that is /aha), dead ends (that is /walls; but a /weave finding may say "this wall's machinery is reusable here").

## Protocol

1. **Scope and map.** List the units in scope (modules, papers, records). For a large scope, cluster by object, not
   by file name (e.g. "two-centre integrals", "Sturmian bases", "spectral triple truncations").
2. **Read for objects.** Per unit: what object it computes or states, its inputs and conventions, its status words
   (open, owed, not tested, TODO, superseded), and what it imports or cites.
3. **Cross the clusters.** For each object, list every unit touching it, and compare: same object? same
   conventions? cited each other? consistent numbers?
4. **Verify before reporting.** Every finding is checked against the primary file (read the function, not just the
   docstring). A finding the PM cannot verify is reported as UNVERIFIED, never as a finding.
5. **Report.** One table per kind, each row: units involved (file:line), what connects them, why it matters, a
   recommendation, and the cost (small: a citation or docstring; medium: a cross-check test; large: a merge or a
   new computation). Rank by value over cost. End with the three recommendations the PM would do first.

## Rules

- Proposes only. Nothing is edited during the pass; the PI approves which items to execute.
- Sub-agent dispatch for a large scope follows CLAUDE.md sec. 13.2/13.3 (PI OK, terse prompts); sub-agents read
  and catalogue, the PM verifies and judges.
- A merge or deletion of code is never recommended without naming the tests that cover both units.
- Executed items follow the normal rules: guards written as their own step and fire-tested, papers cited by their
  permanent records, CHANGELOG entry per completed set.
