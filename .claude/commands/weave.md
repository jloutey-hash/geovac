---
description: The /weave pass -- a corpus-tightening sweep. Listens for the same object played in different keys across code, papers and records, and proposes how to tie them together. Proposes only; the PM executes what the PI approves. Usage: /weave <scope> (e.g. /weave geovac, /weave sturmian, /weave paper_60), or /weave diff [<since>] for the close-out review of one effort's changes (run by /sprint-close).
---

# /weave -- tie the corpus together

PI-invoked. Created 2026-11-26 after record MH: Avery's molecular secular matrix was rebuilt from scratch while
`geovac/molecular_sturmian.py` (v0.9.34, Paper 8, since archived) already solved its one-electron problem exactly and Paper 60's own
module called the question open. QA asks whether a claim is right; /weave asks whether the corpus is whole.
The always-on companion is the memory rule `feedback_internal_prior_art.md`; /weave is the periodic sweep.

## Two modes

- **Sweep** (`/weave <scope>`): a module family, a paper, or the whole of `geovac/`. Expensive; run after a big arc
  or before outreach. First run: `docs/weave/2026-11-26_geovac.md`.
- **Diff** (`/weave diff [<since>]`, added 2026-11-26, PI-approved): the close-out review of one effort, like a PR
  review for connectedness. Scope = everything changed since `<since>` (default: the last tag before the effort
  began; `git diff --name-only <since>..HEAD` plus uncommitted changes). Cheap because the scope is small, and run
  at the moment a dropped thread forms. `/sprint-close` runs it as a step; the PI does not have to remember it.
  It is the connectedness half of a PR review; Claude Code's built-in `/code-review` is the correctness half.

### Diff mode, three questions per changed unit

1. **Internal prior art.** For each new or substantially changed module, solver, integral, record or paper result:
   does the corpus already have machinery for the same object? Search `geovac/`, `tests/`, the papers and
   `docs/predictions/` by the object's name, its equation and its physics. Report each hit as reuse it /
   cross-check against it / supersede it (say why); a hit the effort did not mention is a finding.
2. **Answered questions still marked open.** Did this effort answer something stated as open, owed, untested or
   future work anywhere else (papers, docstrings, debt files, the walls register, the atlas, the map)? Grep the
   corpus for the question in its own words and in the object's name; each locus still saying "open" is a finding.
3. **Links.** Does every new module name the paper and record it backs, does every new paper result name its
   backing test, and does every record named in a paper exist? Do new restatements in syntheses and front doors
   point at the owner?

Report: one short table (unit, finding, recommendation, cost). A diff run with no findings says so in one line.
Small findings in diff mode (a docstring pointer, a "now measured" note, a citation) are fixed by the PM in the same
close-out and listed; larger ones (a cross-check test, a merge) are proposed.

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
