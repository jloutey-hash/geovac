# Diff-check calibration, 2026-11-28

Calibration set for the /qa L1 (c') diff check (`.claude/workflows/qa-round.js`, `mode: "diffcheck"`).

- `diff_D0..D3.diff`: the fix diffs of Paper 58 loop run 1 handed to rounds 1-4. They were rebuilt by
  replaying the session's Edit calls on `papers/group2_quantum_chemistry/paper_58_abelian_residue.tex` from
  commit 70b073ba; the replay reproduced the committed text through round 6. They apply in sequence to the
  paper at 70b073ba, which reconstructs the snapshot each round read (`p58_before_round{k+1}`).
- `review_round1..4.txt`: the whole-paper reviewer reports on those snapshots. The ground truth is the
  OWNER-LARGE in or beside the diff text: round 1 L1-L7, round 2 L1-L2, round 3 L1-L3, round 4 L1-L2 (14 issues).
- `results_*.json`: workflow outputs. A blind Opus judge scored each run CAUGHT / LOCUS-ONLY / MISSED per target.
  `python tally.py` prints the table (edit its path to the file).

Scores, as run-target pairs out of 21:

| Run | Caught | Right place, weaker reason | False alarms |
|---|---|---|---|
| Sonnet | 8 | 3 | 0 |
| Opus | 6 | 4 | 1 |
| Sonnet with the far-field instruction | 8 | 3 | 2 (both UNDERSTATES rows the rubric excluded) |

Re-run when the diff-check prompt, its model, or the reviewer agent definition changes.

## Whole-paper consequence reader (2026-11-28)

One Opus `claims-reviewer` per round read the whole snapshot, the group2 synthesis, and the round's full diff, and listed
every other sentence the edits made stronger, weaker, contradicted, or orphaned. A blind Opus judge scored it against the
same 14 targets (`results_wholepaper_reader.json`). Pre-registered bar: CAUGHT on at least 4 of the 8 targets both
diff-check models missed (D0 L4 L5 L7, D1 L1 L2, D2 L2 L3, D3 L1 L2).

Result: FAIL. 0 of 8 CAUGHT, 3 LOCUS-ONLY. On all 14: 4 CAUGHT, 4 LOCUS-ONLY. Extras: 20, 18 judged plausible,
including a stale synthesis sentence contradicting the paper (D0, graded LARGE) and two defects that a later round
graded LARGE, flagged one or more rounds early (the proof sketch keeping the strong Thm 1(ii) form, flagged at D1;
"the one place", flagged SMALL at D0). Severity ran low: 4 LARGE in 32 findings. Its clearest miss is D1 L1: a theorem
narrowed by the edit, with other sentences still using the strong form. Not wired into /qa.

### Revision, scored on held-out rounds (2026-11-28) -> adopted as /qa L1 (c'')

The prompt was revised once: per edit, write down the old form of the claim, grep the paper and synthesis for it, check
each hit; check each edit's own wording against the body; no severity grading. Scored on held-out rounds from Paper 58
loop run 2 (`heldout/`: fix diffs R1+R1b and F1+F1b, with ground truth T1-T3 written from the later rounds' verified
OWNER-LARGE), two readers per round, same blind Opus judge (`results_wholepaper_reader_v2.json`).
Pre-registered bar: at least 4 of 6 reader-target pairs CAUGHT.

| Target | a | b |
|---|---|---|
| T1 four-of-four header / abstract / Scope after item 2 narrowed | CAUGHT | CAUGHT |
| T2 retitle "survives only in the abelian sector" too broad | MISSED | MISSED |
| T3 general permutation law left in the abstract | CAUGHT | CAUGHT |

4 of 6: PASS. On the run-1 tuning rounds (diagnostic, not scored): 6 of 14 CAUGHT (untuned 4), 2 of the 8 the diff check
missed (D0 L4, L5). Extras 90, 31 spurious. Held-out snapshots were the scratchpad copies of the run-2 pre-round files.
