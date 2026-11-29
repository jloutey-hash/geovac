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
