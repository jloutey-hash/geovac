"""Tally subagent token usage per agent, bucket by the tag interval it ran in."""
import json, glob, os, subprocess, sys, collections, datetime as dt

ROOT = r"C:\Users\jlout\.claude\projects\C--Users-jlout-Desktop-Project-Geometric"
REPO = r"C:\Users\jlout\Desktop\Project_Geometric"
OUT = os.path.join(os.path.dirname(__file__), "agents.json")

tags = subprocess.run(["git", "-C", REPO, "for-each-ref", "--sort=creatordate",
                       "--format=%(refname:short) %(creatordate:iso-strict)", "refs/tags"],
                      capture_output=True, text=True).stdout.split("\n")
tagt = []
for line in tags:
    if not line.strip():
        continue
    name, t = line.split()
    if not name.startswith("v6."):
        continue
    tagt.append((dt.datetime.fromisoformat(t).astimezone(dt.timezone.utc), name))
tagt.sort()

def bucket(ts):
    for t, name in tagt:
        if ts <= t:
            return name
    return "untagged"

rows = []
for f in glob.glob(ROOT + r"\*\subagents\**\agent-*.jsonl", recursive=True):
    meta_f = f[:-6] + ".meta.json"
    meta = {}
    if os.path.exists(meta_f):
        try:
            meta = json.load(open(meta_f, encoding="utf8"))
        except Exception:
            pass
    seen = {}
    first = None
    model = None
    for line in open(f, encoding="utf8", errors="ignore"):
        try:
            d = json.loads(line)
        except Exception:
            continue
        ts = d.get("timestamp")
        if ts and first is None:
            first = ts
        m = d.get("message") or {}
        if isinstance(m, dict) and m.get("usage") and m.get("id"):
            seen[m["id"]] = m["usage"]
            model = m.get("model", model)
    if not first or not seen:
        continue
    u = collections.Counter()
    for v in seen.values():
        for k in ("input_tokens", "cache_creation_input_tokens", "cache_read_input_tokens", "output_tokens"):
            u[k] += v.get(k, 0) or 0
    t0 = dt.datetime.fromisoformat(first.replace("Z", "+00:00"))
    wf = os.path.basename(os.path.dirname(f)) if "workflows" in f else ""
    rows.append(dict(file=f, wf=wf, desc=meta.get("description", ""), phase=meta.get("workflowPhase", ""),
                     atype=meta.get("agentType", ""), model=model, t=first, tag=bucket(t0),
                     calls=len(seen), **u))
json.dump(rows, open(OUT, "w"), indent=1)
print(len(rows), "agents ->", OUT)
