"""Main-session (PM) token cost per tag interval, deduped by message id."""
import json, glob, os, subprocess, collections, datetime as dt
ROOT = r"C:\Users\jlout\.claude\projects\C--Users-jlout-Desktop-Project-Geometric"
REPO = r"C:\Users\jlout\Desktop\Project_Geometric"
tags = subprocess.run(["git", "-C", REPO, "for-each-ref", "--sort=creatordate",
                       "--format=%(refname:short) %(creatordate:iso-strict)", "refs/tags"],
                      capture_output=True, text=True).stdout.split("\n")
tagt = sorted((dt.datetime.fromisoformat(l.split()[1]).astimezone(dt.timezone.utc), l.split()[0])
              for l in tags if l.strip() and l.startswith("v6."))
def bucket(ts):
    for t, n in tagt:
        if ts <= t:
            return n
    return "untagged"
agg = collections.defaultdict(float)
calls = collections.Counter()
for f in glob.glob(ROOT + r"\*.jsonl"):
    seen = {}
    for line in open(f, encoding="utf8", errors="ignore"):
        try:
            d = json.loads(line)
        except Exception:
            continue
        m = d.get("message") or {}
        if isinstance(m, dict) and m.get("usage") and m.get("id") and d.get("timestamp"):
            seen[m["id"]] = (d["timestamp"], m["usage"])
    for ts, u in seen.values():
        t = dt.datetime.fromisoformat(ts.replace("Z", "+00:00"))
        c = (u.get("input_tokens", 0) or 0) + 1.25 * (u.get("cache_creation_input_tokens", 0) or 0) \
            + 0.1 * (u.get("cache_read_input_tokens", 0) or 0) + 5 * (u.get("output_tokens", 0) or 0)
        b = bucket(t)
        agg[b] += c; calls[b] += 1
for _, n in tagt:
    if n >= "v6.10" and agg.get(n):
        print(f"{n:10s} main~{agg[n]/1e6:6.2f}M  turns={calls[n]}")

print(f"untagged   main~{agg.get("untagged",0)/1e6:6.2f}M  turns={calls.get("untagged",0)}")
