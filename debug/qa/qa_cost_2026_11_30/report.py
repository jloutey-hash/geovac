import json, os, collections, sys, re
rows = json.load(open(os.path.join(os.path.dirname(__file__), "agents.json")))

def w(r):  # input-equivalent cost proxy (cache read 0.1x, write 1.25x, output 5x)
    return r["input_tokens"] + 1.25 * r["cache_creation_input_tokens"] + 0.1 * r["cache_read_input_tokens"] + 5 * r["output_tokens"]

mode = sys.argv[1] if len(sys.argv) > 1 else "tags"
if mode == "tags":
    agg = collections.defaultdict(lambda: [0, 0.0, 0])
    order = []
    for r in sorted(rows, key=lambda r: r["t"]):
        if r["tag"] not in agg:
            order.append(r["tag"])
        a = agg[r["tag"]]
        a[0] += 1; a[1] += w(r); a[2] += r["output_tokens"]
    for t in order:
        if t < "v6.10" and t != "untagged":
            continue
        a = agg[t]
        print(f"{t:10s} agents={a[0]:4d}  cost~{a[1]/1e6:6.2f}M  out={a[2]/1e3:7.0f}k")
else:
    tags = mode.split(",")
    sel = [r for r in rows if r["tag"] in tags]
    agg = collections.defaultdict(lambda: [0, 0.0])
    for r in sel:
        d = re.sub(r"\d+", "#", r["desc"] or r["atype"])
        key = (r["phase"] or "-", d[:45], (r["model"] or "")[-12:])
        agg[key][0] += 1; agg[key][1] += w(r)
    tot = sum(v[1] for v in agg.values())
    for k, v in sorted(agg.items(), key=lambda kv: -kv[1][1]):
        print(f"{v[1]/1e6:6.2f}M {100*v[1]/tot:5.1f}%  n={v[0]:3d}  {k[0][:14]:14s} {k[2]:12s} {k[1]}")
    print(f"TOTAL {tot/1e6:.2f}M over {len(sel)} agents")
