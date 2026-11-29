import json
o = json.load(open(r"C:/Users/jlout/AppData/Local/Temp/claude/71f3482566352bd0/34b6a9ba-1f23-417c-a933-1b4f9d6ab55d/tasks/wx09q4891.output", encoding="utf-8"))
data = o.get("result") or o.get("returnValue") or o
if isinstance(data, str):
    data = json.loads(data)
tot = {}
for d in data:
    lab = {x["label"]: (x["model"], x["r"]) for x in d["key"]}
    for tg in d["verdict"]["targets"]:
        row = []
        for pr in tg["per_run"]:
            m = lab[pr["run"]]
            tot.setdefault(m[0], {}).setdefault(pr["result"], 0)
            tot[m[0]][pr["result"]] += 1
            row.append(f"{m[0]}{m[1]}={pr['result']}")
        print(f"D{d['k']} {tg['id']}: " + ", ".join(row))
    for e in d["verdict"]["extras"]:
        m = lab[e["run"]]
        print(f"D{d['k']} extras {m[0]}{m[1]}: extra={e['n_extra']} plausible={e['n_plausible']} spurious={e['n_spurious']}")
print(tot)
