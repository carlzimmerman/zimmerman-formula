"""CKP1 ROOM: take over LABEL's replays with one push share for all pairs (same formula, WGH1's own program), so that they need not be run twice. python3 -B borrow.py"""
import json, os; H = os.path.dirname(os.path.abspath(__file__)); n = 0; S = H + "/pairs.jsonl"; have = {tuple(json.loads(l)[0]) for l in open(S)} if os.path.exists(S) else set()
for c in ("1", "0.5", "0.25"):
    p = f"{H}/../LABEL/parts/label_pairs_{c}.json"
    if not os.path.exists(p): continue
    o = json.load(open(p)); L = [(("canonical", "main", "all", 0., 0., .876), o["ref"])]
    for f in ("canonical", "alt"): L += [((f, m, "all", 0., float(c), 1.), o[f"{f}|{m}"]) for m in ("main", "held 3", "lag 0.5 Gyr", "back first")] + [((f, "main", "all", 0., float(c), .876), o[f"{f}|alpha"])]
    for j, v in L:
        if j not in have: open(S, "a").write(json.dumps([list(j), v]) + "\n"); have.add(j); n += 1
print(n, "taken over")
