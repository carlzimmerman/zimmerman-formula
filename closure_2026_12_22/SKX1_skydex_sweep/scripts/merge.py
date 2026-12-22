"""SKX1: put the three checkers' lists together, count the words, 95 per cent range (Wilson). Usage: python3 -I merge.py <sweep folder> [corrections.json]"""
import collections, json, math, sys
W = sys.argv[1]; want = json.load(open(W + "/data/sample.json")); fix = json.load(open(sys.argv[2])) if len(sys.argv) > 2 else {}; got = {}
for i in (1, 2, 3):
    q = json.load(open(f"{W}/agents/result{i}.json")); q = q if isinstance(q, list) else q.get("pages") or list(q.values())[0]
    for x in q: got[x["slug"]] = x
print("missing:", [s for s in want if s not in got], "extra:", [s for s in got if s not in want])
word = lambda s: (fix.get(s) or {}).get("word") or got[s].get("word") or got[s].get("verdict"); C = collections.Counter(word(s) for s in want if s in got); print(dict(C))
def wilson(k, n, z=1.96): p = k / n; d = 1 + z * z / n; m = p + z * z / (2 * n); h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)); return (m - h) / d, (m + h) / d
n = sum(v for k, v in C.items() if k != "NOT CHECKABLE")
for lab, ks in (("holds up (HOLDS or HOLDS, NOT NEW)", ("HOLDS", "HOLDS, NOT NEW")), ("OVERSTATED", ("OVERSTATED",)), ("WRONG", ("WRONG",))):
    k = sum(C[w] for w in ks); a, b = wilson(k, n); print(f"{lab}: {k} of {n} checkable = {100 * k / n:.0f} per cent ({100 * a:.0f} to {100 * b:.0f})")
