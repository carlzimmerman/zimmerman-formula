"""kappa_1000: joins the judges' marks with the two other readings and writes marks/changes.json (last word for each row it names).
1. tried/part*.json: a row that a reader of the whole record calls SAME becomes R, whatever its judge said.
2. repeats.json: within a group of repeats one row stays, the others become D.
3. by_hand.json: rows worked out by hand before or after the judging, each with its reason.
Then every D is followed to the row it repeats: two rows that point at each other would lose an idea, so the earlier field's row comes back.
python3 -B merge.py"""
import collections, glob, json, os, re
from check import FIELDS, HERE, load
J = lambda p: json.load(open(p)); R = {r["id"]: r for r in load()}; M = {}; C = {}; order = {k: i for i, k in enumerate(R)}
for p in sorted(glob.glob(os.path.join(HERE, "marks", "*.json"))):
    if not p.endswith("changes.json"): M.update({k: (list(v) + ["", ""])[:4] for k, v in J(p).items()})
now = lambda k: C.get(k) or M.get(k); T = {}; put = lambda k, mark, worth, why: C.__setitem__(k, [mark, worth, why, (M.get(k) or ["", 0, "", ""])[3]])
for p in sorted(glob.glob(os.path.join(HERE, "tried", "part*.json"))): T.update(J(p))
same = [k for k, v in T.items() if v[0] == "SAME"]; hit = [k for k in same if k in M and M[k][0] in "FCN"]
for k in hit: put(k, "R", 0, f"{T[k][1]} (reader of the whole record)")
print("compared with the record:", len(T), dict(collections.Counter(v[0] for v in T.values())), "| judged kept, now on record:", len(hit), "| judged R but reader says otherwise:", [(k, T[k]) for k in M if M[k][0] == "R" and k in T and T[k][0] != "SAME"][:12])
G = J(os.path.join(HERE, "repeats.json"))["groups"] if os.path.exists(os.path.join(HERE, "repeats.json")) else []; n = 0
for g in G:
    ids = [g["stays"]] + g["repeats"]; alive = [k for k in ids if now(k) and now(k)[0] in "FCN"]
    out = [k for k in ids if now(k) and now(k)[0] in "XR"]
    if out and alive: print("  look by hand: group", g["idea"][:70], "| kept", alive, "| out", [(k, now(k)[0], now(k)[2][:60]) for k in out])
    for k in [k for k in alive if k != (g["stays"] if g["stays"] in alive else alive[0])]: put(k, "D", 0, f"{g['stays'] if g['stays'] in alive else alive[0]} (reader of the whole list)"); n += 1
print("groups of repeats", len(G), "| rows taken out by them", n)
B = J(os.path.join(HERE, "by_hand.json")) if os.path.exists(os.path.join(HERE, "by_hand.json")) else {}
for k, v in B.items(): C[k] = (list(v) + [(M.get(k) or ["", 0, "", ""])[3]])[:4]
def goal(k):
    way = [k]
    while now(way[-1]) and now(way[-1])[0] == "D":
        m = re.search(r"[A-Z]+-\d{3}", now(way[-1])[2])
        if not m or m.group(0) not in R: return way, "no such row"
        if m.group(0) in way: return way + [m.group(0)], "circle"
        way.append(m.group(0))
    return way, (now(way[-1]) or ["?"])[0]
back = set(); end = collections.Counter()
for k in sorted((k for k in M if now(k)[0] == "D"), key=order.get):
    way, e = goal(k)
    if e == "circle":
        ring = way[way.index(way[-1]):-1]; first = min(ring, key=order.get)
        if first not in back and first not in B: back.add(first); C[first] = ["F", 0, "comes back: " + " and ".join(ring) + " were each marked as a repeat of the other", M[first][3]]
        e = goal(k)[1]
    end[e] += 1
    if e == "X": print("  repeats a row that is out as wrong:", " -> ".join(way), "|", now(way[-1])[2][:90])
print("repeats end at", dict(end), "| came back from a circle", sorted(back, key=order.get))
json.dump(dict(sorted(C.items(), key=lambda t: order[t[0]])), open(os.path.join(HERE, "marks", "changes.json"), "w"), indent=0); K = [k for k in M if now(k)[0] in "FCN"]
print("marked", len(M), "of", len(R), dict(collections.Counter(now(k)[0] for k in M)), "| kept", len(K), "| tie", dict(collections.Counter(now(k)[3] for k in K)))
