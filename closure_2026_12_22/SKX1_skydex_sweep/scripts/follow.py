import collections, json, re, sys
W = sys.argv[1]; rows = json.load(open(W + "/data/rows.json")); one = lambda x: re.sub(r"\s+", " ", str(x or "")).strip()
P = {r["slug"]: r for r in rows if r["where"] == "page"}; F = [r for r in rows if r["where"] == "follow" and (r["title"] or r["summary"])]
h = lambda s: set(x.lower() for x in re.findall(r"@([A-Za-z0-9-]+)", one(s)))
def names(s): return set(w.lower() for w in re.findall(r"[A-Za-z]{4,}", re.sub(r"@\S+|with|discovery|well|paradigma", " ", one(s))))
def same(f, p):
    a, b = one(f["author"]), one(p["discoverer"]); return bool(h(a) & h(b)) or len(names(a) & names(b)) >= 2 or (names(a) and names(a) <= names(b))
print("kinds:", collections.Counter(one(f["kind"]).lower() for f in F).most_common(25)); own = oth = miss = 0; O = []
for f in F:
    p = P.get(f["parent"])
    if not p: miss += 1; continue
    if same(f, p): own += 1
    else: oth += 1; O.append((f, p))
print("by the finder", own, "| by somebody else", oth, "| parent not found", miss, "| pages rechecked by somebody else", len({p["slug"] for f, p in O})); json.dump([f["rel"] for f, p in O], open(W + "/data/others.json", "w"))
NEG = re.compile(r"refut|reject|not (a|an|real|new|confirmed|supported)|disfavou?r|fail|spurious|artefact|artifact|alias|already (known|published|catalog|listed)|known (object|source|variable|galaxy|binary|quasar)|previously|duplicate|withdraw|challenge|weaken|contradict|rules? out|ruled out|disproves?|overst|incorrect|wrong|error|contamin|cannot|does not|no evidence|unphysical|misidentif|downgrad|instead|rather than|red[- ]team|drops?|unsupported|not confirm", re.I)
POS = re.compile(r"confirm|recover|support|verif|reproduc|consistent|validat|agree|strengthen|detects?|independent", re.I); c = collections.Counter(); L = {"weakens": [], "supports": [], "adds": []}
for f, p in O:
    t = one(f["title"]) + " " + one(f["summary"]); n, q = len(NEG.findall(t)), len(POS.findall(t)); k = "weakens" if n and n >= q else "supports" if q else "adds"; c[k] += 1; L[k].append(f)
print("rough machine sorting:", dict(c)); a, b = int(sys.argv[3]), int(sys.argv[4])
for f in L[sys.argv[2]][a:b]: print(f"{f['parent'][:44]}|{one(f['kind'])[:12]}|{one(f['title'])[:165]}")
