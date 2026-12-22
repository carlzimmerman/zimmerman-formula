import json, re, sys
W = sys.argv[1]; rows = json.load(open(W + "/data/rows.json")); hits = set(json.load(open(W + "/data/hits.json"))); one = lambda x: re.sub(r"\s+", " ", str(x or "")).strip()
OBJ = re.compile(r"exoplanet|planet|eclips|neptun|\btno|kbo|kuiper|moving|asteroid|comet|centaur|near-earth|tracklet|precover|variab|dipper|nova|transient|binar|triple|quadrup|white-dwarf|white dwarf|brown|occult|flare|debris|trinary|tess|heartbeat|companion|sednoid|satellite of|pulsat|cepheid|rr-?lyr|star\b|stellar|technosig|radio|mass-ejection|dwarf-planet|solar-system|solar system|orbit|hyperveloc|runaway|small-body|minor|apollo|trojan|nebula|young|yso|disk|hierarch|compact|neutron|black-hole|lens-cand|gravitational-lens|gravitational lens|x-ray|gamma|agn|quasar|little-red", re.I)
A, B = [], []
for r in rows:
    if r["rel"] in hits or r["where"] != "page": continue
    (B if OBJ.search(one(r["kind"])) else A).append(r)
key = lambda r: (one(r["kind"]).lower(), r["slug"]); A.sort(key=key); B.sort(key=key)
print(len(A), "other kinds;", len(B), "single-object kinds"); a, b, n = map(int, sys.argv[3:6])
for r in (A if sys.argv[2] == "A" else B)[a:b]: print(f"{one(r['kind'])[:26]}|{r['slug'][:42]}|{one(r['short_description'] or r['claim'])[:n]}")
