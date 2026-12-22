import csv, json, re, sys, collections
W = sys.argv[1]; rows = json.load(open(W + "/data/rows.json")); one = lambda x: re.sub(r"\s+", " ", str(x or "")).strip()
toi = {r["toi"]: r for r in csv.DictReader(open(W + "/data/toi.csv"))}; ps = list(csv.DictReader(open(W + "/data/ps.csv"))); bytic = collections.defaultdict(list)
for r in ps: bytic[re.sub(r"\D", "", r["tic_id"] or "")].append(r)
tid = collections.defaultdict(list)
for r in toi.values(): tid[r["tid"]].append(r)
C = collections.Counter(); out = []
for r in rows:
    if r["where"] != "page" or not re.search(r"exoplanet|planet", one(r["kind"]), re.I) or re.search(r"null|limit|audit|null", one(r["claim_type"]) + one(r["kind"]), re.I): continue
    t = open(f"{W}/all/{r['rel']}", encoding="utf-8", errors="replace").read(); fm = t.split("\n---", 1)[0]
    T = set(re.findall(r"TOI[- ]?(\d{3,5})\b", one(r["name"]) + " " + r["slug"].replace("toi-", "TOI-"))); tic = set(re.findall(r"TIC[ -]?(\d{5,10})", fm)) if not T else set()
    st = []; per = [float(x) for x in re.findall(r"P\s*=\s*([\d.]+)\s*d", one(r["short_description"]) + one(r["claim"]))]
    for x in T:
        L = [v for k, v in toi.items() if k.split(".")[0] == x]; tc = {v["tid"] for v in L}; conf = [p for c in tc for p in bytic.get(c, [])]
        st.append((x, [f"{v['toi']}:{v['tfopwg_disp']}" for v in L], [f"{p['pl_name']}({p['disc_pubdate'] or p['disc_year']})" for p in conf]))
    if T: out.append((r["slug"], one(r["claim_type"]), one(r["name"])[:50], st)); C["TOI pages"] += 1
print(dict(C))
for o in out: print(o[0][:40], "|", o[1][:14], "|", o[2], "|", "; ".join(f"{a}: {','.join(b)[:70]} -> {','.join(c)[:90] or 'none confirmed'}" for a, b, c in o[3])[:260])
