import json, re, sys
W = sys.argv[1]; rows = json.load(open(W + "/data/rows.json")); one = lambda x: re.sub(r"\s+", " ", str(x or "")).strip()
K = re.compile(r"\bMOND\b|\bRAR\b|radial acceleration|acceleration scale|\ba_?0\b|dark[- ]matter|dark[- ]energy|modified gravity|modified-gravity|rotation curve|tully|wide[- ]binar|S_?8\b|sigma_?8|hubble (constant|tension|flow)|\bH_?0\b|\bBAO\b|cosmolog|CMB|\bISW\b|growth rate|equivalence principle|fifth force|newtonian|general relativity|\bGR\b|gravit(y|ational constant|ational redshift)|scaling[- ]law|vacuum|lambda.?CDM|ΛCDM|\bw0|neutrino mass|axion|primordial|subhalo|satellite plane|external field|velocity dispersion|dynamical mass|mass[- ]to[- ]light|weak[- ]lensing|galaxy cluster|equation of state|speed of light|fine[- ]structure|constant of nature|law\b", re.I)
hit = []
for r in rows:
    head = " ".join(one(r[k]) for k in ("name", "kind", "short_description", "claim", "title", "summary")); n = len(K.findall(head))
    if n: hit.append((n, r))
P = [r for n, r in hit if r["where"] == "page"]; F = [r for n, r in hit if r["where"] == "follow"]; Q = [r for n, r in hit if r["where"] == "waiting"]
print("headline mentions gravity, cosmology or galaxy dynamics:", len(P), "pages,", len(F), "follow-ups,", len(Q), "waiting")
json.dump([r["rel"] for n, r in hit], open(W + "/data/hits.json", "w"))
sel = sys.argv[2]; a, b = int(sys.argv[3]), int(sys.argv[4]); R = {"page": P, "follow": F, "waiting": Q}[sel]
for i, r in enumerate(sorted(R, key=lambda r: (one(r["kind"]).lower(), r["rel"]))[a:b], a):
    print(f"{i}|{one(r['kind'])[:34]}|{one(r['claim_type'])[:16]}|{r['slug'][:60]}|{one(r['short_description'] or r['title'] or r['claim'])[:int(sys.argv[5])]}")
