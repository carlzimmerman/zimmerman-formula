import json, re, sys
W = sys.argv[1]; rows = json.load(open(W + "/data/rows.json")); hits = set(json.load(open(W + "/data/hits.json"))); one = lambda x: re.sub(r"\s+", " ", str(x or "")).strip()
G = {"DM": r"dark[- ]matter|\bNFW\b|\bcusp|missing mass|mass discrepancy", "COSMO": r"dark[- ]energy|\bw_?0 ?w_?a|S_?8\b|sigma_?8|\bBAO\b|growth rate|Hubble constant|Hubble tension|cosmological constant|\bISW\b|CMB|\bΛCDM|LCDM", "GRAV": r"general relativity|equivalence principle|fifth force|\bPPN\b|gravitational constant|light (bending|deflection)|Shapiro|speed of gravity|graviton|modified gravity|\bMOND\b", "CLUS": r"weak[- ]lensing|excess surface density|tangential shear|hot gas|intracluster|\bSZ\b|virial mass", "DYN": r"rotation curve|velocity dispersion|circular velocity|escape speed|dynamical mass|mass-to-light|\bM/L\b|enclosed mass|line width|W_?50\b"}
R = {k: re.compile(v, re.I) for k, v in G.items()}; out = []
for r in rows:
    t = " ".join(one(r[k]) for k in ("name", "short_description", "claim", "title", "summary")) + " " + r["body"]; c = {k: len(x.findall(t)) for k, x in R.items()}; s = sum(min(v, 4) for v in c.values())
    if s >= int(sys.argv[2]): out.append((s, r, c))
out.sort(key=lambda x: (-x[0], x[1]["slug"])); print(len(out), "pages with a body score of at least", sys.argv[2])
for s, r, c in out: print(f"{s}|{' '.join(k + str(v) for k, v in c.items() if v)}|{r['where'][0]}{'*' if r['rel'] in hits else ''}|{r['slug'][:58]}|{one(r['short_description'] or r['title'])[:112]}")
