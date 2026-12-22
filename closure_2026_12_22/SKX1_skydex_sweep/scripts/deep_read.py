import json, re, sys, collections
W = sys.argv[1]; rows = json.load(open(W + "/data/rows.json")); one = lambda x: re.sub(r"\s+", " ", str(x or "")).strip()
G = {"MOND/a0": r"\bMOND\b|Milgrom|\bRAR\b|radial acceleration relation|1\.2 ?(×|x|e-|\\times) ?10|acceleration scale|baryonic Tully|\bBTFR\b|modified (gravity|dynamics|newtonian)|external field effect|wide[- ]binary (gravity|anomal)",
     "dark matter": r"dark[- ]matter|\bsubhalo|\bNFW\b|\bcusp|missing mass|mass discrepancy|dynamical mass",
     "cosmology": r"dark[- ]energy|\bw_?0 ?w_?a|S_?8\b|sigma_?8|\bBAO\b|growth rate|Hubble constant|H_?0 tension|Hubble tension|cosmological constant|\bISW\b|CMB lensing|\bΛCDM|LCDM",
     "gravity tests": r"general relativity|equivalence principle|fifth force|PPN|gravitational constant|G-?dot|light (bending|deflection)|Shapiro|speed of gravity|graviton",
     "clusters/lensing": r"weak[- ]lensing|galaxy cluster|excess surface density|tangential shear|hot gas|intracluster|\bSZ\b",
     "galaxy motion": r"rotation curve|velocity dispersion|satellite galax|circular velocity|escape speed|stellar stream"}
R = {k: re.compile(v, re.I) for k, v in G.items()}; own = re.compile(sys.argv[3] if len(sys.argv) > 3 else "(?!)", re.I)   # third argument: our own finder name, left out; tab = []
for r in rows:
    t = " ".join(one(r[k]) for k in ("name", "short_description", "claim", "title", "summary")) + " " + r["body"]; c = {k: len(x.findall(t)) for k, x in R.items()}
    tab.append((r, c))
for k in G: print(k, "pages with >=1:", sum(c[k] > 0 for r, c in tab), ">=3:", sum(c[k] >= 3 for r, c in tab))
print("ours:", sum(bool(own.search(str(r["discoverer"]) + str(r["author"]))) for r, c in tab)); print("\nMOND/a0 mentions anywhere:")
for r, c in sorted(tab, key=lambda x: -x[1]["MOND/a0"]):
    if c["MOND/a0"] == 0: break
    print(f"{c['MOND/a0']:3d}|{r['where']}|{r['slug'][:70]}|{'OURS|' if own.search(str(r['discoverer'])+str(r['author'])) else ''}{one(r['short_description'] or r['title'] or r['claim'])[:150]}")
