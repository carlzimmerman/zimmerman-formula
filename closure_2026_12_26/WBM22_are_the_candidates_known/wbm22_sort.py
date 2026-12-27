"""WBM22 step 7: every star of the 338 gets the first class that fits (FROZEN_CRITERIA, D4, LABELS). Reads what the other steps saved; sends nothing. Prints counts only; the table by star goes to _external_data/wbm22/classes.json.
argv: show = also one line for each star that is KNOWN or SUSPECTED (for reading by hand, not for this folder)."""
from wbm22_place import *
from wbm22_numbered import N
C = stars(); ids = [str(i) for i in C["id"]]; ix = {s: k for k, s in enumerate(ids)}; W = partner(); L = lambda f, d=None: json.load(open(OUT / f)) if (OUT / f).exists() else d; H, R, P = L("numbered_hits.json"), L("rows.json"), L("place.json"); why = {s: {"K": [], "S": [], "W": [], "N": []} for s in ids}; f = lambda x: num((x or "").strip()); yes = lambda x: (x or "").strip() == "1"
add = lambda s, c, t: why[s][c].append(t); own = lambda s, sep: any(abs(sep - t) < max(1, .2 * t) for t in W.get(int(s), [])); au = lambda s, sep: sep * C["d"][ix[s]]


def sep_word(s, sep, t):
    """a listed pair: our wide partner, or another companion inside 2,000 au"""
    if not np.isfinite(sep): add(s, "W", t + " (no separation given)")
    elif own(s, sep) or au(s, sep) >= 2000: add(s, "W", t)
    else: add(s, "K", "%s: %.2f arcsec = %.0f au" % (t, sep, au(s, sep)))


# lists without Gaia numbers
near = L("near_another.json", {})
for x in P["wds"]:
    s = x["id"]
    for r in x["rows"]:
        q = f(r["sep2"] or r["sep1"])
        if "U" in (r["Notes"] or ""): add(s, "N", "WDS: a pair it calls not physical")
        elif near.get(s) is False and q < 5: add(s, "N", "WDS: a neighbour at another distance")
        else: sep_word(s, q, "WDS")
for s, (c, t) in L("msc_word.json", {}).items(): add(s, c, "MSC: " + t)
for x in P["soar"]: [sep_word(x["id"], f(r["Sep"]), "SOAR") for r in x["rows"]]
# tables with Gaia numbers whose word needs no row
for t, c in {"J/ApJS/271/32/table1": "K", "J/ApJS/280/26/table1": "K", "J/AJ/165/193/table2": "S", "J/A+A/704/A150/exodnnv1": "S", "J/A+A/709/A114/table3": "S", "J/A+A/709/A114/table4": "S", "J/ApJS/266/18/table5": "S", "J/ApJS/277/15/table1": "S", "J/ApJS/277/15/table2": "S", "I/357/tbosb1": "K", "J/A+A/675/A180/tablec1": "W", "J/MNRAS/514/1071/primary": "W", "J/MNRAS/514/1071/second": "W"}.items(): [add(s, c, t) for s in H.get(t, {})]
for a, b in (("table4", "table5"), ("table7", "table8")):                 # SUPERWIDE: row n of one table is the partner of row n of the other
    A1, B1 = (json.load(open(N / ("J_ApJS_247_66_%s.json" % q))) for q in (a, b)); g = lambda o, n: SkyCoord(float(o["ra"][n]), float(o["dec"][n]), unit="deg")
    for t in (a, b): [sep_word(s, g(A1, int(n)).separation(g(B1, int(n))).arcsec, "J/ApJS/247/66/" + t) for s, e in H.get("J/ApJS/247/66/" + t, {}).items() for n in e]
# tables whose word depends on the row
def each(t):
    for s, rr in R.get(t, {}).items():
        for r in rr: yield s, r
for t, k, m in (("J/ApJS/246/4/catalog", "Sep", 1), ("J/MNRAS/480/4884/tablee1", "Dist", 3600), ("J/MNRAS/501/4329/wblasp", "Sep", 1), ("J/MNRAS/501/4329/wbpayne", "Sep", 1), ("J/MNRAS/512/3383/table2", "Sep", 1), ("J/A+A/657/A7/tablea2", "Sep", 1), ("J/A+A/657/A7/tablea3", "Sep", 1), ("J/A+A/657/A53/tablec1", "Sep", 1), ("J/MNRAS/506/2269/catalog", "Sep", 1)):
    for s, r in each(t):
        if t.startswith("J/A+A/657/A7") and yes(r.get("T")): continue      # the parent's own line has no companion in it
        sep_word(s, f(r.get(k)) * m, t)
for s, v in L("eb21_pairs.json", {}).items(): [sep_word(s, x[0], "El-Badry 2021") for x in v]      # the full table on this computer; VizieR's copy was cut off
for s, r in each("J/PASP/136/I4203/orb"): add(s, "K", "Gaia DR3 orbit, " + r["BinType"]) if r["_col"] == "Id1" else add(s, "W", "J/PASP/136/I4203: partner of a star with an orbit")
for s, r in each("J/AJ/169/145/table3"): sep_word(s, f(r["Sep"]) * (1 if f(r["Sep"]) < 10 else 1e-3), "J/AJ/169/145")
for s, r in each("J/AJ/159/139/table5"): q = [f(x["Sep"]) for x in L("robo.json", []) if x["LSPM"].split() == r["LSPM"].split()]; [sep_word(s, z, "J/AJ/159/139") for z in q] or add(s, "S" if f(r["NAO"]) > 0 or f(r["NGaia"]) > 0 else "N", "J/AJ/159/139: companions seen %s, by Gaia %s" % (r["NAO"], r["NGaia"]))
for s, r in each("J/AJ/170/91/table3"): w = r["_col"][-1]; q = [f(r["Sep-%s%s" % (w, b)]) for b in "br"]; q = [z for z in q if np.isfinite(z)]; sep_word(s, q[0], "J/AJ/170/91") if q else add(s, "N", "J/AJ/170/91: looked at, none seen")
for s, r in each("J/ApJS/268/30/table5"): add(s, "K" if yes(r["SB"]) else "S" if yes(r["BinPhot"]) or yes(r["BinRUWE"]) else "N", "J/ApJS/268/30")
for s, r in each("J/A+A/696/A243/tablea1"): k = [c for c in ("FlNSS", "FlEBKepler", "FlEBGaia", "FlSB9") if yes(r[c])]; z = [c for c in ("FlRUWE", "FlRVvar", "FlHGCAHchi2", "FlGaiaVarBin") if yes(r.get(c))]; add(s, "K" if k else "S" if z else "N", "J/A+A/696/A243: " + ",".join(k + z))
for s, r in each("J/A+A/623/A72/hipgpma"): add(s, "S" if yes(r["BinH"]) or yes(r["BinG2"]) else "N", "J/A+A/623/A72")
for s, r in each("J/A+A/657/A7/tablea1"): add(s, "S" if any(yes(r.get(c)) for c in ("BinHG1", "BinH2G2", "BinH2EG3a", "BinH2EG3b")) else "N", "J/A+A/657/A7/tablea1")
for s, r in each("J/ApJS/254/42/catalog"): add(s, "S" if f(r["chi2"]) > 11.8 else "N", "J/ApJS/254/42")
for s, r in each("J/AJ/166/218/table1"): q = f(r["AngSep"]); add(s, "W" if own(s, q) else "S", "J/AJ/166/218: %.2f arcsec" % q)
for s, r in each("J/AJ/169/116/table4"): add(s, "S" if f(r["Pb"]) > .5 else "N", "J/AJ/169/116")
for s, r in each("J/ApJ/921/117/stars"): add(s, "K" if f(r["Nrv2"]) > 0 else "N", "J/ApJ/921/117: flag %s, double-lined velocities %s" % (r["Flag"], r["Nrv2"]))
for t, h in H.items():                                                     # everything else a star is in, without a word on a companion; a missing row is said
    for s in h:
        if not any(t in x or t.rsplit("/", 1)[0] in x for c in "KSWN" for x in why[s][c]): add(s, "N", t + (" ROW MISSING" if t in R else ""))
A3 = set()
for d in ("dr3", "dr2"): A3 |= {s for s, r in L("numbers_%s.json" % d).items() if r and s in ix}
SB = L("simbad.json"); cls = {}
for s in ids: w = why[s]; cls[s] = "KNOWN" if w["K"] else "SUSPECTED" if w["S"] else "WIDE PARTNER ONLY" if w["W"] else "NO COMPANION REPORTED" if w["N"] or s in A3 else "NOT FOUND"
from collections import Counter
two = C["signs"][:, 0] & C["signs"][:, 1] if False else None; T = Counter(cls.values()); print("the 338:", dict(T)); same, oth = L("near_same.json", {}), near; g4 = {s for s, m in list(same.items()) + list(oth.items()) if m}; print("a second star that moves along within 1.5 arcsec in Gaia DR4 itself:", len(g4), dict(Counter(cls[s] for s in g4)))
print("KNOWN by source:", Counter(re.split(r"[: ]", x)[0] for s in ids for x in {re.split(r":", y)[0] for y in why[s]["K"]}).most_common()); print("SUSPECTED by source:", Counter(re.split(r":", x)[0] for s in ids if cls[s] == "SUSPECTED" for x in why[s]["S"]).most_common()); print("rows missing:", sum("ROW MISSING" in x for s in ids for c in "KSWN" for x in why[s][c]))
d = C["d"]
for a, b in ((0, 100), (100, 200), (200, 400), (400, 9999)): k = [s for s in ids if a <= d[ix[s]] < b]; print("  %4d to %4d pc: %3d stars, KNOWN %2d, SUSPECTED %2d" % (a, b, len(k), sum(cls[s] == "KNOWN" for s in k), sum(cls[s] == "SUSPECTED" for s in k)))
for a, b in ((0, 9), (9, 11), (11, 13), (13, 18)): k = [s for s in ids if a <= C["G"][ix[s]] < b]; print("  G %2d to %2d: %3d stars, KNOWN %2d, SUSPECTED %2d" % (a, b, len(k), sum(cls[s] == "KNOWN" for s in k), sum(cls[s] == "SUSPECTED" for s in k)))
json.dump({s: dict(cls=cls[s], why=why[s]) for s in ids}, open(OUT / "classes.json", "w"), indent=1)
if len(sys.argv) > 1: [print("s%03d d %4.0f G %4.1f %-9s %s" % (ix[s], d[ix[s]], C["G"][ix[s]], cls[s], " ; ".join(why[s]["K"] + ["(S) " + x for x in why[s]["S"]]))) for s in ids if cls[s] in ("KNOWN", "SUSPECTED")]
