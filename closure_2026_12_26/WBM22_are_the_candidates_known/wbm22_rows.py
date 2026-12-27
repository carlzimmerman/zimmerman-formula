"""WBM22 step 6: the rows of our stars in the tables whose word depends on the row (LABELS.md). Asked by our stars' own Gaia numbers, one call at a time, resumable -> rows.json: table -> star -> rows. Prints counts only.
Information only; adopts nothing; no gate word moves."""
from wbm22_simbad import *
F = OUT / "rows.json"; R = json.load(open(F)) if F.exists() else {}
NEED = "I/357/tbosb1 J/PASP/136/I4203/orb J/AJ/169/145/table3 J/AJ/159/139/table5 J/AJ/170/91/table3 J/AJ/170/91/table2 J/ApJ/921/117/stars J/ApJS/268/30/table5 J/A+A/696/A243/tablea1 J/A+A/623/A72/hipgpma J/A+A/657/A7/tablea1 J/ApJS/254/42/catalog J/AJ/166/218/table1 J/AJ/169/116/table4 J/ApJS/277/15/table1 J/ApJS/271/32/table1 J/ApJS/246/4/catalog J/MNRAS/480/4884/tablee1 J/MNRAS/501/4329/wblasp J/MNRAS/501/4329/wbpayne J/MNRAS/512/3383/table2 J/A+A/657/A7/tablea2 J/A+A/657/A7/tablea3 J/A+A/657/A53/tablec1 J/AJ/165/193/table2 J/MNRAS/506/2269/catalog".split()
COLS = {"J/AJ/170/91/table3": ["GaiaDR3-1", "GaiaDR3-2"], "J/AJ/170/91/table2": ["GaiaDR3-1", "GaiaDR3-2"]}
H = json.load(open(OUT / "numbered_hits.json")); K = numbers()
for t in NEED:
    if t in R: continue
    f = N / (t.replace("/", "_") + ".json"); cols = COLS.get(t) or json.load(open(f))["cols"]; who = K if t.startswith(("J/MNRAS/506", "J/AJ/170/91")) else {i: K[i] for i in H.get(t, {})}; back = {x: i for i, v in who.items() for x in v}; o, bad = {}, 0
    for c in cols:
        r, b = ask(t, c, sorted(back), size=60); bad += abs(b)
        for x in r: o.setdefault(back[x[c]], []).append(dict(x, _col=c))
    print("%-30s stars in the table %3d, with their row %3d%s" % (t, len(who), len(o), "" if not bad else " | OPEN batches %d" % bad), flush=True)
    if not bad: R[t] = o; json.dump(R, open(F, "w"), indent=1)
print("finished rows")
