"""WBM22 step 6: the rows of our stars in the tables whose word depends on the row (LABELS.md). Asked by our stars' own Gaia numbers, one call at a time, resumable -> rows.json: table -> star -> rows. Prints counts only.
Information only; adopts nothing; no gate word moves."""
from wbm22_simbad import *
F = OUT / "rows.json"; R = json.load(open(F)) if F.exists() else {}
NEED = "I/357/tbosb1 J/PASP/136/I4203/orb J/AJ/169/145/table3 J/AJ/159/139/table5 J/AJ/170/91/table3 J/AJ/170/91/table2 J/ApJ/921/117/stars J/ApJS/268/30/table5 J/A+A/696/A243/tablea1 J/A+A/623/A72/hipgpma J/A+A/657/A7/tablea1 J/ApJS/254/42/catalog J/AJ/166/218/table1 J/AJ/169/116/table4 J/ApJS/277/15/table1 J/ApJS/271/32/table1 J/ApJS/246/4/catalog J/MNRAS/480/4884/tablee1 J/MNRAS/501/4329/wblasp J/MNRAS/501/4329/wbpayne J/MNRAS/512/3383/table2 J/A+A/657/A7/tablea2 J/A+A/657/A7/tablea3 J/A+A/657/A53/tablec1 J/AJ/165/193/table2 J/MNRAS/506/2269/catalog".split()
COLS = {"J/AJ/170/91/table3": ["GaiaDR3-1", "GaiaDR3-2"], "J/AJ/170/91/table2": ["GaiaDR3-1", "GaiaDR3-2"]}
H = json.load(open(OUT / "numbered_hits.json")); K = numbers()


def quick(t, c, ids, size=40):
    """like ask(), but the control star of each batch comes from our own copy of the table, so no call is spent on finding one; the mirror that answers only"""
    v = [x for x in json.load(open(N / (t.replace("/", "_") + ".json")))["numbers"].get(c, []) if len(x) > 15 and x not in ids] if (N / (t.replace("/", "_") + ".json")).exists() else []
    if not v: return ask(t, c, ids, size=60)
    known = v[len(v) // 2]; got, bad = [], 0
    for j in range(0, len(ids), size):
        for n in range(4):
            r = rows(curl(URLS[0], ["-source=" + t, "-out=**", "-out.max=9999", c + "==," + ",".join(ids[j:j + size] + [known])], 60))
            if r and any(x.get(c) == known for x in r): got += [x for x in r if x.get(c) in ids[j:j + size]]; break
        else: bad += 1
    return got, bad


for t in NEED:
    if t in R: continue
    f = N / (t.replace("/", "_") + ".json"); cols = COLS.get(t) or json.load(open(f))["cols"]; who = K if t.startswith(("J/MNRAS/506", "J/AJ/170/91")) else {i: K[i] for i in H.get(t, {})}; back = {x: i for i, v in who.items() for x in v}; o, bad = {}, 0
    for c in cols:
        r, b = quick(t, c, sorted(back)); bad += abs(b)
        for x in r: o.setdefault(back[x[c]], []).append(dict(x, _col=c))
    print("%-30s stars in the table %3d, with their row %3d%s" % (t, len(who), len(o), "" if not bad else " | OPEN batches %d" % bad), flush=True)
    if not bad: R[t] = o; json.dump(R, open(F, "w"), indent=1)
g = OUT / "robo.json"
if not g.exists():
    r = [rows(curl(URLS[0], ["-source=J/AJ/159/139/table%d" % n, "-out=LSPM,Sep", "-out.max=9999"], 60)) for n in (3, 4)]
    if all(r): json.dump(sum(r, []), open(g, "w")); print("Robo-AO pairs", sum(map(len, r)))
print("finished rows")
