"""LOV1 (FROZEN_CRITERIA.md): checks before the word, then the word, then the rows.
python3 -B -W ignore lov1.py checks|word|rows canonical|alt. Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
from lov1_lib import *; LG = []; OUT = os.environ.get("LOV1_OUT", HERE)          # the word is kept elsewhere while the blind program is written
def P(s=""): print(s, flush=True); LG.append(s)
def save(n, where=None): P(END_); open(os.path.join(where or OUT, n + ".out"), "w").write("\n".join(LG) + "\n")
BX = ("Simba", "TNG100", "TNG300", "EAGLE")
def forecasts(ft):
    """{row: {'halos': (value, error), 'law': (value, error)}}; rows the boxes cannot follow take the main forecast"""
    J = [{k: v for p in ("main", "rows0", "rows1") for k, v in json.load(open(os.path.join(HERE, "sky", "%s_%s_%s.json" % (b, ft, p)))).items()} for b in BX]; g = lambda r, lab, w: np.array([j["%s|%s|%s" % (r, lab, w)][0] for j in J]); F = {}
    for r in list(ROWS) + list(SHOWN):
        o = {}
        for n, w in (("halos", "own"), ("law", "law")):
            e = abs(g("main", "stars 0.16", w).mean() - g("main", "stars 0.08", w).mean()) / 2; q = r if "%s|main|%s" % (r, w) in J[0] else "main"; v = g(q, "main", w); o[n] = (float(v.mean()), float(math.hypot(e, g("main", "main", w).std(ddof=1))))
        F[r] = o
    return F, {w: g("main", "main", w).tolist() for w in ("own", "law")}
def errors(T, n=200, seed=1, parts=("shuffle", "hosts", "cubes"), **rd):
    rg = np.random.default_rng(seed); nh = len(T.hs); o = {}
    if "shuffle" in parts: q = np.array([T.b(perm=T.shuffle(rg), **rd) for _ in range(n)]); o["shuffle"] = float(q.std()); o["shuffle mean"] = float(q.mean())
    cu = np.unique(np.floor(T.pos / 40).astype(int), axis=0, return_inverse=True)[1].ravel()
    for k, g in (("hosts", np.arange(nh)), ("cubes", cu)):
        if k in parts: m = g.max() + 1; o[k] = float(np.std([T.b(w=np.bincount(rg.integers(0, m, m), minlength=m)[g][T.inv] + 1e-9, **rd) for _ in range(n)]))
    return o
def one(a):
    """a row: b and its error"""
    ft, name = a; r = {**ROWS, **SHOWN}[name]; T = Real(ft, **r["real"]); e = errors(T, 60, **r["read"]); return name, T.b(**r["read"]), max(e["shuffle"], e["hosts"], e["cubes"]), len(T.dv), len(T.hs)
if __name__ == "__main__":
    what, ft = sys.argv[1:3]
    if what == "checks":
        T = Real(ft); ok = []; P("%s: %d companions round %d hosts; %d lone discs with a leftover speed" % (ft, len(T.dv), len(T.hs), T.all)); e = errors(T, parts=("shuffle",)); ok.append(abs(e["shuffle mean"]) < 3 * e["shuffle"] / 200 ** .5); P("1 shuffled leftovers: mean %+.4f, scatter %.3f: %s" % (e["shuffle mean"], e["shuffle"], ok[-1]))
        i, rg = T.inv, np.random.default_rng(7); s0 = sigma(v2("law", T.ms[i], T.mg[i], ft=ft), np.arange(len(i)), T.R, T.K); z = (T.d * (SP0 / T.sp) ** 2)[i]
        for b0 in (0., .6):
            q = []
            for _ in range(40): n = len(i); s = s0 * 10 ** (b0 * z); bg = rg.random(n) < .17; v = np.where(bg, rg.uniform(-T.W, T.W, n), rg.normal(size=n) * np.sqrt(s * s + EV ** 2)); v = np.where(abs(v) < T.W, v, rg.uniform(-T.W, T.W, n)); q.append(T.b(dv=v))
            ok.append(abs(np.mean(q) - b0) < .06); P("2 made-up speeds, b put in %.1f: read %+.3f (one sky %.3f): %s" % (b0, np.mean(q), np.std(q), ok[-1]))
        ce = np.digitize(T.R, (150., 220.)) * 10 + np.digitize(T.mb[i], (10.1, 10.6)); t = lambda w=None: fitx(T.dv, s0, np.c_[np.ones(len(i)), T.mb[i] - 10.4], ce, T.W, w)[1] + np.polyfit(T.mb[i], L10(s0), 1)[0]; m = t(); me = np.std([t(np.bincount(rg.integers(0, len(T.hs), len(T.hs)), minlength=len(T.hs))[i] + 1e-9) for _ in range(80)]); ok.append(m > 5 * me); P("3 companions' speed with the host's ordinary mass: %+.3f +- %.3f dex per dex: %s" % (m, me, ok[-1]))
        d = T.b(dv=T.dv * 10 ** (.4 * z)) - T.b(); ok.append(.25 < d < .45); P("4 sabotage, speeds times 10^(0.4 z): b moves by %+.3f: %s" % (d, ok[-1])); F, raw = forecasts(ft); g = np.array(raw["own"]) - np.array(raw["law"]); ok.append(bool((g > .25).all())); P("5 halo world less law world, %s: %s: %s" % (", ".join(BX), " ".join("%+.2f" % q for q in g), ok[-1]))
        P("forecasts: halos %+.3f +- %.3f, law %+.3f +- %.3f" % (*F["main"]["halos"], *F["main"]["law"])); P("ALL PASSED" if all(ok) else "FAILED: no word"); json.dump(dict(ok=bool(all(ok)), shuffle=e["shuffle"], F=F["main"], boxes=raw), open(os.path.join(HERE, "lov1_checks_%s.json" % ft), "w")); save("lov1_checks_" + ft, HERE)
    if what == "word":
        c = json.load(open(os.path.join(HERE, "lov1_checks_%s.json" % ft))); assert c["ok"]; T = Real(ft); e = errors(T, parts=("hosts", "cubes")); e["shuffle"] = c["shuffle"]; b, er = T.b(), max(e.values()); F, raw = forecasts(ft); w, z = word(b, er, F["main"])
        P("%s: slope of the companions' log speed on the disc's leftover log speed: %+.3f +- %.3f (shuffles %.3f, hosts %.3f, cubes %.3f)" % (ft, b, er, e["shuffle"], e["hosts"], e["cubes"])); P("halos %+.3f +- %.3f, missed by %+.1f; law %+.3f +- %.3f, missed by %+.1f" % (*F["main"]["halos"], z["halos"], *F["main"]["law"], z["law"])); P(w); json.dump(dict(b=b, e=er, word=w, z=z, F=F["main"], errors=e), open(os.path.join(OUT, "lov1_word_%s.json" % ft), "w")); save("lov1_word_" + ft)
    if what == "rows":
        from concurrent.futures import ProcessPoolExecutor as PP; base = json.load(open(os.path.join(OUT, "lov1_word_%s.json" % ft)))["word"]; F, _ = forecasts(ft); names = [k for k in ROWS if k != "main"] + list(SHOWN); n = 0
        with PP(5) as pool: R = list(pool.map(one, [(ft, k) for k in names]))
        for name, b, e, N, nh in R: w, z = word(b, e, F[name]); cnt = name in ROWS; ch = cnt and w.split(",")[0] != base.split(",")[0]; n += ch; P("%-5s %-30s companions %4d hosts %4d  b %+.3f +- %.3f | halos %+.2f miss %+.1f, law %+.2f miss %+.1f | %s%s" % ("row" if cnt else "shown", name, N, nh, b, e, F[name]["halos"][0], z["halos"], F[name]["law"][0], z["law"], w, "  <- changes" if ch else ""))
        P("%d counted rows change the word: %s" % (n, "FRAGILE" if n else "not fragile")); json.dump(dict(rows=[[r[0], r[1], r[2]] for r in R], changes=n), open(os.path.join(OUT, "lov1_rows_%s.json" % ft), "w")); save("lov1_rows_" + ft)
