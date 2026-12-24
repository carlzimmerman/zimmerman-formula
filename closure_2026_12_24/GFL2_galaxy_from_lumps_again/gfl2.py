"""GFL2 runs and grade (FROZEN_CRITERIA.md, sections 3 to 5). Every run is one file and is not made twice. Friends of friends, M200 and the shape reader are GFL1's, read from its files.
  python3 -W ignore -B gfl2.py coarse SEED ...        -> coarse runs without a push
  python3 -W ignore -B gfl2.py starts [N]             -> seeds from 21 up, until N (3) are taken; never prints the pull against the law
  python3 -W ignore -B gfl2.py run FOOTING START ROW  -> START: place in the list of taken seeds. ROW: main draw half standin soft3 nopush nopush_half
  python3 -W ignore -B gfl2.py grade                  -> gfl2_grade.out / .json
Information only; adopts nothing; kappa = 1/2, 5.41 FITTED; footings never pooled."""
import gfl2_lib; from gfl2_lib import *
_D = ROOT + "/closure_2026_12_24/GFL1_galaxy_from_lumps/"
def _part(p, a, b): t = open(_D + p).read().split("\n"); i = [k for k, l in enumerate(t) if l.startswith(a)][0]; j = [k for k, l in enumerate(t) if l.startswith(b)][0]; exec("\n".join(t[i:j]), globals())
_part("gfl1.py", "def m200", "def blocks"); _part("gfl1_beside.py", "def flat", "def grad_share")
CONDS, FINE, LG = Q4.CONDS, 160, []; VOTE = lambda f: np.array([10., 15., 20., 30., 40., 50., 60., EDGE[f, MB] / 2, EDGE[f, MB]]); SIDE = (5., 7., 100., 120.); LEAST, NEAR, PART = 9e10, 225., 650.
ROW = dict(main={}, draw=dict(law=dict(seed=2)), half=dict(n=FINE), standin=dict(field=0), soft3=dict(eps=3.), nopush=dict(push=0), nopush_half=dict(push=0, n=FINE)); NAME = dict(draw="another draw of the meetings", half="points of half the weight", standin="the stand-in push", soft3="softening 3 kpc")
def P(s=""): print(s, flush=True); LG.append(s)
def stray(o, t0=10.8):
    """how far the cold mass inside 60 and 155 kpc strays from today's after t0"""
    H = o["hist"] + o["last"]; c = lambda z, q: float(np.interp(q, o["r"], z["c"])); return [max(abs(c(z, q) / c(H[-1], q) - 1) for z in H if z["t"] > t0) for q in (60., 155.)]
def blocks(s, n, wide):
    """the part that gets fine points: what ends within 650 kpc of the galaxy in a coarse run without a push, and its neighbours"""
    p = "%s/fine_s%d_n%d_w%d.npz" % (BIG, s, n, wide)
    if not os.path.exists(p):
        S, ib = Q4.start(kind(X60), s, None, conds=CONDS, n=n, L=box(X60)); o = run(S, "canonical", X=X60); q = np.zeros((n // 2) ** 3, bool); q[ib[((o["_x"] - o["body"][0]) ** 2).sum(1) < (PART * (1 + .4 * wide)) ** 2]] = True; q = q.reshape((n // 2,) * 3)
        for _ in range(1 + wide):
            for ax in range(3): q = q | np.roll(q, 1, ax) | np.roll(q, -1, ax)
        np.savez_compressed(p[:-4] + "_tmp.npz", q=q, m200=m200(o)[0], stray=stray(o)); os.replace(p[:-4] + "_tmp.npz", p); print("  seed %d, n %d: coarse run %.0f s, M200 %.1f times the ordinary matter, strays %.2f %.2f; %d fine blocks" % (s, n, o["sec"], m200(o)[0] / MB, *stray(o), q.sum()), flush=True)
    return np.load(p)
path = lambda f, s, row: "%s/%s_s%d_%s.json" % (RUNS, f, s, row)
def go(f, s, row, make=True):
    if row.startswith("nopush"): f = "canonical"                                   # without a push a run does not know the footing
    p = path(f, s, row)
    if os.path.exists(p): return json.load(open(p))
    assert make, p; w = dict(ROW[row]); law, n, push = w.pop("law", {}), w.pop("n", 128), w.pop("push", 1); gfl2_lib.FIELD = field_push if w.pop("field", 1) else None
    for wide in range(4):
        S, _ = Q4.start(kind(X60), s, blocks(s, n, wide)["q"], conds=CONDS, n=n, L=box(X60)); o = run(S, f, Law(**law) if push else None, X=X60, log=lambda t: print(t, flush=True), **w)
        if o["heavy"] < .02: break
        print("  heavy share %.3f, does not count, larger fine part" % o["heavy"], flush=True)
    else: raise SystemExit("no clean run")
    np.savez_compressed(p[:-5] + "_end.npz", x=o["_x"].astype(np.float32), v=o["_v"].astype(np.float32), m=o["_m"].astype(np.float32), calm=o["_calm"], fine=o["_fine"], **{"z" + k: v for k, v in o["_shot"].items()}); r = {a: b for a, b in o.items() if a[0] != "_"}; r["m200"], r["r200"] = m200(o); r.update(seed=s, row=row, wide=wide, sha=SHA)
    fx, mf = o["_x"][o["_fine"]], o["point"]; L = lumps(o["_shot"]["2.00"], mf, 2., LEAST); rb = np.sqrt(((fx - o["body"][0]) ** 2).sum(1)); r["fell"] = [M for M, w_ in L if np.median(rb[w_]) < NEAR]; E = lumps(fx, mf, 0., 3e10); r["near"] = sorted([(M, float(np.linalg.norm(np.median(fx[w_], 0) - o["body"][0]))) for M, w_ in E], reverse=True)[1:6] if E else []; k = o["_x"] - np.array(o["body"][0]); r["flat"] = [flat(k, o["_m"].astype(float), a) for a in (30., 60., 100.)]
    k = fx[rb < 100]; w_ = L3.within(k - o["body"][0], k - o["body"][0], np.full(len(k), mf), 10.); r["off"] = float(np.linalg.norm(k[int(w_.argmax())] - o["body"][0])); json.dump(r, open(p + ".tmp", "w")); os.replace(p + ".tmp", p); q = r["meetings"]
    print("%s done, %.0f s%s" % (os.path.basename(p)[:-5], r["sec"], "; made / asked %.4f, broke %d, calm %.3f" % (q["got"] / max(q["want"], 1e-9), q["broke"], o["_calm"][o["_fine"]].mean()) if q else ""), flush=True); return r
def dd(o, f, rad=None, c=None): r = np.array(o["r"]); return np.interp(np.log(VOTE(f) if rad is None else rad), np.log(r), miss(f, r, o["c"] if c is None else c))
def weigh(o): F_ = o["fell"]; s = stray(o); X = o["m200"] / MB; near = [a for a in o["near"] if a[0] > o["m200"] / 4 and a[1] < 500]; why = ["weight"] * (not 35 <= X <= 100) + ["not quiet"] * (max(s) > .15) + ["lumps"] * (len(F_) < 3 or F_[0] >= o["m200"] / 2) + ["not lone"] * bool(near) + ["not in the middle"] * (o["off"] > 10); return dict(ok=not why, why=", ".join(why), weight=X, stray=s, lumps=len(F_), heaviest=F_[0] / o["m200"] if F_ else 0., off=o["off"])
def starts(want=3):
    p = BIG + "/starts.json"; L = json.load(open(p)) if os.path.exists(p) else dict(tried={}, good=[])
    for s in range(21, 81):
        if len(L["good"]) >= want: break
        if str(s) in L["tried"]: continue
        b = blocks(s, 128, 0); X = float(b["m200"]) / MB; y = [float(a) for a in b["stray"]]
        if not 28 <= X <= 110 or max(y) > .35: L["tried"][str(s)] = dict(ok=False, why="coarse run, weight %.1f, strays %.2f %.2f" % (X, *y))
        else: v = weigh(go("canonical", s, "nopush")); L["tried"][str(s)] = v; L["good"] += [s] * v["ok"]
        print("seed %d: %s" % (s, L["tried"][str(s)]), flush=True); json.dump(L, open(p, "w"))
    return L
on = lambda d: bool((abs(d) <= .1).all()); side = lambda d: "on" if on(d) else "too heavy" if d[np.argmax(abs(d))] > 0 else "too light"
def settled(o, f, k=9):
    """time in Gyr from which |d| stays inside the line at the first k voting radii"""
    t = None
    for z in o["hist"] + o["last"]: d = dd(o, f, c=z["c"])[:k]; t = (z["t"] if t is None else t) if on(d) else None
    return "%.1f" % t if t else "never"
def word(D, DC):
    S, C = [side(d) for d in D], [on(d) for d in DC]; h, l = S.count("too heavy"), S.count("too light")
    return "NO TEST" if sum(C) >= 2 else "LUMPS SETTLE ON THE LAW WHERE ORDINARY HALOS DO NOT" if S.count("on") >= 2 and on(np.mean(D, 0)) else "LUMPS DO NOT SETTLE, too heavy" if h >= 2 else "LUMPS DO NOT SETTLE, too light" if l >= 2 else "CANNOT TELL"
if __name__ == "__main__":
    md = sys.argv[1]
    if md == "coarse": [blocks(int(s), 128, 0) for s in sys.argv[2:]]
    if md == "starts": print(starts(int(sys.argv[2]) if len(sys.argv) > 2 else 3)["good"])
    if md == "run": f, i, row = sys.argv[2], int(sys.argv[3]), sys.argv[4]; assert row.startswith("nopush") or "ALL PASS" in open(HERE + "/gfl2_check.out").read(); go(f, json.load(open(BIG + "/starts.json"))["good"][i], row)
    if md == "grade":
        st = json.load(open(BIG + "/starts.json")); g = [s for s in st["good"] if s not in st.get("dropped", [])][:3]; J = {}; fm = lambda d: " ".join("%+.3f" % a for a in d); known = "ALL PASS" in open(HERE + "/gfl2_check.out").read()
        P("starts: " + "; ".join("%s %s" % (s, "TAKEN, weight %.1f, strays %.2f %.2f, %d lumps at redshift 2, heaviest %.2f of M200" % (v["weight"], *v["stray"], v["lumps"], v["heaviest"]) if v["ok"] else "left out (%s)" % v["why"]) for s, v in st["tried"].items()) + "\nvoting: %s" % g)
        for f in FT:
            R = VOTE(f); P("\n%s: d = log10(pull / law's pull), mean of the last 1 Gyr, at %s kpc" % (f, " ".join("%.0f" % a for a in R))); O = [go(f, s, "main", False) for s in g]; C = [go(f, s, "nopush", False) for s in g]; D, DC = [dd(o, f) for o in O], [dd(o, f) for o in C]; lost, read, fr, ran = [], [], [], []
            for nm, DD in (("push and meetings", D), ("ORDINARY HALOS", DC)): [P("  %-18s start %d  %s  %s" % (nm, s, fm(d), side(d))) for s, d in zip(g, DD)]; P("  %-18s mean      %s" % (nm, fm(np.mean(DD, 0))))
            for s, o in zip(g, O): q = o["meetings"]; lost.append(abs(q["got"] / q["want"] - 1)); N = np.array(o["net"]); late = N[N[:, 0] > 10]; P("    start %d: at 5 7 100 120 kpc %s; calm inside 10, 60 kpc and R: %s; on the law for good from %s Gyr, up to R/2 from %s; breakings %d; made / asked %.4f; M200 %.1f; shortest over longest axis inside 30 60 100 kpc %s; field equation's change of the push %.2f of it; heavy %.4f" % (s, fm(dd(o, f, SIDE)), " ".join("%.3f" % np.interp(a, o["r"], o["calm"]) for a in (10, 60, R[-1])), settled(o, f), settled(o, f, 8), q["broke"], q["got"] / q["want"], o["m200"] / MB, " ".join("%.2f" % a[1] for a in o["flat"]), late[:, 3].mean(), o["heavy"]))
            for s, d in zip(g, DC): h = dd(go(f, s, "nopush_half", False), f) - d; read.append(bool((abs(h) < .05).all())); P("  (g) ordinary halo, start %d, points of half the weight less main: %s: %s (0.05)" % (s, fm(h), "PASS" if read[-1] else "FAIL"))
            for r in NAME:
                if os.path.exists(path(f, g[0], r)): o = go(f, g[0], r); d = dd(o, f); t = on(d) != on(D[0]); fr += [NAME[r]] * t; ran.append(NAME[r]); q = o["meetings"]; lost.append(abs(q["got"] / q["want"] - 1)); P("  row, start %d, %-30s %s  %s%s" % (g[0], NAME[r], fm(d), side(d), ", TURNS IT" if t else ""))
                else: P("  row, %s: NOT RUN" % NAME[r])
            w = "NOT EVALUABLE (%s)" % ("known answer" if not known else "radii cannot be read" if not all(read) else "meetings lost") if not known or not all(read) or max(lost) > .03 else word(D, DC)
            P("  WORD %s: %s%s; one program. FRAGILE tested on: %s" % (f, w, ", FRAGILE (%s)" % "; ".join(fr) if fr else "", "; ".join(ran) or "nothing")); P("  beside, up to R/2 only: %s" % word([d[:8] for d in D], [d[:8] for d in DC])); J[f] = dict(word=w, fragile=fr, rows=ran, radii=R.tolist(), d=[d.tolist() for d in D], ordinary=[d.tolist() for d in DC])
        P("\n" + END); json.dump(J, open(HERE + "/gfl2_grade.json", "w"), indent=0); open(HERE + "/gfl2_grade.out", "w").write("\n".join(LG) + "\n")
