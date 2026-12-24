"""GFL1 runs and grade (FROZEN_CRITERIA.md sections 3 to 5). Every run is one file and is not made twice.
  python3 -W ignore -B gfl1.py starts                 -> seeds from 1 up, runs without a push, until three are taken: _external_data/gfl1/starts.json
  python3 -W ignore -B gfl1.py run FOOTING START ROW  -> one run. START: 0, 1, 2 (place in the list of taken seeds). ROW: main draw half soft3 soft075 all nopush nopush_half
  python3 -W ignore -B gfl1.py grade                  -> gfl1_grade.out / .json
Information only; adopts nothing; kappa = 1/2, 5.41 FITTED; footings never pooled."""
from gfl1_lib import *
CONDS = Q4.CONDS; FINE = 160; LG = []
VOTE = lambda f, M=MB: np.array([r * (M / 1e11) ** .5 for r in (10., 15., 20., 30., 40., 50., 60.)] + [EDGE[f, M] / 2, EDGE[f, M]]); SIDE = (5., 7., 100., 120.)
ROW = dict(main={}, draw=dict(law=dict(seed=2)), half=dict(n=FINE), soft3=dict(eps=3.), soft075=dict(eps=.75), all=dict(law=dict(fell=0.)), nopush=dict(push=0), nopush_half=dict(push=0, n=FINE)); NAME = dict(draw="another draw of the meetings", half="points of half the weight", soft3="softening 3 kpc", soft075="softening 0.75 kpc", all="all charge meets")
def P(s=""): print(s, flush=True); LG.append(s)
def m200(o):
    r = np.sqrt(((o["_x"] - o["body"][0]) ** 2).sum(1)); q = np.argsort(r); M = np.cumsum(o["_m"][q]); z = np.flatnonzero(M / (4 * math.pi / 3 * r[q] ** 3) > 200 * T.RC); return float(M[z[-1]]), float(r[q][z[-1]])
def lumps(x, m, z, least, ll=.2):
    """friends of friends of the fine points, each of weight m, at redshift z: (mass, members)"""
    from scipy.sparse import coo_matrix; from scipy.sparse.csgraph import connected_components
    x = np.asarray(x, float); p = cKDTree(x).query_pairs(ll * (m / (T.RCOLD * (1 + z) ** 3)) ** (1 / 3), output_type="ndarray"); c = connected_components(coo_matrix((np.ones(len(p)), (p[:, 0], p[:, 1])), shape=(len(x),) * 2), directed=False)[1]; M = np.bincount(c) * m; return [(float(M[a]), np.flatnonzero(c == a)) for a in np.argsort(-M) if M[a] >= least]
def blocks(s, n, wide):
    """the part that gets fine points: what ends within 450 kpc of the galaxy in a coarse run without a push, and its neighbours"""
    p = "%s/fine_s%d_n%d_w%d.npz" % (BIG, s, n, wide)
    if not os.path.exists(p):
        S, ib = Q4.start(kind(X0), s, None, conds=CONDS, n=n, L=box(X0)); o = run(S, "canonical"); q = np.zeros((n // 2) ** 3, bool); q[ib[((o["_x"] - o["body"][0]) ** 2).sum(1) < (450. * (1 + .4 * wide)) ** 2]] = True; q = q.reshape((n // 2,) * 3)
        for _ in range(1 + wide):
            for ax in range(3): q = q | np.roll(q, 1, ax) | np.roll(q, -1, ax)
        np.savez_compressed(p, q=q, m200=m200(o)[0]); print("  seed %d, n %d: coarse run %.0f s, M200 %.1f times the ordinary matter; %d fine blocks" % (s, n, o["sec"], m200(o)[0] / MB, q.sum()), flush=True)
    return np.load(p)
path = lambda f, s, row: "%s/%s_s%d_%s.json" % (RUNS, f, s, row)
def go(f, s, row, make=True):
    if row.startswith("nopush"): f = "canonical"                          # without a push a run does not know the footing
    p = path(f, s, row)
    if os.path.exists(p): return json.load(open(p))
    assert make, p; w = dict(ROW[row]); law, n, push = w.pop("law", {}), w.pop("n", 128), w.pop("push", 1)
    for wide in range(4):
        S, _ = Q4.start(kind(X0), s, blocks(s, n, wide)["q"], conds=CONDS, n=n, L=box(X0)); o = run(S, f, Law(**law) if push else None, log=lambda t: print(t, flush=True), **w)
        if o["heavy"] < .02: break
        print("  heavy share %.3f, does not count, larger fine part" % o["heavy"], flush=True)
    else: raise SystemExit("no clean run")
    np.savez_compressed(p[:-5] + "_end.npz", x=o["_x"].astype(np.float32), v=o["_v"].astype(np.float32), m=o["_m"].astype(np.float32), calm=o["_calm"], fine=o["_fine"], **{"z" + k: v for k, v in o["_shot"].items()}); r = {a: b for a, b in o.items() if a[0] != "_"}; r["m200"], r["r200"] = m200(o); r.update(seed=s, row=row, wide=wide)
    fx, mf = o["_x"][o["_fine"]], o["point"]; L = lumps(o["_shot"]["2.00"], mf, 2., 3e10); rb = np.sqrt(((fx - o["body"][0]) ** 2).sum(1)); r["fell"] = [M for M, w_ in L if np.median(rb[w_]) < 155.]; E = lumps(fx, mf, 0., 1e10); r["near"] = sorted([(M, float(np.linalg.norm(np.median(fx[w_], 0) - o["body"][0]))) for M, w_ in E], reverse=True)[1:6] if E else []
    k = fx[rb < 100]; w_ = L3.within(k - o["body"][0], k - o["body"][0], np.full(len(k), mf), 10.); r["off"] = float(np.linalg.norm(k[int(w_.argmax())] - o["body"][0])); json.dump(r, open(p + ".tmp", "w")); os.replace(p + ".tmp", p); q = r["meetings"]
    print("%s: d %s; calm %.3f; %s; %.0f s" % (os.path.basename(p)[:-5], " ".join("%+.3f" % a for a in dd(r, r["foot"])), o["_calm"][o["_fine"]].mean(), "made / asked %.4f, most in a round %.1f, broke %d" % (q["got"] / max(q["want"], 1e-9), q["most"], q["broke"]) if q else "M200 %.1f, lumps %s, off %.1f" % (r["m200"] / MB, ["%.1e" % a for a in r["fell"][:6]], r["off"]), r["sec"]), flush=True); return r
def dd(o, f, rad=None, c=None): r = np.array(o["r"]); return np.interp(np.log(VOTE(f) if rad is None else rad), np.log(r), miss(f, r, o["c"] if c is None else c))
def cold(o, f):
    """cold charge alone over the law's, dex"""
    r = np.array(o["r"]); w = VOTE(f); return np.interp(np.log(w), np.log(r), np.log10(np.maximum(o["c"], 1.) * G / r ** 2 / (lawpull(f, MB, r) - Q.gb(MB, r))))
def starts():
    p = BIG + "/starts.json"; L = json.load(open(p)) if os.path.exists(p) else dict(tried={}, good=[])
    for s in range(1, 15):
        if len(L["good"]) >= 3: break
        if str(s) in L["tried"]: continue
        X = float(blocks(s, 128, 0)["m200"]) / MB
        if not 11 <= X <= 42: L["tried"][str(s)] = dict(ok=False, why="coarse run, weight %.1f" % X)
        else:
            o = go("canonical", s, "nopush"); X = o["m200"] / MB; F_ = o["fell"]; near = [a for a in o["near"] if a[0] > o["m200"] / 4 and a[1] < 500]; why = ["weight"] * (not 14 <= X <= 34) + ["lumps"] * (len(F_) < 3 or F_[0] >= o["m200"] / 2) + ["not lone"] * bool(near) + ["not in the middle"] * (o["off"] > 10); L["tried"][str(s)] = dict(ok=not why, why=", ".join(why), weight=X, lumps=len(F_), heaviest=F_[0] / o["m200"] if F_ else 0., off=o["off"]); L["good"] += [s] * (not why)
        print("seed %d: %s" % (s, L["tried"][str(s)]), flush=True); json.dump(L, open(p, "w"))
    return L
on = lambda d: bool((abs(d) <= .1).all()); side = lambda d: "on" if on(d) else "too heavy" if d[np.argmax(abs(d))] > 0 else "too light"
def settled(o, f):
    """time in Gyr from which |d| stays inside the line at every voting radius"""
    t = None
    for z in o["hist"] + o["last"]: d = dd(o, f, c=z["c"]); t = (z["t"] if t is None else t) if on(d) else None
    return t
if __name__ == "__main__":
    md = sys.argv[1]
    if md == "starts": print(starts()["good"])
    if md == "run":
        f, i, row = sys.argv[2], int(sys.argv[3]), sys.argv[4]; assert row.startswith("nopush") or "ALL PASS" in open(HERE + "/gfl1_check.out").read(); go(f, json.load(open(BIG + "/starts.json"))["good"][i], row)
    if md == "grade":
        st = json.load(open(BIG + "/starts.json")); g = st["good"][:3]; J = {}; fm = lambda d: " ".join("%+.3f" % a for a in d); known = "ALL PASS" in open(HERE + "/gfl1_check.out").read()
        P("starts: " + "; ".join("%s %s" % (s, "TAKEN" if v["ok"] else "left out (%s)" % v["why"]) + (" weight %.1f, %d lumps at redshift 2, heaviest %.2f of M200" % (v["weight"], v["lumps"], v["heaviest"]) if "weight" in v else "") for s, v in st["tried"].items()))
        for f in FT:
            R = VOTE(f); P("\n%s: d = log10(pull / law's pull), mean of the last 1 Gyr, at %s kpc" % (f, " ".join("%.0f" % a for a in R))); O = [go(f, s, "main", False) for s in g]; C = [go(f, s, "nopush", False) for s in g]; D, DC = [dd(o, f) for o in O], [dd(o, f) for o in C]; S = [side(d) for d in D]; hv = np.mean(D, 0); lost = []
            for nm, DD, OO in (("push and meetings", D, O), ("CONTROL, no push", DC, C)):
                for s, d, o in zip(g, DD, OO): P("  %-18s start %-2d %s  %s | cold charge alone %s" % (nm, s, fm(d), side(d), fm(cold(o, f))))
                P("  %-18s mean     %s" % (nm, fm(np.mean(DD, 0))))
            for s, o in zip(g, O): q = o["meetings"]; lost.append(abs(q["got"] / q["want"] - 1)); P("    start %d: at 5 7 100 120 kpc %s; calm inside 10, 60 kpc and R: %s; settled from %s Gyr; made / asked %.4f, most in a round %.1f, touches %.2e, breakings %d; M200 %.1f; heavy %.4f" % (s, fm(dd(o, f, SIDE)), " ".join("%.3f" % np.interp(a, o["r"], o["calm"]) for a in (10, 60, R[-1])), "%.1f" % settled(o, f) if settled(o, f) else "never", q["got"] / q["want"], q["most"], q["touch"], q["broke"], o["m200"] / MB, o["heavy"]))
            half = dd(go(f, g[0], "nopush_half", False), f) - DC[0]; read = bool((abs(half) < .05).all()); P("  (g) control, start %d, points of half the weight less main: %s: %s (0.05)" % (g[0], fm(half), "PASS" if read else "FAIL")); fr = []
            for r in NAME:
                if os.path.exists(path(f, g[0], r)): o = go(f, g[0], r); d = dd(o, f); t = on(d) != on(D[0]); fr += [NAME[r]] * t; q = o["meetings"]; lost.append(abs(q["got"] / q["want"] - 1)); P("  row, start %d, %-30s %s  %s%s; made / asked %.4f" % (g[0], NAME[r], fm(d), side(d), ", TURNS IT" if t else "", q["got"] / q["want"]))
                else: P("  row %s: NOT RUN" % NAME[r])
            if not known or not read or max(lost) > .03: w = "NOT EVALUABLE (%s)" % ("known answer" if not known else "radii cannot be read" if not read else "meetings lost")
            elif S.count("on") >= 2 and on(hv): w = "GALAXIES FROM LUMPS SETTLE ON THE LAW"
            elif max(S.count("too light"), S.count("too heavy")) >= 2: w = "GALAXIES FROM LUMPS DO NOT SETTLE, " + max(("too light", "too heavy"), key=S.count)
            else: w = "CANNOT TELL"
            P("  WORD %s: %s%s, one program. Control on the law in %d of 3 starts." % (f, w, ", FRAGILE (%s)" % "; ".join(fr) if fr else "", sum(on(d) for d in DC))); J[f] = dict(word=w, fragile=fr, radii=R.tolist(), d=[d.tolist() for d in D], control=[d.tolist() for d in DC])
        P("\n" + END); json.dump(J, open(HERE + "/gfl1_grade.json", "w"), indent=0); open(HERE + "/gfl1_grade.out", "w").write("\n".join(LG) + "\n")
