"""LGR1 runs and grade (FROZEN_CRITERIA.md 185107a711, sections 3 to 5).
  python3 -W ignore -B lgr1.py round [KIND ...]     -> known answer (e): the round start, histories 0.4 and 0.25, both footings
  python3 -W ignore -B lgr1.py starts               -> seeds from 21 up, runs without a push, until three pass: _external_data/lgr1/starts.json
  python3 -W ignore -B lgr1.py vote FOOTING [KIND]  -> the voting runs, only after lgr1_check.out says ALL PASS and the starts are chosen
  python3 -W ignore -B lgr1.py rows FOOTING [ROW]   -> rows on the first seed: draw, half; no vote: k140 k280 w750 w850
  python3 -W ignore -B lgr1.py grade                -> lgr1_grade.out / .json
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import json, time; from lgr1_lib import *
LG = []; ROW = dict(draw=dict(seed=2), k140=dict(k=140.), k280=dict(k=280.), w750=dict(wb=750.), w850=dict(wb=850.), fell=dict(fell=5.55)); FINE = 164
def P(s=""): print(s, flush=True); LG.append(s)
path = lambda kind, foot, s, tag="": "%s/%s_%s_s%s%s.json" % (RUNS, kind, foot, s, tag)
def heavy(o, reach):
    """share of heavy points in the cold mass within reach of the body"""
    k = o["_c"] & (((o["_x"] - o["_b"][0]) ** 2).sum(1) < reach ** 2); m = o["_m"][k]; return float(m[m > 2 * o["_m"][o["_c"]].min()].sum() / max(m.sum(), 1.))
def fell(o, snap):
    """lumps of 3e11 Msun or more that are apart at redshift 1 and whose cold matter ends, in the mean place of the half nearest to the body, within 1 Mpc of it"""
    if not snap: return []
    x, m, z = snap[0]; e = o["_x"][o["_c"]]; r = np.sqrt(((e - o["_b"][0]) ** 2).sum(1)); return [M for M, w in lumps(x, m, z) if np.median(r[w]) < 1000]
def blocks(kind, s, n, wide):
    """the part of the start that gets fine points: what ends within 1.3 Mpc (stars equal to gas: 1.7) of the body in a coarse run without a push: TCL4's 3 Mpc in the size of the group, and its neighbours"""
    p = "%s/fine_%s_s%s_n%d_w%d.npz" % (BIG, kind, s, n, wide)
    if not os.path.exists(p):
        S, ib = Q4.start(kind, s, n=n, L=box(kind)); snap = []; o = run(S, kind, "canonical", snap=snap); q = np.zeros((n // 2) ** 3, bool); q[ib[((o["_x"][o["_c"]] - o["_b"][0]) ** 2).sum(1) < (3000. * box(kind) / 81. * (1 + .4 * wide)) ** 2]] = True; q = q.reshape((n // 2,) * 3)
        for _ in range(1 + wide):
            for ax in range(3): q = q | np.roll(q, 1, ax) | np.roll(q, -1, ax)
        np.savez_compressed(p, q=q, body=o["body"], fell=fell(o, snap)); print("  %s seed %s, n %d: coarse run %.0f s, body %.2f of the wanted; %d fine blocks" % (kind, s, n, o["sec"], o["body"], q.sum()), flush=True)
    return np.load(p)
def go(kind, foot, s, tag="", law=None, n=128):
    """one run whose inner 700 kpc hold less than 2 per cent of heavy points; if more, the fine part is made larger"""
    p = path(kind, foot, s, tag)
    if os.path.exists(p): return json.load(open(p))
    for wide in range(4):
        if s in ("e0.4", "e0.25"): S = L3.smooth(kind, float(s[1:]), L=box(kind))
        else: S, _ = Q4.start(kind, s, blocks(kind, s, n, wide)["q"], n=n, L=box(kind))
        snap = []; o = run(S, kind, foot, None if law is None else Law(**law), snap=snap); h = heavy(o, 700.)
        if h < .02: break
        print("  %s: heavy share %.3f, does not count, larger fine part" % (os.path.basename(p), h), flush=True)
    else: raise SystemExit("no clean run for " + p)
    np.savez_compressed(p[:-5] + "_end.npz", x=o["_x"].astype(np.float32), v=o["_v"].astype(np.float32), m=o["_m"].astype(np.float32), cold=o["_c"], calm=o["_calm"], body=np.r_[o["_b"][0], o["_b"][1], o["_b"][2]]); r = {a: b for a, b in o.items() if a[0] != "_"}; r.update(seed=s, tag=tag, heavy=h, wide=wide, places=S[4]["places"], point=S[4]["m"], fell=fell(o, snap)); json.dump(r, open(p + ".tmp", "w")); os.replace(p + ".tmp", p)
    print("%s: miss %+.3f; q at 50 100 150 200 300 500 700 1000 kpc %s; calm share %s; body %.2f, M200 %.2e; %d lumps fell in; %d places, %.0f s" % (os.path.basename(p)[:-5], miss(foot, r["q"], kind), " ".join("%.2f" % z for z in r["q"]), " ".join("%.2f" % z for z in r["calm"]), r["body"], r["M200"], len(r["fell"]), r["places"], r["sec"]), flush=True); return r
def nopush(kind, foot, s):
    """a run without a push does not know the footing: its q against the other footing's law comes from the same masses"""
    o = go(kind, "canonical", s, "_nopush")
    if foot == "canonical": return o
    c, b = np.array([z["c"] for z in o["last"]]), np.array([z["o"] for z in o["last"]]); R2 = A0[foot] * RAD ** 2; q = G * c / R2 / KL(G * b / R2); return dict(o, q=q.mean(0).tolist(), qlast=q[len(q) // 2:].mean(0).tolist())
def starts():
    p = BIG + "/starts.json"; L = json.load(open(p)) if os.path.exists(p) else dict(tried={}, good=[])
    for s in [26, 27, 29, 30] + list(range(31, 51)):                       # AMENDMENT_A1.md; 21 to 25 and 28 are done
        if len(L["good"]) >= 3: break
        if "body" in L["tried"].get(str(s), {}): continue
        z = {k: blocks(k, s, 128, 0) for k in KD}; b = [float(z[k]["body"]) for k in KD]
        if min(b) < .45 or max(b) > 2.: L["tried"][str(s)] = dict(coarse=b, ok=False, why="body, coarse run")
        else:
            b2, n = {}, {}                                                       # the body farther from 1 first; if it fails the other is not run
            for k in sorted(KD, key=lambda k: -abs(math.log(b[KD.index(k)]))):
                o = go(k, "canonical", s, "_nopush"); b2[k], n[k] = o["body"], len(o["fell"])
                if not (.6 <= b2[k] <= 1.6 and n[k] >= 3): break
            ok = bool(len(b2) == 2 and min(b2.values()) >= .6 and max(b2.values()) <= 1.6 and min(n.values()) >= 3); L["tried"][str(s)] = dict(coarse=b, body=list(b2.values()), lumps=list(n.values()), ok=ok); L["good"] += [s] * ok
        print("seed %d: %s" % (s, L["tried"][str(s)]), flush=True); json.dump(L, open(p, "w"))
    return L
def densest(x, m, cold, c0, reach=500., h=100.):
    """TCL4's densest cold place (most cold mass within h, looked for within reach), counted with a tree"""
    from scipy.spatial import cKDTree
    r = np.sqrt(((x - c0) ** 2).sum(1)); k = cold & (r < reach + h + 1); X, w = x[k], m[k]; near = X[((X - c0) ** 2).sum(1) < reach ** 2]; W = sum(u * cKDTree(X[w == u]).query_ball_point(near, h, return_length=True) for u in np.unique(w)); return near[np.argmax(W)], float(W.max())
def dense(o, kind, foot, s, tag=""):
    """q round the densest cold place at the end"""
    z = np.load(path(kind, foot, s, tag)[:-5] + "_end.npz"); x, m, c, b = z["x"].astype(float), z["m"].astype(float), z["cold"], z["body"]; y, _ = densest(x, m, c, b[:3]); d = float(np.linalg.norm(y - b[:3])); r = np.sqrt(((x - y) ** 2).sum(1)); sc = 2000 / Q4.body_radius(kind, o["last"][-1]["t"], b[6]); K = np.array([m[c & (r < R)].sum() for R in RAD]); B = np.array([m[~c & (r < R)].sum() + b[6] * Q4.share_off(kind, d, R, sc) for R in RAD]); R2 = A0[foot] * RAD ** 2; return (G * K / R2 / KL(G * B / R2)).tolist(), d
agree = lambda a: min(a) <= .1 and max(a) >= -.1; side = lambda a: "agree" if agree(a) else "miss, too light" if min(a) > .1 else "miss, too heavy"
if __name__ == "__main__":
    md, A = sys.argv[1], sys.argv[2:]; FO = [f for f in FT if f in A] or list(FT); KO = [k for k in KD if k in A] or list(KD)
    known = lambda: os.path.exists(HERE + "/lgr1_check.out") and "ALL PASS" in open(HERE + "/lgr1_check.out").read()
    if md == "round": [go(k, f, e, law={}) for e in ("e0.4", "e0.25") for k in KO for f in FO]; [go(k, "canonical", "e0.4", "_nopush") for k in KO]
    if md == "starts": print(starts())
    if md == "vote": assert known(); g = json.load(open(BIG + "/starts.json"))["good"][:3]; assert len(g) >= 2; [go(k, f, s, law={}) for s in g for f in FO for k in KO]
    if md == "fell": assert known(); [go(k, f, s, "_fell", law=ROW["fell"]) for f in FO for s in json.load(open(BIG + "/starts.json"))["good"][:3] for k in KO]   # DEPARTURES D10, no vote
    if md == "rows":
        assert known(); s = json.load(open(BIG + "/starts.json"))["good"][0]; R_ = [r for r in list(ROW) + ["half"] if r in A] or ["draw", "half"]
        for r in R_: [go(k, f, s, "_" + r, law=ROW.get(r, {}), n=FINE if r == "half" else 128) for f in FO for k in KO]
        if "half" in R_: [go(k, "canonical", s, "_nopush_half", n=FINE) for k in KO]
    if md == "grade":
        L = json.load(open(BIG + "/starts.json")); g = L["good"][:3]; J = {}
        P("starts: tried %s; voting %s" % ("; ".join("%s %s" % (s, "taken" if v["ok"] else "left out (" + v.get("why", "body %s, lumps %s" % (["%.2f" % b for b in v.get("body", [])], v.get("lumps"))) + ")") for s, v in L["tried"].items()), g))
        for f in FO:
            P("\n%s (miss: measured over model, dex; plus: too light)" % f); W = {}
            for nm, get in (("no push", lambda k, s: nopush(k, f, s)), ("the law of meetings", lambda k, s: go(k, f, s, law={}))):
                O = {(k, s): get(k, s) for k in KD for s in g}; M = {k: [miss(f, O[k, s]["q"], k) for s in g] for k in KD}; av = [float(np.mean(M[k])) for k in KD]; S = [side([M[k][i] for k in KD]) for i in range(len(g))]; W[nm] = av, S, O, M
                P("  %-20s gas alone %s | stars equal to gas %s | averages %+.3f %+.3f, middle %+.3f: %s; seed by seed: %s" % (nm, " ".join("%+.3f" % a for a in M[KD[0]]), " ".join("%+.3f" % a for a in M[KD[1]]), *av, np.mean(av), side(av), ", ".join(S)))
            av, S, O, M = W["the law of meetings"]; cav, cS = W["no push"][:2]; wd = "NOT EVALUABLE (%s)" % ("known answer" if not known() else "control") if not known() or not agree(cav) else "GROUPS FROM GALAXIES AGREE" + (", WEAK" if abs(av[0] - av[1]) > .3 or abs(np.mean(av)) > .1 else "") if agree(av) and S.count("agree") * 3 >= 2 * len(g) else "GROUPS FROM GALAXIES MISS, " + side(av)[6:].upper() if not agree(av) and S.count(side(av)) * 3 >= 2 * len(g) else "CANNOT TELL"
            fr = []; base = agree(av); D = {k: [dense(O[k, s], k, f, s) for s in g] for k in KD}
            for r, a in (("read round the densest cold place", [float(np.mean([miss(f, z[0], k) for z in D[k]])) for k in KD]), ("the last 1 Gyr", [float(np.mean([miss(f, O[k, s]["qlast"], k) for s in g])) for k in KD]), ("measured masses 20 per cent lower", [z + math.log10(.8) for z in av])): t = agree(a) != base; fr += [r] * t; P("    %-36s %+.3f %+.3f: %s%s" % (r, *a, side(a), ", TURNS IT" if t else ""))
            for r, nmr in (("draw", "another draw of the meetings"), ("half", "points of half the weight"), ("k140", "k 140"), ("k280", "k 280"), ("w750", "w_b 750"), ("w850", "w_b 850"), ("fell", "only fallen charge meets")):
                if all(os.path.exists(path(k, f, g[0], "_" + r)) for k in KD): a = [miss(f, go(k, f, g[0], "_" + r)["q"], k) for k in KD]; b = [M[k][0] for k in KD]; t = agree(a) != agree(b); fr += [nmr] * (t and r in ("draw", "half")); P("    first seed, %-24s %+.3f %+.3f: %s%s (main %+.3f %+.3f)" % (nmr, *a, side(a), ", TURNS IT" if t else "", *b))
            if all(os.path.exists(path(k, f, s, "_fell")) for k in KD for s in g):
                Mf = {k: [miss(f, go(k, f, s, "_fell")["q"], k) for s in g] for k in KD}; a = [float(np.mean(Mf[k])) for k in KD]; Sf = [side([Mf[k][i] for k in KD]) for i in range(len(g))]; P("    BESIDE, all starts, only fallen charge meets (D10): gas alone %s | stars equal to gas %s | averages %+.3f %+.3f, middle %+.3f: %s; seed by seed: %s" % (" ".join("%+.3f" % z for z in Mf[KD[0]]), " ".join("%+.3f" % z for z in Mf[KD[1]]), *a, np.mean(a), side(a), ", ".join(Sf)))
            for s in g:
                for k in KD: o = O[k, s]; P("    seed %s %s: q %s | calm share %s | body %.2f, M200 %.2e, %d galaxies fell in: %s 1e11 Msun | densest %.0f kpc off | soft %d, breakings %d, mean y1 + y2 (%.0f km/s)^2" % (s, k, " ".join("%.2f" % z for z in o["q"]), " ".join("%.2f" % z for z in o["calm"]), o["body"], o["M200"], len(o["fell"]), " ".join("%.0f" % (z / 1e11) for z in o["fell"][:8]), D[k][g.index(s)][1], o["meetings"]["soft"], o["meetings"]["broke"], math.sqrt(o["meetings"]["ysum"] / max(o["meetings"]["broke"], 1))))
            for e in ("e0.4", "e0.25"):
                if all(os.path.exists(path(k, f, e)) for k in KD): a = [miss(f, go(k, f, e)["q"], k) for k in KD]; P("    round start, history %s: %+.3f %+.3f: %s" % (e[1:], *a, side(a)))
            P("  WORD %s: %s%s, one program" % (f, wd, ", FRAGILE (%s)" % "; ".join(fr) if fr else "")); J[f] = dict(word=wd, fragile=fr, mean=av, seeds=M, control=cav)
        P("\n" + END); json.dump(J, open(HERE + "/lgr1_grade.json", "w"), indent=0); open(HERE + "/lgr1_grade.out", "w").write("\n".join(LG) + "\n")
