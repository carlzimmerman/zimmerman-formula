"""TCL4 runs and grade. FROZEN_CRITERIA.md (ed614c371e), sections 3 to 5.
  python3 -W ignore -B tcl4_grid.py controls KIND   -> seeds 11, 12, ... until two pass: coarse runs, fine part, full control; writes passing seeds to _external_data/tcl4/starts_KIND.json
  python3 -W ignore -B tcl4_grid.py vote KIND       -> the eight voting runs of that kind (only after its controls)
  python3 -W ignore -B tcl4_grid.py soft            -> known answer (f)
  python3 -W ignore -B tcl4_grid.py grade | MUTATE  -> tcl4_grade.out / .json, tcl4_MUTATE.out (exit 1)
kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing."""
import os, sys, json, math, time; sys.dont_write_bytecode = True
import numpy as np, tcl4_lib as Q
TAU = (0, 2.); LG = []; END = "TCL4; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"
def P(s=""): print(s, flush=True); LG.append(s)
nm = lambda k, f, t, s, tag="": "%s/%s_%s_t%g_s%d%s" % (Q.RUNS, k, f, t, s, tag)
def core(o):
    """points and heavy share of the cold mass within 100 kpc of the densest cold place at the end, and its distance from the body"""
    c, w = Q.densest(o["_x"], o["_m"], o["_c"], o["_b"][0]); k = o["_c"] & (((o["_x"] - c) ** 2).sum(1) < 1e4); m = o["_m"][k]; return dict(points=int(k.sum()), heavy=float(m[m > 2 * o["_m"][o["_c"]].min()].sum() / m.sum()) if o["_m"].max() > 2 * o["_m"][o["_c"]].min() else 1., place=c.tolist(), from_middle=float(np.linalg.norm(c)))
def go(S, k, f, t, s, tag="", save=True, **kw):
    p = nm(k, f, t, s, tag) + ".json"
    if os.path.exists(p): return json.load(open(p))
    print("%s: %d places" % (os.path.basename(p)[:-5], S[4]["places"]), flush=True); o = Q.L3().run(S, k, f, tau=t, log=lambda z: print(z, flush=True), **kw); c = core(o)
    np.savez_compressed(p[:-5] + "_end.npz", x=o["_x"].astype(np.float32), v=o["_v"].astype(np.float32), cold=o["_c"], m=o["_m"].astype(np.float32), body=np.r_[o["_b"][0], o["_b"][1], o["_b"][2]]); r = {a: b for a, b in o.items() if a[0] != "_"}; r.update(seed=s, tag=tag, core=c, start=S[4]); json.dump(r, open(p + ".tmp", "w")); os.replace(p + ".tmp", p)
    q = Q.read(dict(r), f); print("  done: k_run round the densest place %+.2f, round the body %+.2f; core %d points, heavy share %.3f, %.1f Mpc from the middle; M200 %.2e, body %.2f; %.0f s" % (Q.ln(q["qd"].mean()), Q.ln(q["qt"][:, 1].mean()), c["points"], c["heavy"], c["from_middle"] / 1e3, r["M200"], r["body"], r["sec"]), flush=True); r["_raw"] = o; return r
def finepart(k, s, wide=0):
    p = "%s/fine_%s_s%d_w%d.npz" % (Q.BIG, k, s, wide)
    if not os.path.exists(p):
        S, ib = Q.start(k, s); L = Q.L3(); E = [L.run(S, k, "canonical", tau=0, pushon=a, log=None) for a in (False, True)]; q = Q.region(E, [ib, ib], reach=3000. * (1 + .5 * wide), grow_=1 + wide); print("%s seed %d: coarse runs %.0f and %.0f s, k_run round the body %+.2f and %+.2f; fine blocks %d" % (k, s, E[0]["sec"], E[1]["sec"], Q.ln(E[0]["q"][1]), Q.ln(E[1]["q"][1]), q.sum()), flush=True); np.savez_compressed(p, q=q)
    return np.load(p)["q"]
def clean(k, f, t, s, tag="", **kw):
    """a run whose core is finely sampled; if not, the fine part is made larger and the run made again"""
    for w in range(5):
        o = go(Q.start(k, s, finepart(k, s, w))[0], k, f, t, s, tag + ("_w%d" % w if w else ""), **kw); o.pop("_raw", None)
        if o["core"]["heavy"] < .02: return o
        print("  heavy share %.3f, line 0.02: does not count" % o["core"]["heavy"], flush=True)
    raise SystemExit("no clean core for %s %d" % (k, s))
def get(k, f, t, s, tag=""):
    ff = "canonical" if tag.startswith("_nopush") else f
    for w in range(5):
        p = nm(k, ff, t, s, tag + ("_w%d" % w if w else "")) + ".json"
        if os.path.exists(p):
            o = json.load(open(p))
            if o["core"]["heavy"] < .02: return Q.read(o, f)
def passes(k, s): o = [get(k, f, 0, s, "_nopush") for f in Q.FT]; z = [Q.ln(x["qd"].mean()) for x in o]; return min(z) >= 1 and .6 <= o[0]["body"] <= 1.6, z, o[0]["body"]
def observed():
    sys.path.insert(0, Q.HERE + "/../TCL1_threshold_clock_in_clusters"); import tcl1 as T1, tcl1_a1 as A1; C, TC = T1.O.load(), T1.O.clash(); ob = {"T1": T1}
    for f in Q.FT:
        a0 = Q.A0[f]
        for r in Q.RAD[:5]: ob[f, r] = (A1.xcop(C, a0, r), A1.clash(TC, a0, r))
        ob[f, "low"] = (A1.xcop(C, a0, 100., mf=.8), A1.clash(TC, a0, 100., mf=.8)); ob[f, "stars"] = (A1.xcop(C, a0, 100., st=2.), A1.clash(TC, a0, 100., st=1.2))
    return ob
def score(ob, f, kx, kc, key=100., ce=.2, sh=False):
    T1 = ob["T1"]; x, c = [np.array(z) for z in ob[f, key]]; x[0] = x[0] - kx; c[0] = c[0] - kc; a, b = T1.method(x, ce), T1.method(c, ce); J = T1.joint(a, b, sh); return J[0], T1.word(a, b, J[0]), a[0] / a[3], b[0] / b[3]
if __name__ == "__main__":
    md = sys.argv[1]
    if md == "controls":
        k = sys.argv[2]; ok, tried = [], {}
        for s in range(11, 21):
            clean(k, "canonical", 0, s, "_nopush", pushon=False); a, z, b = passes(k, s); tried[s] = [bool(a), *z, b]; print("%s seed %d: control %+.2f canonical, %+.2f alt, body %.2f: %s" % (k, s, *z, b, "VOTES" if a else "does not vote"), flush=True); ok += [s] if a else []
            if len(ok) == 2: break
        json.dump(dict(votes=ok, tried=tried), open(Q.BIG + "/starts_%s.json" % k, "w")); sys.exit(0 if len(ok) == 2 else 1)
    if md == "vote":
        k = sys.argv[2]
        for s in json.load(open(Q.BIG + "/starts_%s.json" % k))["votes"]:
            for t in TAU[::-1]:
                for f in Q.FT: clean(k, f, t, s)
        print("runs ready"); sys.exit()
    if md == "soft": s = json.load(open(Q.BIG + "/starts_xcop.json"))["votes"][0]; clean("xcop", "canonical", 2., s, "_soft5", eps=5.); sys.exit()
    ob = observed(); V = {k: json.load(open(Q.BIG + "/starts_%s.json" % k)) for k in Q.KD}; d100 = lambda o: o["qd"].mean(); best = lambda O, fn: [max(Q.ln(fn(o)) for o in O[k]) for k in Q.KD]
    if md == "MUTATE":
        k = best({k: [get(k, "canonical", 0, s, "_nopush") for s in V[k]["votes"]] for k in Q.KD}, d100); z = score(ob, "canonical", *k); P("runs without a push graded as if they had one: k_run %.2f and %.2f, C %.2f: %s; SHUT is refused: exit 1" % (*k, z[0], z[1])); P(END); open(Q.HERE + "/tcl4_MUTATE.out", "w").write("\n".join(LG) + "\n"); sys.exit(1 if z[1] != "SHUT" else 0)
    OUT = {}
    for k in Q.KD: P("%s like: starts tried %s; voting %s" % (k.upper(), "; ".join("%s: control %+.2f / %+.2f, body %.2f, %s" % (s, z[1], z[2], z[3], "votes" if z[0] else "does not") for s, z in V[k]["tried"].items()), V[k]["votes"]))
    ctl = {}
    for f in Q.FT:
        W = {k: [get(k, f, 0, s, "_nopush") for s in V[k]["votes"]] for k in Q.KD}; ctl[f] = [score(ob, f, Q.ln(d100(a)), Q.ln(d100(b)))[0] for a in W["xcop"] for b in W["clash"]]; P("control %s: C of the four pairs %s" % (f, " ".join("%.2f" % c for c in ctl[f])))
        for k in Q.KD:
            for s, o in zip(V[k]["votes"], W[k]): P("   %s like, start %d: densest place %+.2f; body 50 to 1000 kpc %s; %d core points, heavy share %.3f, M200 %.1e" % (k.upper(), s, Q.ln(d100(o)), " ".join("%+.2f" % Q.ln(q) for q in o["qt"].mean(0)), o["core"]["points"], o["core"]["heavy"], o["M200"]))
    holds = all(any(abs(c) < 3 for c in ctl[f]) for f in Q.FT); P("control line: %s" % ("holds" if holds else "FAILS: NOT EVALUABLE"))
    for f in Q.FT:
        P("\n%s\nreal clusters at 100 kpc: X-COP %.2f, CLASH %.2f" % (f, ob[f, 100.][0][0].mean(), ob[f, 100.][1][0].mean()))
        for t in TAU:
            O = {k: [get(k, f, t, s) for s in V[k]["votes"]] for k in Q.KD}; K = best(O, d100); z = score(ob, f, *K); rows = {}
            for r in (100., 150., 200., 300.): j = list(Q.RAD).index(r); rows["body as centre, %g kpc" % r] = score(ob, f, *best(O, lambda o: o["qt"][:, j].mean()), r)[:2]
            for lab, kw in (("masses 20 per cent lower", dict(key="low")), ("stars twice", dict(key="stars")), ("common error 0.3", dict(ce=.3)), ("one error for both", dict(sh=True))): rows[lab] = score(ob, f, *K, **kw)[:2]
            rows["last 1 Gyr"] = score(ob, f, *best(O, lambda o: o["qd"][len(o["qd"]) // 2:].mean()))[:2]; rows["kindest single time"] = score(ob, f, *best(O, lambda o: o["qd"].max()))[:2]; fr = [a for a, b in rows.items() if b[1] != z[1]]; ff = score(ob, f, *best(O, lambda o: o["qt"][:, 0].mean()), 50.); OUT["%s|%g" % (f, t)] = dict(C=z[0], word=z[1], k=K, fragile=fr, rows={a: list(b) for a, b in rows.items()}, fifty=list(ff))
            P("tau %-4s k_run %+.2f and %+.2f, C %.2f (X-COP %.1f, CLASH %.1f): %s%s" % ("%g" % t if t else "none", *K, z[0], z[2], z[3], z[1], ", FRAGILE (" + "; ".join(fr) + ")" if fr else "")); P("      rows: " + "; ".join("%s %.1f %s" % (a, *b) for a, b in rows.items()) + "; printed only: 50 kpc %.1f %s" % ff[:2])
            for k in Q.KD:
                for s, o in zip(V[k]["votes"], O[k]): P("      %s like, start %d: densest place %+.2f, single times %.2f to %.2f times the law, %.0f kpc off the body; body 50 to 1000 kpc %s; %d core points, heavy share %.3f; M200 %.1e, body %.2f; momentum %.3f" % (k.upper(), s, Q.ln(d100(o)), o["qd"].min(), o["qd"].max(), np.mean([w["dens"][0] for w in o["last"]]), " ".join("%+.2f" % Q.ln(q) for q in o["qt"].mean(0)), o["core"]["points"], o["core"]["heavy"], o["M200"], o["body"], o["mom"]))
        w = [OUT["%s|%g" % (f, t)]["word"] for t in TAU]; fr = any(OUT["%s|%g" % (f, t)]["fragile"] for t in TAU); lane = "NOT EVALUABLE" if not holds else "SHUT FOR LUMPY CLUSTERS TOO" if all(x == "SHUT" for x in w) else "LEFT OPEN at tau " + ", ".join("%g" % t if t else "none" for t, x in zip(TAU, w) if x != "SHUT"); OUT[f] = dict(word=lane, fragile=bool(fr)); P("LANE'S WORD %s: %s%s" % (f, lane, ", FRAGILE" if fr else ""))
    s = V["xcop"]["votes"][0]; o = get("xcop", "canonical", 2., s, "_soft5")
    if o: a, b = Q.ln(d100(get("xcop", "canonical", 2., s))), Q.ln(d100(o)); P("\n(f) softening 5 kpc, X-COP like, canonical, 2 Gyr, start %d: k_run %+.2f against %+.2f: %s (line 0.20)" % (s, b, a, "PASS" if abs(a - b) < .2 else "FAIL"))
    json.dump(OUT, open(Q.HERE + "/tcl4_grade.json", "w"), indent=0); P("\n" + END); open(Q.HERE + "/tcl4_grade.out", "w").write("\n".join(LG) + "\n")
