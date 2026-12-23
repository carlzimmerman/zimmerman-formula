"""TCL3 runs and grade. FROZEN_CRITERIA.md (d15d7ca8c4), sections 2 to 4; DEPARTURES.md.
  python3 -W ignore -B tcl3_grid.py run [i/n]        -> _external_data/tcl3/runs/*.json (16 voting, 4 controls, then the finer run (d), the page's softening, and tau 0.5 and 4 without a vote)
  python3 -W ignore -B tcl3_grid.py grade | MUTATE   -> tcl3_grade.out / .json, tcl3_MUTATE.out (exit 1)
Kindest seed: taken for each kind of cluster by itself, since the starts of the two kinds are not related; this is the milder reading. kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing."""
import os, sys, json, math, time; sys.dont_write_bytecode = True
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); BIG = os.path.dirname(os.path.dirname(HERE)) + "/_external_data/tcl3"; RUNS = BIG + "/runs"; FT = ("canonical", "alt"); KD = ("xcop", "clash"); TAU = (0, 2.); RAD = [50., 100., 150., 200., 300., 500., 1000.]; LG = []
G = 4.301969083190199e-06; A0 = {"canonical": 2888.307771, "alt": 3490.54384}; KL = lambda b: (-b + np.sqrt(b * b + 4 * b)) / 2
END = "TCL3; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"
def P(s=""): print(s, flush=True); LG.append(s)
nm = lambda kind, f, tau, seed, tag="": "%s_%s_t%g_s%d%s" % (kind, f, tau, seed, tag)
def jobs():
    ctl = [(k, "canonical", 0, s, "_nopush", dict(pushon=False), {}) for s in (1, 2) for k in KD]                 # a0 enters only through the push, so one run serves both footings
    v = [(k, f, t, s, "", {}, {}) for s in (1, 2) for t in TAU for f in FT for k in KD]
    d = [("xcop", "canonical", 0, 1, "_fine", dict(eps=7.), dict(n=162))]; e = [("xcop", "canonical", 0, 1, "_soft20", dict(eps=20.), {})]
    return ctl[:2] + v[:8] + ctl[2:] + v[8:] + e + d + [(k, f, t, 1, "", {}, {}) for t in (.5, 4.) for f in FT for k in KD]
def third(): return [(k, "canonical", 0, 3, "_nopush", dict(pushon=False), {}) for k in KD] + [(k, f, t, 3, "", {}, {}) for t in TAU for f in FT for k in KD]
def get(kind, f, tau, seed, tag=""):
    o = json.load(open(RUNS + "/" + nm(kind, "canonical" if tag == "_nopush" else f, tau, seed, tag) + ".json")); c, b = np.array([z["c"] for z in o["last"]]), np.array([z["o"] for z in o["last"]]); R2 = A0[f] * np.array(RAD) ** 2; o["qt"] = G * c / R2 / KL(G * b / R2); d = [z["dens"] for z in o["last"]]; o["qd"] = np.array([G * z[1] / (A0[f] * 1e4) / KL(G * z[2] / (A0[f] * 1e4)) if z else np.nan for z in d]); return o
if __name__ == "__main__":
    md = sys.argv[1]
    if md == "run":
        import tcl3_lib as L; i, n = [int(x) for x in (sys.argv[2] if len(sys.argv) > 2 else "0/1").split("/")]; t0 = time.time(); J = jobs() + (third() if "third" in sys.argv else [])
        for j, (k, f, t, s, tag, kw, st) in enumerate(J):
            p = RUNS + "/" + nm(k, f, t, s, tag) + ".json"
            if j % n != i or os.path.exists(p): continue
            S = L.lumpy(k, s, **st); print("%s: %d places" % (nm(k, f, t, s, tag), S[4]["places"]), flush=True); o = L.run(S, k, f, tau=t, log=lambda z: print(z, flush=True), **kw); np.savez_compressed(p[:-5] + "_end.npz", x=o["_x"].astype(np.float32), v=o["_v"].astype(np.float32), cold=o["_c"], m=o["_m"].astype(np.float32), body=np.r_[o["_b"][0], o["_b"][1], o["_b"][2]])
            o = {a: b for a, b in o.items() if a[0] != "_"}; o.update(seed=s, tag=tag, start={a: float(b) for a, b in S[4].items()}); json.dump(o, open(p + ".tmp", "w")); os.replace(p + ".tmp", p); print("  done: k_run at 100 kpc %+.2f, largest K/K_law %.2f, M200 %.2e, body %.2f, momentum left %.4f, %d steps, %.0f s (all %.0f s)" % (math.log(max(o["q"][1], 1e-3)), o["qmax"][1], o["M200"], o["body"], o["mom"], o["steps"], o["sec"], time.time() - t0), flush=True)
        print("runs ready"); sys.exit()
    sys.path.insert(0, HERE + "/../TCL1_threshold_clock_in_clusters"); import tcl1 as T1, tcl1_a1 as A1
    C, TC = T1.O.load(), T1.O.clash(); obs = {}
    for f in FT:
        a0 = A0[f]
        for r in RAD[:5]: obs[f, r] = (A1.xcop(C, a0, r), A1.clash(TC, a0, r))
        obs[f, "low"] = (A1.xcop(C, a0, 100., mf=.8), A1.clash(TC, a0, 100., mf=.8)); obs[f, "stars"] = (A1.xcop(C, a0, 100., st=2.), A1.clash(TC, a0, 100., st=1.2))
    def score(f, kx, kc, key=100., ce=.2, sh=False):
        x, c = [np.array(z) for z in obs[f, key]]; x = x.copy(); c = c.copy(); x[0] = x[0] - kx; c[0] = c[0] - kc; a, b = T1.method(x, ce), T1.method(c, ce); J = T1.joint(a, b, sh); return J[0], T1.word(a, b, J[0]), a[0] / a[3], b[0] / b[3]
    ln = lambda q: math.log(max(float(q), 1e-3))
    if md == "MUTATE":
        o = [get(k, "canonical", 0, 1, "_nopush") for k in KD]; k = [ln(z["qt"][:, 1].mean()) for z in o]; z = score("canonical", *k); P("the run without a push graded as if it were a run with one: k_run %.2f and %.2f, C %.2f: %s; SHUT is refused: exit 1" % (k[0], k[1], z[0], z[1])); P(END); open(HERE + "/tcl3_MUTATE.out", "w").write("\n".join(LG) + "\n"); sys.exit(1 if z[1] != "SHUT" else 0)
    SD = [s for s in (1, 2, 3) if all(os.path.exists(RUNS + "/" + nm(k, f, t, s) + ".json") for k in KD for f in FT for t in TAU)]; V = [s for s in SD if s < 3]; P("seeds that vote %s, all read %s" % (V, SD)); OUT = {}
    for f in FT:
        P("\n%s\nreal clusters: k at 100 kpc X-COP %.2f, CLASH %.2f" % (f, obs[f, 100.][0][0].mean(), obs[f, 100.][1][0].mean())); g, hi = [], []
        for s in [s for s in (1, 2, 3) if all(os.path.exists(RUNS + "/" + nm(k, "canonical", 0, s, "_nopush") + ".json") for k in KD)]:
            o = [get(k, f, 0, s, "_nopush") for k in KD]; k = [ln(z["qt"][:, 1].mean()) for z in o]; z = score(f, *k)
            if s in V: g.append(z[0]); hi += k
            P("control, no push, seed %d: k_run %.2f / %.2f, C %.2f; by radius 50 to 1000 kpc X-COP like %s; CLASH like %s; M200 %.1e %.1e; body %.2f %.2f" % (s, k[0], k[1], z[0], *[" ".join("%+.2f" % ln(q) for q in x["qt"].mean(0)) for x in o], o[0]["M200"], o[1]["M200"], o[0]["body"], o[1]["body"]))
        ok = any(abs(x) < 3 for x in g) and all(x >= 1 for x in hi); P("control %s" % ("holds" if ok else "FAILS (wanted: C within 3 for one seed, all above the law by 1 or more in ln): NOT EVALUABLE"))
        for t in TAU:
            O = {k: [get(k, f, t, s) for s in V] for k in KD}; m = lambda fn: [max(ln(fn(o)) for o in O[k]) for k in KD]; q100 = lambda o: o["qt"][:, 1].mean(); K = m(q100); z = score(f, *K); rows = {}
            for r in (150., 200., 300.): rows["radius %g" % r] = score(f, *m(lambda o: o["qt"][:, RAD.index(r)].mean()), r)[:2]
            for lab, kw in (("masses 20 per cent lower", dict(key="low")), ("stars twice", dict(key="stars")), ("common error 0.3", dict(ce=.3)), ("one error for both", dict(sh=True))): rows[lab] = score(f, *K, **kw)[:2]
            n = lambda o: len(o["qt"]) // 2; rows["densest place as centre"] = score(f, *m(lambda o: np.nanmean(o["qd"])))[:2]; rows["last 1 Gyr"] = score(f, *m(lambda o: o["qt"][n(o):, 1].mean()))[:2]; rows["kindest single time, both kinds"] = score(f, *m(lambda o: o["qt"][:, 1].max()))[:2]; fr = [a for a, b in rows.items() if b[1] != z[1]]; fifty = score(f, *m(lambda o: o["qt"][:, 0].mean()), 50.)[:2]
            OUT[f + "|%g" % t] = dict(C=z[0], word=z[1], k=K, fragile=fr, rows={a: list(b) for a, b in rows.items()}, fifty=list(fifty)); P("tau %-4s k_run, kindest seed: %+.2f and %+.2f, C %.2f (X-COP %.1f, CLASH %.1f): %s%s" % ("%g" % t if t else "none", K[0], K[1], z[0], z[2], z[3], z[1], ", FRAGILE (" + "; ".join(fr) + ")" if fr else "")); P("      rows: " + "; ".join("%s %.1f" % (a, b[0]) for a, b in rows.items()) + "; printed only: 50 kpc %.1f %s" % fifty)
            for k in KD:
                for s, o in zip(V, O[k]): P("      %s like, seed %d: k_run 50 to 1000 kpc %s; single times at 100 kpc %.2f to %.2f times the law; densest place %+.2f, %.0f kpc off; M200 %.1e, body %.2f" % (k.upper(), s, " ".join("%+.2f" % ln(q) for q in o["qt"].mean(0)), o["qt"][:, 1].min(), o["qt"][:, 1].max(), ln(np.nanmean(o["qd"])), np.mean([w["dens"][0] for w in o["last"] if w["dens"]]), o["M200"], o["body"]))
        w = [OUT[f + "|%g" % t]["word"] for t in TAU]; lane = "NOT EVALUABLE" if not ok else "SHUT FOR LUMPY CLUSTERS TOO" if all(x == "SHUT" for x in w) else "LEFT OPEN at tau " + ", ".join("%g" % t if t else "none" for t, x in zip(TAU, w) if x != "SHUT"); fr = any(OUT[f + "|%g" % t]["fragile"] for t in TAU); OUT[f] = dict(word=lane, fragile=bool(fr)); P("LANE'S WORD %s: %s%s" % (f, lane, ", FRAGILE" if fr else ""))
        for t in (.5, 4.):
            p = [os.path.exists(RUNS + "/" + nm(k, f, t, 1) + ".json") for k in KD]
            if all(p): o = [get(k, f, t, 1) for k in KD]; k = [ln(x["qt"][:, 1].mean()) for x in o]; z = score(f, *k); P("   no vote, tau %g, seed 1: k_run %+.2f and %+.2f, C %.2f: %s" % (t, k[0], k[1], z[0], z[1]))
    for tag, lab in (("_fine", "(d) half the point mass, softening 7 kpc"), ("_soft20", "the page's softening, 20 kpc")):
        if os.path.exists(RUNS + "/" + nm("xcop", "canonical", 0, 1, tag) + ".json"): a, b = [ln(get("xcop", "canonical", 0, 1, x)["qt"][:, 1].mean()) for x in ("", tag)]; P("\n%s, X-COP like, canonical, no loss, seed 1: k_run %+.2f against %+.2f%s" % (lab, b, a, (": %s (line 0.20)" % ("PASS" if abs(a - b) < .2 else "FAIL")) if tag == "_fine" else "")); OUT[tag] = [a, b]
    json.dump(OUT, open(HERE + "/tcl3_grade.json", "w"), indent=0); P("\n" + END); open(HERE + "/tcl3_grade.out", "w").write("\n".join(LG) + "\n")
