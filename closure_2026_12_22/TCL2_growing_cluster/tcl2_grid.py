"""TCL2 runs and grade. FROZEN_CRITERIA.md (5b7a639488), sections 2 to 4.
  NPROC=8 nice -n 5 python3 -W ignore -B tcl2_grid.py run     -> _external_data/tcl2/runs/*.json (180 voting, 60 with y0 0.13, 36 without a push, 2 for the sabotage)
  python3 -W ignore -B tcl2_grid.py grade | MUTATE            -> tcl2_grade.out / .json, tcl2_MUTATE.out (exit 1)
kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing."""
import os, sys, json, math, time; sys.dont_write_bytecode = True
import numpy as np, tcl2_lib as T
from concurrent.futures import ProcessPoolExecutor
RUNS = T.BIG + "/runs"; os.makedirs(RUNS, exist_ok=True); FT = T.FT; TAU = (.5, 1., 2., 4., 0); JJ = (.05, .2, .35); EE = (.25, .4, .6); KD = ("xcop", "clash"); LG = []
END = "TCL2; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"
def P(s=""): print(s, flush=True); LG.append(s)
nm = lambda kind, f, tau, j, e, tag="": "%s_%s_t%g_j%g_e%g%s" % (kind, f, tau, j, e, tag)
def job(a):
    kind, f, tau, j, e, tag, kw = a; p = RUNS + "/" + nm(kind, f, tau, j, e, tag) + ".json"
    if os.path.exists(p): return p
    t = time.time(); o = T.run(kind, f, tau, j, e, **kw); o["sec"] = time.time() - t; json.dump(o, open(p + ".tmp", "w")); os.replace(p + ".tmp", p); return p
def jobs():
    v = [(k, f, t, j, e, "", {}) for e in (.4, .25, .6) for t in TAU for j in JJ for k in KD for f in FT]; y = [(k, f, t, j, .4, "_y13", dict(y0=.13)) for t in TAU for j in JJ for k in KD for f in FT]; c = [(k, f, 0, j, e, "_nopush", dict(push=0.)) for e in (.4, .25, .6) for j in JJ for k in KD for f in FT]
    s = [(k, "canonical", 0, .2, .4, "_sab", dict(D0=1e9)) for k in KD]; return c[:12] + v + c[12:] + s + y
def get(kind, f, tau, j, e, tag=""): return json.load(open(RUNS + "/" + nm(kind, f, tau, j, e, tag) + ".json"))
if __name__ == "__main__":
    md = sys.argv[1]
    if md == "run":
        J = jobs(); t0 = time.time(); assert "ALL PASS" in open(T.HERE + "/tcl2_check.out").read()
        with ProcessPoolExecutor(int(os.environ.get("NPROC", 6))) as ex:
            for i, p in enumerate(ex.map(job, J)):
                if (i + 1) % 20 == 0: print(i + 1, "of", len(J), "%.0f s" % (time.time() - t0), flush=True)
        print("grid ready"); sys.exit()
    sys.path.insert(0, T.HERE + "/../TCL1_threshold_clock_in_clusters"); import tcl1 as T1, tcl1_a1 as A1
    C, CN, TC = T1.O.load(), None, T1.O.clash(); R = (50., 150., 200., 300.); ri = {r: list(T.RAD).index(r) for r in (50., 100., 150., 200., 300., 500., 700., 1000.)}
    obs = {}
    for f in FT:
        a0 = T.A0[f]
        for r in (50., 100., 150., 200., 300.): obs[f, r] = (A1.xcop(C, a0, r), A1.clash(TC, a0, r))
        obs[f, "low"] = (A1.xcop(C, a0, 100., mf=.8), A1.clash(TC, a0, 100., mf=.8)); obs[f, "stars"] = (A1.xcop(C, a0, 100., st=2.), A1.clash(TC, a0, 100., st=1.2))
    def score(f, kx, kc, key=100., ce=.2, sh=False):
        x, c = [np.array(z) for z in obs[f, key]]; x = x.copy(); c = c.copy(); x[0] = x[0] - kx; c[0] = c[0] - kc; a, b = T1.method(x, ce), T1.method(c, ce); J = T1.joint(a, b, sh); return J[0], T1.word(a, b, J[0]), a[0] / a[3], b[0] / b[3], a[4], b[4]
    kr = lambda o, r=100.: math.log(max(o["q"][ri[r]], 1e-3))
    if md == "MUTATE":
        o = [get(k, "canonical", 0, .2, .4, "_sab") for k in KD]; z = score("canonical", kr(o[0]), kr(o[1])); P("the limit raised so that the push never starts: k_run %.2f and %.2f, C %.2f: %s; SHUT is refused: exit 1" % (kr(o[0]), kr(o[1]), z[0], z[1])); P(END); open(T.HERE + "/tcl2_MUTATE.out", "w").write("\n".join(LG) + "\n"); sys.exit(1 if z[1] != "SHUT" else 0)
    ALL = [get(*a[:5], a[5]) for a in jobs()]; P("runs %d, all finished: %s; ordinary mass that joined, share of the wanted: %.2f to %.2f with the push, %.2f to %.2f without" % (len(ALL), all(o["done"] for o in ALL), min(o["body"] for o in ALL if o["push"]), max(o["body"] for o in ALL if o["push"]), min(o["body"] for o in ALL if not o["push"]), max(o["body"] for o in ALL if not o["push"])))
    OUT = {}; ctl = {}
    for f in FT:
        P("\n%s\ncontrol, no push (ordinary halos), history 0.4: k_run at 100 kpc, X-COP and CLASH like, C" % f); g = []
        for j in JJ: x, c = [kr(get(k, f, 0, j, .4, "_nopush")) for k in KD]; z = score(f, x, c); g.append(z[0]); P("   j %.2f: %.2f %.2f (real %.2f %.2f)  C %.2f; radii 50 to 1000 kpc, X-COP like: %s" % (j, x, c, obs[f, 100.][0][0].mean(), obs[f, 100.][1][0].mean(), z[0], " ".join("%.2f" % math.log(q) for q in get("xcop", f, 0, j, .4, "_nopush")["q"])))
        ctl[f] = any(abs(x) < 3 for x in g); P("   control %s" % ("holds" if ctl[f] else "FAILS: NOT EVALUABLE"))
        for tau in TAU:
            best = None
            for e in EE:
                for j in JJ:
                    o = [get(k, f, tau, j, e) for k in KD]; z = score(f, kr(o[0]), kr(o[1]))
                    if best is None or z[0] < best[0][0]: best = (z, j, e, o)
            z, j, e, o = best; rows = {}
            for r in R: rows["radius %g" % r] = min((score(f, kr(get("xcop", f, tau, jj, ee), r), kr(get("clash", f, tau, jj, ee), r), r)[:2] for jj in JJ for ee in EE), key=lambda t: t[0])
            for lab, kw in (("masses 20 per cent lower", dict(key="low")), ("stars twice", dict(key="stars")), ("common error 0.3", dict(ce=.3)), ("one error for both", dict(sh=True))): rows[lab] = min((score(f, kr(get("xcop", f, tau, jj, ee)), kr(get("clash", f, tau, jj, ee)), **kw)[:2] for jj in JJ for ee in EE), key=lambda t: t[0])
            for lab, kw in (("0.001 for 0.003", dict(eta=.001)), ("twice the shells", dict(scale=4, step=.25))): p = [json.load(open(job((k, f, tau, j, e, "_" + lab.split()[0], kw)))) for k in KD]; rows[lab] = score(f, kr(p[0]), kr(p[1]))[:2]
            fr = [n for n, q in rows.items() if q[1] != z[1]]; mx = max(max(get(k, f, tau, jj, ee)["qmax"][1] for jj in JJ for ee in EE) for k in KD); thr = {k: math.exp(obs[f, 100.][i][0].mean() - 2 * T1.method(obs[f, 100.][i])[3]) for i, k in enumerate(KD)}; up = max(np.mean(np.array(get(k, f, tau, jj, ee)["q100"]) > thr[k]) for jj in JJ for ee in EE for k in KD)
            OUT[f + "|%g" % tau] = dict(C=z[0], word=z[1], xcop=z[2], clash=z[3], j=j, e=e, k=[kr(q) for q in o], fragile=fr, rows={n: list(q) for n, q in rows.items()}, qmax=mx, share_up=float(up))
            P("tau %-4s kindest j %.2f, history %.2f: k_run %+.2f and %+.2f, C %.2f (X-COP %.1f, CLASH %.1f): %s%s | largest K/K_law at any time in any run %.2f; most time spent within two errors of the real ones %.0f per cent" % (("%g" % tau) if tau else "none", j, e, kr(o[0]), kr(o[1]), z[0], z[2], z[3], z[1], ", FRAGILE (" + "; ".join(fr) + ")" if fr else "", mx, 100 * up)); P("      rows: " + "; ".join("%s %.1f" % (n, q[0]) for n, q in rows.items()))
        w = [OUT[f + "|%g" % t]["word"] for t in TAU]; lane = "NOT EVALUABLE" if not ctl[f] else "SHUT FOR EVERY LOSS TIME" if all(x == "SHUT" for x in w) else "LEFT OPEN at tau " + ", ".join(("%g" % t) if t else "none" for t, x in zip(TAU, w) if x != "SHUT"); fr = any(OUT[f + "|%g" % t]["fragile"] for t in TAU); OUT[f] = dict(word=lane, fragile=bool(fr)); P("LANE'S WORD %s: %s%s" % (f, lane, ", FRAGILE" if fr else ""))
        P("   k_run at 100 kpc, X-COP like / CLASH like, by loss time (rows: j 0.05, 0.2, 0.35 at histories 0.25, 0.4, 0.6)")
        for e in EE:
            for j in JJ: P("      history %.2f j %.2f: " % (e, j) + "  ".join("%s %+.2f/%+.2f" % (("%g" % t) if t else "none", *[kr(get(k, f, t, j, e)) for k in KD]) for t in TAU))
        P("   k_run by radius 50 to 1000 kpc at history 0.4, j 0.2, X-COP like: " + " | ".join("%s: %s" % (("%g" % t) if t else "none", " ".join("%+.2f" % math.log(max(q, 1e-3)) for q in get("xcop", f, t, .2, .4)["q"])) for t in TAU)); P("   no vote, y0 0.13, history 0.4: k_run at 100 kpc " + "  ".join("j %.2f: %s" % (j, " ".join("%+.2f/%+.2f" % tuple(kr(get(k, f, t, j, .4, "_y13")) for k in KD) for t in TAU)) for j in JJ))
    json.dump(OUT, open(T.HERE + "/tcl2_grade.json", "w"), indent=0); P("\n" + END); open(T.HERE + "/tcl2_grade.out", "w").write("\n".join(LG) + "\n")
