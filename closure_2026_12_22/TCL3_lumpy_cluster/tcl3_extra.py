"""TCL3, D10: runs without a vote on start 2, whose cores are made of fine points only. Asked for by the review (M1).
  python3 -W ignore -B tcl3_extra.py run | read      -> _external_data/tcl3/runs/*.json ; tcl3_extra.out
The finer run of known answer (d), made again on start 2 without a loss and with 2 Gyr; then the row tau 0.5 and 4 Gyr. Physics, start and reading are tcl3_lib.py's and tcl3_grid.py's, unchanged.
Also read here, nothing new run: how coarse each core is at the end; C of each start by itself; the controls read round the densest cold place. Adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, json, math, time; sys.dont_write_bytecode = True; import numpy as np; HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); md = sys.argv[1]; import tcl3_grid as Q; RUNS, KD, FT, RAD, A0, nm = Q.RUNS, Q.KD, Q.FT, Q.RAD, Q.A0, Q.nm; LG = []
def P(s=""): print(s, flush=True); LG.append(s)
def jobs(): return [("xcop", "canonical", 0, 2, "_fine", dict(eps=7.), dict(n=162)), ("xcop", "canonical", 2., 2, "_fine", dict(eps=7.), dict(n=162))] + [(k, f, t, 2, "", {}, {}) for t in (.5, 4.) for f in FT for k in KD]
if md == "run":
    import tcl3_lib as L; t0 = time.time()
    for k, f, t, s, tag, kw, st in jobs():
        p = RUNS + "/" + nm(k, f, t, s, tag) + ".json"
        if os.path.exists(p): continue
        S = L.lumpy(k, s, **st); print("%s: %d places" % (nm(k, f, t, s, tag), S[4]["places"]), flush=True); o = L.run(S, k, f, tau=t, log=lambda z: print(z, flush=True), **kw); np.savez_compressed(p[:-5] + "_end.npz", x=o["_x"].astype(np.float32), v=o["_v"].astype(np.float32), cold=o["_c"], m=o["_m"].astype(np.float32), body=np.r_[o["_b"][0], o["_b"][1], o["_b"][2]])
        o = {a: b for a, b in o.items() if a[0] != "_"}; o.update(seed=s, tag=tag, start={a: float(b) for a, b in S[4].items()}); json.dump(o, open(p + ".tmp", "w")); os.replace(p + ".tmp", p); print("  done: k_run at 100 kpc %+.2f, largest K/K_law %.2f, %.0f s (all %.0f s)" % (math.log(max(o["q"][1], 1e-3)), o["qmax"][1], o["wall"] if "wall" in o else 0, time.time() - t0), flush=True)
    print("extra runs ready"); sys.exit()
sys.path.insert(0, HERE + "/../TCL1_threshold_clock_in_clusters"); import tcl1 as T1, tcl1_a1 as A1
C, TC = T1.O.load(), T1.O.clash(); obs = {f: (A1.xcop(C, A0[f], 100.), A1.clash(TC, A0[f], 100.)) for f in FT}; ln = lambda q: math.log(max(float(q), 1e-3)); there = lambda *a: os.path.exists(RUNS + "/" + nm(*a) + ".json")
def score(f, kx, kc):
    x, c = [np.array(z) for z in obs[f]]; x = x.copy(); c = c.copy(); x[0] = x[0] - kx; c[0] = c[0] - kc; a, b = T1.method(x, .2), T1.method(c, .2); J = T1.joint(a, b, False); return J[0], T1.word(a, b, J[0]), a[0] / a[3], b[0] / b[3]
K = lambda k, f, t, s, tag="": ln(Q.get(k, f, t, s, tag)["qt"][:, 1].mean()); KDn = lambda k, f, t, s, tag="": ln(np.nanmean(Q.get(k, f, t, s, tag)["qd"]))
P("how coarse the cores are at the end: cold points inside 100 kpc of the body, and the share of their mass in points eight times heavier")
for tag, ts in (("", (0, 2.)), ("_nopush", (0,))):
    for t in ts:
        for f in (FT if not tag else FT[:1]):
            for k in KD:
                r = []
                for s in (1, 2):
                    z = np.load(RUNS + "/" + nm(k, f, t, s, tag) + "_end.npz"); c, m = z["cold"].astype(bool), z["m"]; h = c & (np.linalg.norm(z["x"] - z["body"][:3], axis=1) < 100); r.append("start %d: %d points, %.2f; body %.1f Mpc from the middle" % (s, h.sum(), m[h & (m > 2 * m[c].min())].sum() / m[h].sum(), np.linalg.norm(z["body"][:3]) / 1000))
                P("  %s like, %s, %s: %s" % (k.upper(), f, "control without a push" if tag else "loss %s" % ("2 Gyr" if t else "none"), "; ".join(r)))
P("\nC of each start by itself (SHUT from 5, and each way of weighing 3 or more)")
for f in FT:
    for t in (0, 2.):
        for s in (1, 2): z = score(f, K("xcop", f, t, s), K("clash", f, t, s)); P("  %s, loss %s, start %d: C %.1f (X-COP %.1f, CLASH %.1f) %s" % (f, "2 Gyr" if t else "none", s, z[0], z[2], z[3], z[1]))
P("\nthe controls round the densest cold place instead of the body (line of the page: 1)")
for f in FT: P("  %s: " % f + ", ".join("%s like start %d %+.2f" % (k.upper(), s, KDn(k, f, 0, s, "_nopush")) for k in KD for s in (1, 2)))
P("\nhow many times the law a cluster would have to hold for the word to stop being SHUT, both kinds alike")
for f in FT:
    q = [x for x in np.arange(0, 1.6, .005) if score(f, x, x)[1] == "SHUT"]; z = score(f, q[-1], q[-1]); P("  %s: %.2f times (C there %.1f, X-COP %.1f, CLASH %.1f)" % (f, math.exp(q[-1]), z[0], z[2], z[3]))
P("\nfiner points (half the mass, softening 7 kpc), X-COP like, canonical; k_run against the voting run; line of the page 0.20")
for s, t in ((1, 0), (2, 0), (2, 2.)):
    if there("xcop", "canonical", t, s, "_fine"): a, b = K("xcop", "canonical", t, s, "_fine"), K("xcop", "canonical", t, s); P("  start %d, loss %s: %+.2f against %+.2f: %s" % (s, "2 Gyr" if t else "none", a, b, "inside" if abs(a - b) < .2 else "OUTSIDE"))
    else: P("  start %d, loss %s: not run" % (s, "2 Gyr" if t else "none"))
P("\nother loss times, start 2, no vote")
for t in (.5, 4.):
    for f in FT:
        if there("xcop", f, t, 2) and there("clash", f, t, 2): a, b = K("xcop", f, t, 2), K("clash", f, t, 2); z = score(f, a, b); P("  %s, %g Gyr: k_run %+.2f and %+.2f, C %.1f %s" % (f, t, a, b, z[0], z[1]))
        else: P("  %s, %g Gyr: not run" % (f, t))
P("\nTCL3 D10; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"); open(HERE + "/tcl3_extra.out", "w").write("\n".join(LG) + "\n")
