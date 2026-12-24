"""DHC2B, the vote (FROZEN_CRITERIA.md).   python3 -B dhc2b.py check     run N     gal N     grade   -> dhc2b_check.out, dhc2b_grade.out / .json
Runs lie in _external_data/dhc2b. All grades are GWP14B's own functions. Information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import json, re, time, ctypes as C; from multiprocessing import Pool; from multiprocessing.pool import ThreadPool
from dhc2b_lib import *; import numpy as np
LG = []; P_ = lambda s="": (print(s, flush=True), LG.append(s))
def job(a):
    t = time.time()
    if a[0] == "c": GD.one(a[1:])
    else: GP.one(a[1:])
    return a, time.time() - t
def box(hold, seed=1, trials=4000, n=2000):
    """odds K x density x 200 km/s x time = 0.01 for all the charge; half at rest; speeds in km/s"""
    o = np.zeros(2); d = [C.c_double(x) for x in (1000., 450., hold, 300. ** 2, 1., 1., 100., .01)]; M.lib.box(n, n // 2, *d, trials, C.c_double(seed), M.ptr(o)); return o
def groups(v, f): return [[GP.miss(v, st, f, e)[0] for st in (1, 2)] for e in (.4, .25)]
def agree(g): return min(g) <= .1 and max(g) >= -.1            # groups.py's own line
def grade(v, f, gr=True, full=False):
    c = SC.hist(v, f); w = SC.word14(v, f, c) if full else SC.word({e: c[e] for e in E3}); g = groups(v, f) if gr else None; ok = not gr or all(agree(x) for x in g)
    return w, c, g, "NOTHING LOST" if w == "FITS" and ok else "COSTS " + " AND ".join(["THE CLUSTERS (%s)" % w] * (w != "FITS") + ["THE GROUPS"] * (not ok))
def galaxies(big, tag):
    R = {}
    for s in open(f"{big}/gal_{tag}.txt"):
        t, f, m, i, o = s.rstrip("\n").split("|"); R.setdefault((f, float(m)), {})[int(i)] = dict(re.findall(r"(\S+?)=(\S+)", o))
    return R
if __name__ == "__main__":
    md = sys.argv[1]; os.nice(10)
    if md == "check":
        bad = 0
        def ok(c, s): global bad; bad += not c; P_(("PASS " if c else "FAIL ") + s)
        a = np.load(name("CLASH", "alt", .25, "vote")); b = M.cluster("CLASH", "alt", .25, **M.SETTING); x = np.abs(a["K"] / b[0] - 1).max(); ok(x < 1e-9, f"(1) clause off, GWP14B's CLASH-like cluster, alt, 0.25: largest difference {x:.1e} of the pull (1e-9 allowed)")
        t, Mt = GP.body(1)[:2]; a = np.load(gname("vote", 1, "canonical", .4)); b = M.cluster("XCOP", "canonical", .4, table=t, Mt=Mt, Rb0=2000., R=GP.GRID, z=.02, **M.SETTING); x = np.abs(a["K"] / b[0] - 1).max(); ok(x < 1e-9, f"    group 1, canonical, 0.4: {x:.1e}")
        old = galaxies(OLD, "vote")["canonical", 3e11][7]["lm"]; new = re.search(r" lm=(\S+)", subprocess.run([GAL, "mb=3e11", "n=16000"] + GN.SET["canonical"].split() + GN.H[7].split(), capture_output=True, text=True).stdout)[1]; x = max(abs(float(p) - float(q)) for p, q in zip(old.split(","), new.split(","))); ok(x < 1e-8, f"    galaxy of 3e11 Msun, canonical, history 7: {x:.1e} dex (1e-8 allowed)")
        n_, o_, s_ = box(1 / 6), box(0.), box(-1 / 6); t = .01 * .5
        two = lambda q: q[0] == 0 and abs(q[1] / t - 1) < .03
        ok(n_[0] == 0, f"(2) half at rest, struck at 1000 km/s, w_b 450, with the clause: share of the charge at rest that broke {n_[0]:.6f} (0 needed)"); ok(abs(n_[1] / t - 1) < .03, f"    moving half: {n_[1]:.5f}, by K x density x 200 km/s x time {t:.5f} (within 3 per cent)"); ok(abs(o_[0] / o_[1] - 1) < .03, f"    without the clause as much breaks at rest as moving: {o_[0]:.5f} against {o_[1]:.5f}")
        ok(not two(s_), f"(3) sabotage, clause turned round: at rest {s_[0]:.5f}, moving {s_[1]:.5f}: refused by (2)")
        for f in FO: w = grade("nobreak", f, gr=False); ok(w[3] != "NOTHING LOST", f"    sabotage, {f}, nothing ever breaks: {w[3]}")
        P_("ALL PASS" if not bad else "%d FAILED" % bad); P_(END); open(HERE + "/dhc2b_check.out", "w").write("\n".join(LG) + "\n"); sys.exit(int(bad > 0))
    known = "ALL PASS" in open(HERE + "/dhc2b_check.out").read()
    if md == "run":
        assert known; J = [("c", k, f, e, v) for v, E in (("h6", EE), ("h3", E3), ("h6s2", E3), ("h6s3", E3), ("h2", E3), ("h1", E3)) for e in E for f in FO for k in KD]; J[28:28] = [("g", v, st, f, e) for v in ("h6", "h3", "h6s2", "h6s3") for e in (.4, .25) for f in FO for st in (1, 2)]; t = time.time()
        with Pool(int(sys.argv[2])) as p:
            for i, (a, s) in enumerate(p.imap(job, J, 1)): print(f"{i + 1} of {len(J)}, {time.time() - t:.0f} s | {a} {s:.0f} s", flush=True)
        print("done"); sys.exit()
    if md == "gal":
        assert known; J = [(f, m, i) for m in ("3e11", "1e11") for f in FO for i in range(12)]; fn = BIG + "/gal_h6.txt"
        def g1(j): f, m, i = j; return "|".join(["h6", f, m, str(i), subprocess.run([GAL, "mb=" + m, "n=%d" % GN.NS[m]] + GN.SET[f].split() + GN.H[i].split() + ["hold=%.12g" % (1 / 6)], capture_output=True, text=True).stdout.strip() or "STOP"])
        with ThreadPool(int(sys.argv[2])) as p, open(fn, "w") as o:
            for s in p.imap(g1, J): o.write(s + "\n"); o.flush()
        print("done"); sys.exit()
    OUT = {}; F = lambda v: " ".join("%+.2f" % x for x in v); C3 = lambda c, i: " ".join("%+.2f" % c[e][i][0] for e in E3)
    for f in FO:
        P_(f"\n{f}"); G = {}
        for v, lab in (("vote", "GWP14B, any calm charge breaks"), ("h6", "settled charge does not"), ("h3", "  (a) settled = below a third"), ("seed2", "  GWP14B, seed 2"), ("h6s2", "  (c) seed 2"), ("seed3", "  GWP14B, seed 3"), ("h6s3", "  (c) seed 3")):
            w, c, g, s = G[v] = grade(v, f); P_(f"  {lab:32s} clusters {w}: in errors at 100 kpc | 300 kpc, histories 0.4 0.25 0.6: {C3(c, 0)} | {C3(c, 1)}; groups, gas alone and doubled, 0.4: {F(g[0])}, 0.25: {F(g[1])} -> {s}")
        fu, fo = grade("h6", f, full=True), grade("vote", f, full=True); P_(f"  (b) GWP14's full grade, seven histories: {fu[0]} (without the clause: {fo[0]})")
        w = G["h6"][3]; rows = {"settled = below a third": (G["h3"][3], None), "seven histories": (fu[3], fo[3]), "seed 2": (G["h6s2"][3], G["seed2"][3]), "seed 3": (G["h6s3"][3], G["seed3"][3])}; bad = {k: q for k, q in rows.items() if q[0] != w}
        for v, lab in (("h2", "half"), ("h1", "the whole")): x = grade(v, f, gr=False); P_(f"  beside: settled = below {lab} of the round speed: clusters {x[0]}: {C3(x[1], 0)} | {C3(x[1], 1)}")
        q = lambda v, k, e: (lambda z: (z["K"] / M.Klaw(z["b"])).mean(0))(np.load(name(k, f, e, v)))
        for v, lab in (("h6", "a sixth"), ("h3", "a third"), ("h2", "half"), ("h1", "the whole")): P_(f"  cold pull over the law's against GWP14B's run, dex, 50 100 150 200 300 500 700 1000 kpc, settled below {lab}: " + "; ".join(f"{k} {e} {F(np.log10(q(v, k, e) / q('vote', k, e)))}" for k in KD for e in (EE if v == "h6" else E3)))
        P_("  seed against seed without the clause, 2 over 1: " + "; ".join(f"{k} {e} {F(np.log10(q('seed2', k, e) / q('vote', k, e)))}" for k in KD for e in E3))
        for m in (1e11, 3e11):
            try: a, b = galaxies(OLD, "vote")[f, m], galaxies(BIG, "h6")[f, m]; P_(f"  galaxies of {m:.0e} Msun on the law: {sum(d['OK'] == '1' for d in b.values())} of {len(b)} (without the clause {sum(d['OK'] == '1' for d in a.values())}); worst miss by history {F(float(b[i]['worst']) for i in sorted(b))}")
            except (OSError, KeyError) as x: P_(f"  galaxies of {m:.0e} Msun: not run")
        word = w if known else "NOT EVALUABLE"; OUT[f] = dict(word=word, fragile={k: q for k, q in bad.items()}); P_(f"  WORD {f}: {word}" + (", FRAGILE: " + "; ".join(f"{k} gives {q[0]}" + (f" (without the clause {q[1]})" if q[1] else "") for k, q in bad.items()) if bad else ", every row agrees"))
    P_("\n" + END); open(HERE + "/dhc2b_grade.out", "w").write("\n".join(LG) + "\n"); json.dump(OUT, open(HERE + "/dhc2b_grade.json", "w"), indent=1)
