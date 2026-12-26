"""HOD3B, the vote (FROZEN_CRITERIA.md).   python3 -B hod3b.py check     run N     grade   -> hod3b_check.out, hod3b_grade.out / .json
Runs lie in _external_data/hod3b. Grades are GWP14B's and DHC2B's. Information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import json, time, shutil, ctypes as C; from multiprocessing import Pool
from hod3b_lib import *; import numpy as np; from math import erfc, sqrt, exp, pi
F_ = "alt"; LG = []; P_ = lambda s="": (print(s, flush=True), LG.append(s)); VK2 = M.VK ** 2
def path(a): return name(a[1], a[2], a[3], a[4]) if a[0] == "c" else gname(*a[1:])
def job(a):
    t = time.time(); p = path(a); i = 4 if a[0] == "c" else 1; tag = ""
    if a[i][2] == "O" and not os.path.exists(p):   # no meeting at w_b or more below the floor at LETTER: the same run, to the last draw
        q = path(a[:i] + (a[i][:2] + "L" + a[i][3:],) + a[i + 1:])
        if os.path.exists(q) and np.load(q)["led"][10] == 0: shutil.copyfile(q, p + ".tmp"); os.replace(p + ".tmp", p); tag = " same run"
    (GD.one if a[0] == "c" else GP.one)(a[1:]); return a, time.time() - t, tag
def fbox(s=200., fi=1., wb=1e30, lam=0., sm=0., fcon=0., yh=0., letter=1, odds=.01, trials=3000, n=2000, seed=1):
    o = np.zeros(6); d = C.c_double; M.lib.fbox(n, d(s), d(fi), d(wb), d(lam), d(sm), d(fcon), d(yh), letter, d(odds), trials, d(seed), M.ptr(o)); return o
textbook = lambda x: erfc(sqrt(x / 2)) + sqrt(2 * x / pi) * exp(-x / 2) * (1 + x / 3)
def groups(v): return [[GP.miss(v, st, F_, e)[0] for st in (1, 2)] for e in (.4, .25)]
agree = lambda g: min(g) <= .1 and max(g) >= -.1
def grade(v, gr=True):
    c = SC.hist(v, F_); w = SC.word({e: c[e] for e in E3}); g = groups(v) if gr else None; bad = [] if not gr else [f"history {e}: " + " ".join("%+.3f" % x for x in q) for e, q in zip((.4, .25), g) if not agree(q)]
    miss = [f"{e} {n} {x:+.2f}" for e in E3 for n, x in (("100 kpc", c[e][0][0]), ("X-COP alone, 100 kpc", c[e][0][1]), ("CLASH alone, 100 kpc", c[e][0][2]), ("300 kpc", c[e][1][0])) if abs(x) >= 3]
    return "KEEPS THEM" if w == "FITS" and not bad else "COSTS " + " AND ".join(["THE CLUSTERS"] * (w != "FITS") + ["THE GROUPS"] * bool(bad)), c, g, miss, bad, w
if __name__ == "__main__":
    md = sys.argv[1]; os.nice(8)
    if md == "check":
        bad = 0
        def ok(c, s): global bad; bad += not c; P_(("PASS " if c else "FAIL ") + s)
        a = np.load(name("CLASH", F_, .25, "vote")); b = M.cluster("CLASH", F_, .25, **M.SETTING); x = np.abs(a["K"] / b[0] - 1).max(); ok(x < 1e-9, f"(1) floor 0, GWP14B's CLASH-like cluster, alt, 0.25: largest difference {x:.1e} of the pull (1e-9 allowed)")
        t, Mt = GP.body(1)[:2]; g = lambda **k: M.cluster("XCOP", F_, .4, table=t, Mt=Mt, Rb0=2000., R=GP.GRID, z=.02, **{**M.SETTING, **k})[0]
        a = np.load(gname("vote", 1, F_, .4))["K"]; x = np.abs(a / g() - 1).max(); ok(x < 1e-9, f"    group 1, alt, 0.4: {x:.1e}")
        a = np.load(gname("h6", 1, F_, .4))["K"]; x = np.abs(a / g(hold=1 / 6) - 1).max(); ok(x < 1e-9, f"    group 1, alt, 0.4, settled charge does not break, DHC2B's run: {x:.1e}")
        o0 = fbox(); s = 200.; y = 160000.
        for lab, kw, wc in [(f"w_c^2 = {l} y", dict(lam=l), sqrt(l * y)) for l in (.1, .2, .5, 1., 2.)] + [("w_c = 2 y / 900", dict(sm=2 / 900.), 2 * y / 900)]:
            o = fbox(yh=y, seed=2, **kw); r, th = o[1] / o0[1], textbook(wc ** 2 / 2 / s ** 2); ok(abs(r / th - 1) < .03, f"(2) gas, spread 200 km/s, depth (400 km/s)^2, {lab} ({wc:.0f} km/s): warmth over that without a floor {r:.4f}, textbook {th:.4f} (3 per cent); passes {o[4]:.0f}, touches {o[0]:.0f}")
        z = fbox(wb=450.); l = fbox(wb=450., sm=1., yh=1e5, letter=1); o = fbox(wb=450., sm=1., yh=1e5, letter=0, seed=2)
        ok(l[2] == 0 and l[0] == 0 and l[4] > 0, f"    w_b 450, floor far above all speeds, LETTER: breakings {l[2]:.0f}, touches {l[0]:.0f}, passes {l[4]:.0f}"); ok(abs(o[2] / z[2] - 1) < .03 and o[0] == 0, f"    SLOW ONLY: breakings {o[2]:.0f}, without a floor {z[2]:.0f} (3 per cent), touches {o[0]:.0f}, below the floor at w_b or more {o[5]:.0f}")
        z = fbox(wb=450., fi=.5); l = fbox(wb=450., fi=.5, sm=1., yh=1e5, seed=2); ok(abs(l[3] / z[3] - 1) < .03 and l[2] == 0, f"    half of the charge free, LETTER: free breaks calm {l[3]:.0f} times, without a floor {z[3]:.0f} (3 per cent); calm on calm {l[2]:.0f}")
        a = g(fcon=1e7); b = g(k=0.); x = np.abs(np.log10(a / b)).max(); ok(x < .01, f"(3) constant floor above every speed, LETTER, group 1, 0.4: from the run in which nothing meets {x:.1e} dex (0.01 allowed)")
        n = 4000; u = (np.arange(n) + .5) / n; r = 900 * u ** .8; m = np.full(n, 60. / n); f = np.ones(n); yy = np.zeros(n); D0 = .08 / 1.08; d = C.c_double; M.lib.depth(n, d(M.G), d(M.A0[F_]), d(D0), d(.003), M.ptr(r), M.ptr(m), M.ptr(f), M.ptr(yy))
        E = np.concatenate([[0], np.geomspace(1e-7, 1e5, 400001)]); Dn = np.maximum(D0, E / (1 + E)) + .003 * E; q = np.geomspace(r[0], 60000., 2000001); Dq = M.G * np.interp(q, r, 60 * u) / (M.A0[F_] * q * q); Eq = np.where(Dq > D0, np.interp(Dq, Dn, E), 0.); I = np.concatenate([[0], np.cumsum(.5 * (Eq[1:] + Eq[:-1]) * np.diff(q))]); I = (I[-1] - I) * M.A0[F_] / VK2
        R_ = np.array([50., 100., 200., 400., 800.]); i = np.searchsorted(r, R_); w = yy[i] / VK2; h = np.interp(r[i], q, I); ok(np.abs(w / h - 1).max() < .01, "(4) depth of the push in a ball of 6e13 Msun at 50 100 200 400 800 kpc, km/s: program " + " ".join("%.1f" % sqrt(x) for x in w) + ", integral done apart " + " ".join("%.1f" % sqrt(x) for x in h) + f"; largest gap of y {np.abs(w / h - 1).max():.4f} (0.01 allowed)")
        w = grade("nobreak", gr=False); ok(w[0] != "KEEPS THEM", f"(5) sabotage, nothing ever breaks: {w[0]} ({w[5]})")
        P_("ALL PASS" if not bad else "%d FAILED" % bad); P_(END); open(HERE + "/hod3b_check.out", "w").write("\n".join(LG) + "\n"); sys.exit(int(bad > 0))
    known = "ALL PASS" in open(HERE + "/hod3b_check.out").read()
    if md == "run":
        assert known; J = []
        for w in ("s1", "h6", "s2", "s3"):
            for r in READ: J += [("c", k, F_, e, f"{v}{r}_{w}") for v in VAL for e in E3 for k in KD] + [("g", f"{v}{r}_{w}", st, F_, e) for v in VAL for e in (.4, .25) for st in (1, 2)]
        t = time.time()
        with Pool(int(sys.argv[2])) as p:
            for i, (a, s, g) in enumerate(p.imap(job, J, 1)): print(f"{i + 1} of {len(J)}, {time.time() - t:.0f} s | {a} {s:.0f} s{g}", flush=True)
        print("done"); sys.exit()
    OUT = {}; P2 = lambda c, i: " ".join("%+.2f" % c[e][i][0] for e in E3)
    def line(lab, G):
        c2 = " ".join("%+.2f" % SC.CC(lab_v[0], F_, e, 200.)[0] for e in E3)
        P_(f"  {lab:32s} 100 kpc {P2(G[1], 0)} | 200 kpc {c2} | 300 kpc {P2(G[1], 1)} | groups 0.4 {G[2][0][0]:+.3f} {G[2][0][1]:+.3f}, 0.25 {G[2][1][0]:+.3f} {G[2][1][1]:+.3f} -> {G[0]}" + (f" [clusters: {G[5]}; past 3 errors: {'; '.join(G[3])}]" if G[5] != "FITS" else "") + (f" [groups: {'; '.join(G[4])}]" if G[4] else ""))
    lab_v = [None]
    P_("alt. Clusters: (measured minus run) in errors, histories 0.4 0.25 0.6; plus too light, minus too heavy; 200 kpc has no vote. Groups: log10(measured / model), gas alone and doubled; line: one at -0.100 or above, one at +0.100 or below")
    LAB = dict(s1="", s2="seed 2", s3="seed 3", h6="settled charge does not break"); B0 = {w: grade(BASE[w]) for w in ROW}; P_("without the floor (stored runs)")
    for w in ROW: lab_v[0] = BASE[w]; line(LAB[w] or "seed 1, the vote", B0[w])
    for v in VAL:
        for r in READ:
            P_(f"\n{LABEL[v]}, {READ[r]}"); G = {w: grade(f"{v}{r}_{w}") for w in ROW}
            for w in ROW: lab_v[0] = f"{v}{r}_{w}"; line(LAB[w] or "seed 1, the vote", G[w])
            bad = {LAB[w]: (G[w][0], B0[w][0]) for w in ROW if w != "s1" and G[w][0] != G["s1"][0]}; word = G["s1"][0] if known else "NOT EVALUABLE"
            for k, e, p in [(k, e, name(k, F_, e, f"{v}{r}_s1")) for e in E3 for k in KD] + [(f"group {st}", e, gname(f"{v}{r}_s1", st, F_, e)) for e in (.4, .25) for st in (1, 2)]:
                d = np.load(p); l = d["led"]; b = np.load(name(k, F_, e, "vote") if k in KD else gname("vote", int(k[-1]), F_, e)); dx = np.log10(d["K"].mean(0) / b["K"].mean(0)); ii = [0, 1, 3, 4, 5, 7] if k in KD else [int(np.argmin(abs(GP.GRID - z))) for z in (100, 200, 300, 500, 1000)]
                P_(f"      {k:7s} {e}: meetings of two calm parts {l[12]:.0f}, of them at w_b or more {l[13]:.0f}, below the floor there {l[10]:.0f}; passes {l[8]:.0f}, mean depth at a pass ({sqrt(l[11] / VK2):.0f} km/s)^2; touches {l[2]:.0f} (without floor {b['led'][2]:.0f}), breakings {l[3]:.0f} ({b['led'][3]:.0f}); free inside 300 kpc {1 - d['eng'][-1][5]:.3f} ({1 - b['eng'][-1][5]:.3f}); pull against no floor, dex, " + ("50 100 200 300 500 1000" if k in KD else "100 200 300 500 1000") + " kpc " + " ".join("%+.3f" % dx[q] for q in ii))
            one = all(np.load(path(a))["led"][10] == 0 for a in [("c", k, F_, e, f"{v}L_s1") for e in E3 for k in KD] + [("g", f"{v}L_s1", st, F_, e) for e in (.4, .25) for st in (1, 2)])
            OUT[f"{LABEL[v]}, {READ[r]}"] = dict(word=word, fragile=bad, one_run=bool(one))
            P_(f"  WORD {LABEL[v]}, {READ[r]}: {word}" + (", FRAGILE: " + "; ".join(f"{k} gives {a} (without the floor {b})" for k, (a, b) in bad.items()) if bad else ", every row agrees") + ("; the two readings are one run" if one else ""))
    P_("\n" + END); open(HERE + "/hod3b_grade.out", "w").write("\n".join(LG) + "\n"); json.dump(OUT, open(HERE + "/hod3b_grade.json", "w"), indent=1)
