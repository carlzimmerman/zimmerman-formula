"""UNL3: HEQ5's twelve growth histories in GWP1's program for galaxies, with the candidate's push, the touches' loss in the mean and the clause
(FROZEN_CRITERIA.md). Starts, bodies and histories come from heq4_lib unchanged; the C core is GWP1's, included as it stands.

    python3 -B unl3.py task FT:BODY:ROW:I ...     one run, restartable, a file each in _external_data/unl3
        BODY  D (1.4e9 Msun, half inside 4.5 kpc)   C (the same, 2 kpc)   W (the same, 6 kpc)   H10, H11 (GWP1's 1e10 and 1e11)   K (GWP1's 1e9)
        ROW   main (touches, clause)   tau2 (one loss time of 2 Gyr, clause)   x2 (main with twice the shells)   nocl (touches at every place)
              dec (GWP1's own setting)   decoff (the same, switch off)   decjig (the same as dec, one starting radius moved by 1e-12)
              hi (threshold 1e6, touches, clause)   hinoloss (threshold 1e6, no loss)
    python3 -B unl3.py list                       every run of the page, the known answers first
    python3 -B unl3.py ka3                        known answer 3 (no run)
    python3 -B unl3.py grade                      -> unl3_by_addendum_2.out, unl3_by_addendum_2.json, unl3_SAB_ten_times_the_mass.out
                                                  (addendum 2: each footing judged by its own known answers 1 and 2 and the common 3 and 4; a footing that is not
                                                  evaluable has its numbers printed with no word. The driver's own grade of 1 January, one flag for both, is unl3.out, kept.)
"""
import os, sys, json, math, time, ctypes as C, subprocess
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(os.path.dirname(HERE)); GW = ROOT + "/closure_2026_12_22/GWP1_push_that_gives_way"
sys.path.insert(0, ROOT + "/closure_2026_12_22/HEQ4_threshold_halo_forms")
import numpy as np, heq4_lib as Q
W = ROOT + "/_external_data/" + os.environ.get("UNL3_WORK", "unl3"); os.makedirs(W, exist_ok=True); OUT = HERE if W.endswith("/unl3") else W
FTS = ("alt", "canonical"); BETA = 500 * 1.98892e33 / (Q.KPC * 100) ** 2 * 200; RATE = 0.075 * BETA      # kpc^2 (km/s) / Msun: 500 cm^2/g times 200 km/s
BODY = dict(D=(1.4e9, 4.5), C=(1.4e9, 2.), W=(1.4e9, 6.), H10=(1e10, 4.), H11=(1e11, 8.), K=(1e9, 2.))
ROW = dict(main=dict(rate=RATE, form=2), tau2=dict(tau=2., form=2), x2=dict(rate=RATE, form=2, n1=960, n2=240), nocl=dict(rate=RATE, form=1),
           dec=dict(tau=2., form=2, sc=150.), decoff=dict(tau=2., form=2), decjig=dict(tau=2., form=2, sc=150., jig=1e-12), hi=dict(rate=RATE, form=2, D0=1e6), hinoloss=dict(tau=1e30, form=1, D0=1e6))   # addendum 1: threshold 1e6, and the program's own scatter
MEAS = dict(alt=(-.352, -.510, -.187), canonical=(-.314, -.472, -.149)); R8 = 8.2

def lib():
    so = W + "/unl3.dylib"; src = HERE + "/unl3_galaxy.c"
    if not os.path.exists(so) or os.path.getmtime(so) < max(os.path.getmtime(src), os.path.getmtime(GW + "/gwp_heq4.c")):
        subprocess.check_call(["clang", "-O3", "-I", GW, "-shared", "-fPIC", "-o", so + str(os.getpid()), src, "-lm"]); os.replace(so + str(os.getpid()), so)
    return C.CDLL(so)
class Par(C.Structure):
    _fields_ = Q.Par._fields_ + [(k, C.c_double) for k in ("Ec", "sc", "form")]
Q.Par = Par; V, VI, F, PP = Q.V, Q.VI, Q.F, C.POINTER(Par)

def galaxy(foot, M, rh, i, tau=1e30, rate=0., form=2, sc=1e30, D0=None, n1=480, n2=120, y0=.08, j=.35, each=6, jig=0.):
    """GWP1's galaxy(), with the body's half-mass radius and the loss as arguments. Returns the read radii, the let-go radius, the samples of the last 1 Gyr, the run"""
    GA = lib(); GA.slow.argtypes, GA.slow.restype = [PP, F, F] + [V] * 3 + [VI] + [V] * 4 + [F] * 3 + [V] * 2 + [F], C.c_long
    Q.RH[M] = rh; kw = dict(D0=D0) if D0 is not None else {}
    s, t = Q.grown(foot, M, "HUBBLE", Q.REAL[i], n1=n1, n2=n2, streams=True, j=j, y0=y0, each=each, **kw); s.p.Ec, s.p.sc, s.p.form = 1e30, sc, form; s.met, s.gone = np.zeros(len(s.R)), np.zeros(1)
    if jig: s.R[len(s.R) // 2] *= 1 + jig      # one starting radius moved, to measure the program's own scatter
    def go(ta, tb):
        s.steps += GA.slow(C.byref(s.p), ta, tb, s.R, s.v, s.m, s.reg, s.TD, s.Tw, s.E, s.L2, s.j, tau / Q.TU, .05, s.met, s.gone, rate); assert np.isfinite(s.R).all()
    s.go = go; rr, R, S, tr = Q.follow(s, t, M, foot, y0, 1.); return rr, R, S, s

def fn(name): return "%s/%s.json" % (W, name.replace(":", "_"))
def run(name):
    if os.path.exists(fn(name)): print("there", name); return
    t0 = time.time(); ft, body, row, i = name.split(":"); M, rh = BODY[body]; rr, R, S, s = galaxy(ft, M, rh, int(i), **ROW[row])
    g = S[:, 3].mean(0); a0 = Q.A0[ft]; lawg = a0 * Q.law(Q.gb(M, rr) / a0)
    o = dict(name=name, M=M, rh=rh, hist=list(map(float, np.ravel(Q.REAL[int(i)][:2]))) + list(Q.REAL[int(i)][2]), R=float(R), rr=rr.tolist(), d=np.log10(g / lawg).tolist(), g=g.tolist(), law=lawg.tolist(), gb=Q.gb(M, rr).tolist(),
             E=S[:, 0].mean(0).tolist(), on=(S[:, 0] > 0).mean(0).tolist(), cold=(Q.G * S[:, 4].mean(0) / rr ** 2 / a0).tolist(), D0=float(s.D0), lost=float(s.gone[0]), steps=int(s.steps), sec=time.time() - t0)
    json.dump(o, open(fn(name) + ".tmp", "w")); os.replace(fn(name) + ".tmp", fn(name)); print("done", name, "%.0f s" % o["sec"], flush=True)

def tasks():
    t = ["%s:K:%s:3" % (ft, r) for ft in FTS for r in ("dec", "decoff", "decjig")] + ["alt:D:hi:3", "alt:D:hinoloss:3"]
    for body, row in (("D", "main"), ("H10", "main"), ("H11", "main"), ("D", "tau2"), ("W", "main"), ("C", "main"), ("D", "nocl"), ("D", "x2")):
        t += ["%s:%s:%s:%d" % (ft, body, row, i) for ft in FTS for i in range(12)]
    return t

def ka3():
    """a ball of even density, sheets of equal mass: the density the loss reads against the true one, between 0.25 and 0.8 of the ball's radius, 20,000 sheets"""
    GA = lib(); n = 20000; Rb = 50.; rho0 = 5e5; q = (np.arange(n) + .5) / n; R = Rb * q ** (1 / 3.); m = np.full(n, 4 * math.pi / 3 * Rb ** 3 * rho0 / n); out = np.zeros(n)
    GA.unl3_dens.argtypes = [C.c_int, V, V, F, V]; GA.unl3_dens(n, np.ascontiguousarray(R), m, .05, out); k = (R > .25 * Rb) & (R < .8 * Rb); w = float(np.abs(out[k] / rho0 - 1).max())
    return w, Q.TU / (RATE * rho0), BETA * rho0 / Q.TU

# ---------------------------------------------------------------- the grade
def at(o, r, key="d"): return float(np.interp(r, o["rr"], o[key]))
def on_law(o, d=None, line=.10):
    rr, R = np.array(o["rr"]), o["R"]; d = np.array(o["d"]) if d is None else d; k = rr <= R / 2 * 1.001; k[-1] = True; return bool((np.abs(d[k]) <= line).all())
def lit_to(o):
    """the largest read radius at which the push was on through the last 1 Gyr more than half the time; 0 if none"""
    k = np.array(o["on"]) > .5; return float(np.array(o["rr"])[k].max()) if k.any() else 0.
def kind(o): return "on the law" if on_law(o) else "unlit" if lit_to(o) == 0 else "lit inside only" if abs(at(o, 2.)) <= .10 else "off the law"
def word_of(P, ft):
    mid, lo, hi = MEAS[ft]; P = np.array(P); ins = (P >= lo) & (P <= hi)
    if ins.any(): return "SOME HISTORIES END WHERE THE GALAXIES ARE"
    if (P < lo).any(): return "TOO FAR BELOW"
    return "BELOW THE LAW, BUT NOT AS FAR" if (P < -.10).any() else "ALL ON THE LAW"
def by_a_hair(P, ft):
    mid, lo, hi = MEAS[ft]; P = np.array(P); ins = (P >= lo) & (P <= hi); deep = (P >= lo + .03) & (P <= hi - .03); return bool(ins.any() and not deep.any())

def grade():
    L = []; SAB = []
    def P(*a, to=L):
        s = " ".join(str(x) for x in a); print(s, flush=True); to.append(s)
    miss = [t for t in tasks() if not os.path.exists(fn(t))]
    if miss: P("NOT COMPLETE: %d of %d runs are missing: %s" % (len(miss), len(tasks()), ", ".join(miss[:12]))); open(OUT + "/unl3_by_addendum_2.out", "w").write("\n".join(L) + "\n"); return
    G = {t: json.load(open(fn(t))) for t in tasks()}; ok = True; okf = {}; out = {}; letter = False; SC = {}
    P("UNL3: HEQ5's twelve growth histories with the candidate's push, the touches' loss in the mean and the clause. P8 is log10 of the pull at 8.2 kpc over the law's, last 1 Gyr."); P(); P("Known answers:")
    for ft in FTS:
        old = json.load(open(ROOT + "/_external_data/gwp1/gal/%s_1e+09_03_B150_t2_L2_j0.35.json" % ft)); a, b = G[ft + ":K:dec:3"], G[ft + ":K:decoff:3"]
        same = np.allclose(a["rr"], old["rr"], rtol=1e-9); w1 = float(np.abs(np.array(a["d"]) - np.array(old["d"])).max()) if same else 9.; w2 = float(np.abs(np.array(b["d"]) - np.array(old["d"])).max()) if same else 9.; sc = float(np.abs(np.array(G[ft + ":K:decjig:3"]["d"]) - np.array(a["d"])).max()); k1, k2 = w1 <= .002, w2 <= .03 and w2 <= 3 * sc; okf[ft] = bool(k1 and k2); letter = letter or w2 > .01; SC[ft] = sc
        P("  K1 %-9s December's run (history 3, 1e9 Msun, its own setting) comes back: largest difference at a read radius %.1e dex (line 0.002): %s" % (ft, w1, "holds" if k1 else "DOES NOT HOLD"))
        P("  K2 %-9s the same with the switch off: %.1e dex; the program's own scatter (one starting radius moved by 1e-12) %.1e dex; line of addendum 1: 0.03 and three times the scatter: %s; the page's line of 0.01: %s" % (ft, w2, sc, "holds" if k2 else "DOES NOT HOLD", "holds" if w2 <= .01 else "DOES NOT HOLD"))
    w, td, per = ka3(); k3 = w <= .03 and abs(td - 1.25) < .01; ok &= k3
    P("  K3 the density the loss reads in a ball of even density: off by at most %.3f (line 0.03); decay time at 5e5 Msun/kpc^3 %.3f Gyr, %.1f touches in a Gyr: %s" % (w, td, per, "holds" if k3 else "DOES NOT HOLD"))
    a, b = G["alt:D:hi:3"], G["alt:D:hinoloss:3"]; w4 = float(np.abs(np.array(a["g"]) / np.array(b["g"]) - 1).max()); k4 = w4 <= 1e-6 and max(a["on"]) == 0; ok &= k4
    P("  K4 (threshold 1e6 by addendum 1; with the page's 0.9 the push was on and the test did not test) with a threshold no body reaches, touches and clause against no loss at all: pulls differ by at most %.1e (line 1e-6), push on nowhere: %s" % (w4, "holds" if k4 else "DOES NOT HOLD"))
    P("  BY THE LETTER OF THE PAGE: NOT EVALUABLE (known answer 4 as written, with 0.9%s). The words below are by addendum 1." % (", and known answer 2" if letter else ""))
    if not ok: P(); P("WORD: NOT EVALUABLE also by addendum 1, a common known answer (3 or 4) does not hold"); open(OUT + "/unl3_by_addendum_2.out", "w").write("\n".join(L) + "\n"); return
    P("  BY ADDENDUM 2 (each footing by its own known answers 1 and 2 and the common 3 and 4): " + "; ".join("%s %s" % (ft, "evaluable" if okf[ft] else "NOT EVALUABLE, numbers with no word") for ft in FTS))
    H = lambda i: "%2d: supply %2.0f x, %s, body at %.1f Gyr" % (i, Q.REAL[i][0], "early" if Q.REAL[i][1] < .75 else "late ", Q.REAL[i][2][0])
    for ft in FTS:
        mid, lo, hi = MEAS[ft]; run_ = lambda body, row: [G["%s:%s:%s:%d" % (ft, body, row, i)] for i in range(12)]; D = run_("D", "main"); P8 = [at(o, R8) for o in D]; w = word_of(P8, ft)
        heavy = {b: sum(on_law(o) for o in run_(b, "main")) for b in ("H10", "H11")}; hold = min(heavy.values()) >= 10; frag = ["inside the range by less than 0.03"] if by_a_hair(P8, ft) else []; rows = {}
        for tag, body, row in (("one loss time of 2 Gyr", "D", "tau2"), ("half the ordinary mass inside 6 kpc", "W", "main"), ("twice the shells", "D", "x2")):
            q = [at(o, R8) for o in run_(body, row)]; rows[tag] = (word_of(q, ft), q)
            if rows[tag][0] != w: frag.append(tag)
        full = w + (", AND HEAVIER GALAXIES HOLD" if hold else ", BUT HEAVIER GALAXIES BREAK") + (", FRAGILE (" + "; ".join(frag) + ")" if frag else "")
        P(); P("%s   measured, as one group: %+.3f, range %+.3f to %+.3f" % (ft, mid, lo, hi)); P("  body D (1.4e9 Msun, half of it inside 4.5 kpc), touches and clause:")
        P("    %-44s %7s %7s %7s %9s %9s   %s" % ("history", "P8", "at 2", "at R", "lit to", "cold/D0", "kind"))
        for i, o in enumerate(D): P("    %-44s %+7.3f %+7.3f %+7.3f %9.1f %9.2f   %s%s" % (H(i), P8[i], at(o, 2.), o["d"][-1], lit_to(o), at(o, R8, "cold") / o["D0"], kind(o), "   <- in the range" if lo <= P8[i] <= hi else ""))
        P("    in the range: %d of 12; within 0.05 of the measured middle: %d; on the law by GWP1's line: %d; let-go radius %.1f kpc" % (sum(lo <= x <= hi for x in P8), sum(abs(x - mid) <= .05 for x in P8), sum(on_law(o) for o in D), D[0]["R"]))
        P("  heavier galaxies on the law, of 12: 1e10 Msun %d, 1e11 Msun %d" % (heavy["H10"], heavy["H11"]))
        for tag, (ww, q) in rows.items(): P("  row, %-38s %s   P8: %s" % (tag + ":", ww if okf[ft] else "(no word)", " ".join("%+.2f" % x for x in q)))
        P("  WORD, by addendum 1: %s" % full) if okf[ft] else P("  NO WORD on this footing (addendum 2: its known answer 2 does not hold)"); P("  the program's own scatter on this footing: %.3f dex%s" % (SC[ft], "  (LARGER THAN 0.03: the by-a-hair rule is too fine)" if SC[ft] > .03 else ""))
        Cc = run_("C", "main"); N = run_("D", "nocl")
        P("  shown, no vote:")
        P("    3. the compact body (half inside 2 kpc): P8 %s; on the law %d of 12 (body D %d)" % (" ".join("%+.2f" % at(o, R8) for o in Cc), sum(on_law(o) for o in Cc), sum(on_law(o) for o in D)))
        P("    4. without the clause (touches at every place), body D: P8 %s; on the law %d of 12" % (" ".join("%+.2f" % at(o, R8) for o in N), sum(on_law(o) for o in N)))
        P("    5. by supply: 20 times the ordinary mass, P8 %+.3f to %+.3f; 60 times, %+.3f to %+.3f" % (min(P8[:6]), max(P8[:6]), min(P8[6:]), max(P8[6:])))
        # sabotage: the law's pull for ten times the ordinary mass
        q = [float(np.interp(R8, o["rr"], np.log10(np.array(o["g"]) / (Q.A0[ft] * Q.law(10 * np.array(o["gb"]) / Q.A0[ft]))))) for o in D]; sw = word_of(q, ft)
        if okf[ft]: P("sabotage, %s: the law's pull taken for ten times the ordinary mass: the word for body D becomes %s (it was %s): %s" % (ft, sw, w, "BITES" if sw != w else "DOES NOT BITE"), to=SAB)
        else: P("sabotage, %s: not read, there is no word on this footing; P8 against the law for ten times the ordinary mass: %s" % (ft, " ".join("%+.2f" % x for x in q)), to=SAB)
        out[ft] = dict(evaluable=okf[ft], word=full if okf[ft] else None, P8=P8, kinds=[kind(o) for o in D], heavy=heavy, rows={t: dict(word=v[0], P8=v[1]) for t, v in rows.items()}, fragile=frag, sab=sw)
    P(); P("    run times: %.0f s in all, the longest %.0f s" % (sum(g["sec"] for g in G.values()), max(g["sec"] for g in G.values())))
    open(OUT + "/unl3_by_addendum_2.out", "w").write("\n".join(L) + "\n"); open(OUT + "/unl3_SAB_ten_times_the_mass.out", "w").write("\n".join(SAB) + "\n"); json.dump(out, open(OUT + "/unl3_by_addendum_2.json", "w"), indent=1)

if __name__ == "__main__":
    a = sys.argv[1:]
    if a[0] == "list": print("\n".join(tasks()))
    elif a[0] == "task": [run(x) for x in a[1:]]
    elif a[0] == "ka3": print("density off by at most %.4f; decay time at 5e5 Msun/kpc^3 %.4f Gyr; %.2f touches in a Gyr" % ka3())
    else: grade()
