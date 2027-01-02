"""UNL5: capture's least amount in motion (FROZEN_CRITERIA.md). UNL3's program as it stands (its compiled library, its galaxy set-up line for line), with the
history passed in directly so that the supply can be 5.41, and with the sideways motion j as an argument of each run. A run also keeps the pull at four radii
at every stop of the clock, so that the settling can be read through time; that reading changes nothing in the run (known answer 1).

    python3 -B unl5.py task FT:ROW:X:J:H ...     one run, restartable, a file each in _external_data/unl5
        ROW  main (touches, clause)   x2 (twice the shells)   tau2 (one loss time of 2 Gyr, clause)   ka (no loss, threshold 1e6)
        X    supply over the ordinary mass: 5.41, 8.1, 13.07, 20, 54.1        J  0.2, 0.35, 0.5, 0.7
        H    0..5: collapse early (0, 1, 2) or late (3, 4, 5), body grown at 1.5, 3, 6 Gyr
    python3 -B unl5.py list
    python3 -B unl5.py grade                     -> unl5.out, unl5.json, unl5_SAB_ten_times_the_charge.out
"""
import os, sys, json, math, time, ctypes as C
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(os.path.dirname(HERE)); sys.path.insert(0, ROOT + "/closure_2027_01_01/UNL3_growth_histories_with_the_clause")
import numpy as np, unl3 as U3
Q = U3.Q; FTS = U3.FTS; MEAS = U3.MEAS; R8 = U3.R8; M, RHALF = U3.BODY["D"]
W = ROOT + "/_external_data/" + os.environ.get("UNL5_WORK", "unl5"); os.makedirs(W, exist_ok=True); OUT = HERE if W.endswith("/unl5") else W
HIST = [(a, g) for a in (.5, 1.) for g in ((1.5, .3), (3., 1.5), (6., 2.5))]; JS = ("0.2", "0.35", "0.5", "0.7"); RT = np.array([2., 4., R8, 12.])
ROW = dict(main=dict(rate=U3.RATE, form=2), x2=dict(rate=U3.RATE, form=2, n1=960, n2=240), tau2=dict(tau=2., form=2), ka=dict(tau=1e30, form=1, D0=1e6))

def galaxy(foot, hist, j, tau=1e30, rate=0., form=2, D0=None, n1=480, n2=120, y0=.08, each=6):
    """U3.galaxy line for line (sc = 1e30, no jig), the history passed in; returns also the pulls at RT at every stop of the clock"""
    GA = U3.lib(); GA.slow.argtypes, GA.slow.restype = [U3.PP, U3.F, U3.F] + [U3.V] * 3 + [U3.VI] + [U3.V] * 4 + [U3.F] * 3 + [U3.V] * 2 + [U3.F], C.c_long
    Q.RH[M] = RHALF; kw = dict(D0=D0) if D0 is not None else {}
    s, t = Q.grown(foot, M, "HUBBLE", hist, n1=n1, n2=n2, streams=True, j=j, y0=y0, each=each, **kw); s.p.Ec, s.p.sc, s.p.form = 1e30, 1e30, form; s.met, s.gone = np.zeros(len(s.R)), np.zeros(1); track = []
    def go(ta, tb):
        s.steps += GA.slow(C.byref(s.p), ta, tb, s.R, s.v, s.m, s.reg, s.TD, s.Tw, s.E, s.L2, s.j, tau / Q.TU, .05, s.met, s.gone, rate); assert np.isfinite(s.R).all()
        x = s.sample(RT, tb); track.append([tb * Q.TU] + x[3].tolist() + x[4].tolist() + x[0].tolist())
    s.go = go; rr, R, S, tr = Q.follow(s, t, M, foot, y0, 1.); return rr, R, S, s, track

def fn(name): return "%s/%s.json" % (W, name.replace(":", "_"))
def run(name):
    if os.path.exists(fn(name)): print("there", name); return
    t0 = time.time(); ft, row, X, j, h = name.split(":"); a, g = HIST[int(h)]; hist = (float(X), a, g); rr, R, S, s, track = galaxy(ft, hist, float(j), **ROW[row])
    g_ = S[:, 3].mean(0); a0 = Q.A0[ft]; lawg = a0 * Q.law(Q.gb(M, rr) / a0); k = np.argsort(s.R); cq = np.cumsum(s.m[k]); qin = lambda r: float(np.interp(r, s.R[k], cq)) / M
    o = dict(name=name, M=M, rh=RHALF, hist=[float(X), a] + list(g), j=float(j), R=float(R), rr=rr.tolist(), d=np.log10(g_ / lawg).tolist(), g=g_.tolist(), law=lawg.tolist(), gb=Q.gb(M, rr).tolist(),
             E=S[:, 0].mean(0).tolist(), on=(S[:, 0] > 0).mean(0).tolist(), cold=(Q.G * S[:, 4].mean(0) / rr ** 2 / a0).tolist(), D0=float(s.D0), lost=float(s.gone[0]), steps=int(s.steps),
             track=track, lawT=(a0 * Q.law(Q.gb(M, RT) / a0)).tolist(), q2=qin(2.), q8=qin(R8), q60=qin(60.), turned=float((s.L2 > 0).mean()), sec=time.time() - t0)
    json.dump(o, open(fn(name) + ".tmp", "w")); os.replace(fn(name) + ".tmp", fn(name)); print("done", name, "%.0f s" % o["sec"], flush=True)

def names(row, X, js, fts=FTS): return ["%s:%s:%s:%s:%d" % (ft, row, X, j, h) for ft in fts for j in js for h in range(6)]
def tasks():
    t = ["%s:main:20:0.35:3" % ft for ft in FTS] + ["alt:ka:5.41:0.2:4", "alt:ka:5.41:0.7:4"]
    return t + names("main", "5.41", JS) + names("main", "13.07", ("0.35", "0.7")) + names("tau2", "5.41", ("0.35", "0.7")) + names("main", "54.1", ("0.7",)) + names("main", "8.1", ("0.35",)) + names("x2", "5.41", ("0.35", "0.7"))

# ---------------------------------------------------------------- the grade
def ld(name): return json.load(open(fn(name)))
def p8(o): return U3.at(o, R8)
def word_of(P, ft):
    mid, lo, hi = MEAS[ft]; P = np.array(P); n = int(((P >= lo) & (P <= hi)).sum())
    if n >= 16 * len(P) / 24.: return n, "THE LEAST AMOUNT ENDS WHERE THE GALAXIES ARE"
    if n >= 1: return n, "THE LEAST AMOUNT ENDS WHERE THE GALAXIES ARE IN SOME CASES"
    return n, "ABOVE THE RANGE" if (P > hi).sum() > (P < lo).sum() else "BELOW THE RANGE"
def grade():
    L = []; SAB = []
    def P(*a, to=L):
        s = " ".join(str(x) for x in a); print(s, flush=True); to.append(s)
    miss = [t for t in tasks() if not os.path.exists(fn(t))]
    if miss: P("NOT COMPLETE: %d of %d runs are missing: %s" % (len(miss), len(tasks()), ", ".join(miss[:12]))); open(OUT + "/unl5.out", "w").write("\n".join(L) + "\n"); return
    P("UNL5: capture's least amount in motion. Body D (1.4e9 Msun, half inside 4.5 kpc) in UNL3's program; P8 is log10 of the pull at 8.2 kpc over the law's, last 1 Gyr."); P(); P("Known answers:"); ok = {}; out = {}
    for ft in FTS:
        a = ld("%s:main:20:0.35:3" % ft); b = json.load(open(ROOT + "/_external_data/unl3/%s_D_main_3.json" % ft)); w1 = float(np.abs(np.array(a["d"]) - np.array(b["d"])).max()); ok[ft] = w1 < 1e-6
        P("  K1 %-9s UNL3's history 3 through this lane's way of passing a history: largest difference at a read radius %.1e dex (line 1e-6): %s" % (ft, w1, "holds" if ok[ft] else "DOES NOT HOLD"))
    lo_, hi_ = ld("alt:ka:5.41:0.2:4"), ld("alt:ka:5.41:0.7:4"); k2 = hi_["q2"] < 2 / 3. * lo_["q2"] and max(max(lo_["on"]), max(hi_["on"])) == 0; k3 = all(.6 * 5.41 <= o["q60"] <= 1.05 * 5.41 for o in (lo_, hi_))
    P("  K2 alt       no loss, no push: charge inside 2 kpc over the ordinary mass, j = 0.2: %.3f, j = 0.7: %.3f (line: the second below two thirds of the first; the push on nowhere): %s" % (lo_["q2"], hi_["q2"], "holds" if k2 else "DOES NOT HOLD"))
    P("  K3 alt       the same two runs, charge inside 60 kpc over the ordinary mass: %.2f, %.2f (line 3.25 to 5.68): %s" % (lo_["q60"], hi_["q60"], "holds" if k3 else "DOES NOT HOLD"))
    H = lambda h: "%s, body at %.1f Gyr" % ("early" if HIST[h][0] < .75 else "late ", HIST[h][1][0])
    for ft in FTS:
        mid, lo, hi = MEAS[ft]; good = ok[ft] and k2 and k3; P(); P("%s   measured range %+.3f to %+.3f (middle %+.3f)%s" % (ft, lo, hi, mid, "" if good else "   NOT EVALUABLE on this footing: a known answer does not hold; numbers only"))
        R = {j: [ld(n) for n in names("main", "5.41", (j,), (ft,))] for j in JS}; allP = [p8(o) for j in JS for o in R[j]]
        P("  supply 5.41 (k = 1), the 24 runs that count:"); P("    %-5s %-24s %7s %7s %7s %7s %8s %9s %8s" % ("j", "history", "P8", "at 2", "at 4", "at 12", "lit to", "q8 / Mb", "where"))
        for j in JS:
            for h, o in enumerate(R[j]):
                x = p8(o); P("    %-5s %-24s %+7.3f %+7.3f %+7.3f %+7.3f %8.1f %9.2f %8s" % (j, H(h), x, U3.at(o, 2.), U3.at(o, 4.), U3.at(o, 12.), U3.lit_to(o), o["q8"], "inside" if lo <= x <= hi else "above" if x > hi else "below"))
        for j in JS: x = [p8(o) for o in R[j]]; P("    j = %-5s P8 from %+.3f to %+.3f, mean %+.3f; inside the range %d of 6" % (j, min(x), max(x), np.mean(x), sum(lo <= y <= hi for y in x)))
        n, w = word_of(allP, ft); frag = []
        if n in (1, 2, 14, 15, 16, 17): frag.append("the count %d is within two of a line" % n)
        share = [p8(o) for j in ("0.35", "0.7") for o in R[j]]; n0 = sum(lo <= y <= hi for y in share)
        for row, tag in (("x2", "twice the shells"), ("tau2", "one loss time of 2 Gyr")):
            x = [p8(ld(nm)) for nm in names(row, "5.41", ("0.35", "0.7"), (ft,))]; n1 = sum(lo <= y <= hi for y in x); P("    row, %-24s on the twelve shared runs (j = 0.35 and 0.7): inside %d (main %d); P8 from %+.3f to %+.3f, mean %+.3f (main mean %+.3f); largest change of one run %.3f" % (tag + ":", n1, n0, min(x), max(x), np.mean(x), np.mean(share), np.abs(np.array(x) - np.array(share)).max()))
            if abs(n1 - n0) > 2: frag.append(tag)
        full = w + (", FRAGILE (" + "; ".join(frag) + ")" if frag else "")
        if good: P("  WORD: %s   [%d of 24 inside the range; %d above, %d below]" % (full, n, sum(y > hi for y in allP), sum(y < lo for y in allP)))
        else: P("  no word on this footing   [%d of 24 inside the range; %d above, %d below]" % (n, sum(y > hi for y in allP), sum(y < lo for y in allP)))
        P("  shown, no vote:"); P("    2. P8 through time (against the law for the grown body today), mean of the six histories, by sideways motion:")
        tt = sorted(set(round(x[0], 2) for x in R["0.35"][0]["track"] if abs(x[0] - round(x[0])) < 1e-6 and x[0] >= 4))
        P("         Gyr    " + " ".join("%6.0f" % t for t in tt))
        for j in JS:
            rows = []
            for o in R[j]:
                tr = np.array(o["track"]); rows.append([math.log10(tr[np.argmin(np.abs(tr[:, 0] - t)), 3] / o["lawT"][2]) for t in tt])
            P("         j %-5s" % j + " ".join("%+6.2f" % x for x in np.mean(rows, 0)))
        for X, js in (("8.1", ("0.35",)), ("13.07", ("0.35", "0.7"))):
            for j in js: x = [p8(ld(nm)) for nm in names("main", X, (j,), (ft,))]; P("    3. supply %-5s (k = %.2f), j = %-4s: P8 from %+.3f to %+.3f, mean %+.3f; within 0.10 dex of the law: %d of 6" % (X, 5.41 / float(X), j, min(x), max(x), np.mean(x), sum(abs(y) <= .10 for y in x)))
        q = [o["q8"] for j in JS for o in R[j]]; P("    4. cold charge inside 8.2 kpc over the ordinary mass at the end, the 24: from %.2f to %.2f, middle %.2f (measured 2.1, 1.1 to 3.6); by j: %s" % (min(q), max(q), np.median(q), "; ".join("%s: %.2f" % (j, np.median([o["q8"] for o in R[j]])) for j in JS)))
        x = [p8(ld(nm)) for nm in names("main", "54.1", ("0.7",), (ft,))]; ns, ws = word_of(x, ft); bites = all(abs(y) <= .10 for y in x) and ws == "ABOVE THE RANGE"
        P("sabotage, %s: ten times the charge (supply 54.1), j = 0.7: P8 from %+.3f to %+.3f; the word on them: %s: %s" % (ft, min(x), max(x), ws, "BITES" if bites else "DOES NOT BITE"), to=SAB)
        out[ft] = dict(word=full if good else None, n=n, P8={j: [p8(o) for o in R[j]] for j in JS}, q8={j: [o["q8"] for o in R[j]] for j in JS}, fragile=frag, evaluable=bool(good))
    P(); P("    seconds of all runs: %.0f" % sum(ld(t)["sec"] for t in tasks()))
    open(OUT + "/unl5.out", "w").write("\n".join(L) + "\n"); open(OUT + "/unl5_SAB_ten_times_the_charge.out", "w").write("\n".join(SAB) + "\n"); json.dump(out, open(OUT + "/unl5.json", "w"), indent=1)

if __name__ == "__main__":
    a = sys.argv[1:]
    if a[0] == "list": print("\n".join(tasks()))
    elif a[0] == "task": [run(x) for x in a[1:]]
    else: grade()
