"""UNL5, addendum 1: a body whose shells differ in sideways motion. The C program is UNL3's, not a line changed; the clock is advanced in slices of
0.02 Gyr and the sideways motion in force changes from slice to slice in a fixed turn, so each shell takes the value in force when it first turns round.

    python3 -B unl5_mix.py task FT:MIX:X:H ...     MIX  C (0.15, 0.27, 0.38, 0.52)   P (0.2, 0.35, 0.5, 0.7)   S (0.35 in every slice: the check)
    python3 -B unl5_mix.py list
    python3 -B unl5_mix.py table                   -> unl5_MIX.out, unl5_MIX.json
"""
import os, sys, json, math, time, ctypes as C
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import numpy as np, unl5 as U
U3, Q, FTS, MEAS, R8, M = U.U3, U.Q, U.FTS, U.MEAS, U.R8, U.M
W = U.ROOT + "/_external_data/" + os.environ.get("UNL5_WORK", "unl5") + "/mix"; os.makedirs(W, exist_ok=True); SL = .02
MIX = dict(C=(.15, .27, .38, .52), P=(.2, .35, .5, .7), S=(.35,)); XS = dict(C=("5.41", "8.1", "13.07", "20", "54.1"), P=("5.41", "20"))

def galaxy(foot, hist, js, y0=.08, n1=480, n2=120, each=6):
    """U.galaxy's lines (touches at their own rate, the clause), the clock advanced in slices with the sideways motion of the slice"""
    GA = U3.lib(); GA.slow.argtypes, GA.slow.restype = [U3.PP, U3.F, U3.F] + [U3.V] * 3 + [U3.VI] + [U3.V] * 4 + [U3.F] * 3 + [U3.V] * 2 + [U3.F], C.c_long
    Q.RH[M] = U.RHALF; s, t = Q.grown(foot, M, "HUBBLE", hist, n1=n1, n2=n2, streams=True, j=js[0], y0=y0, each=each); s.p.Ec, s.p.sc, s.p.form = 1e30, 1e30, 2; s.met, s.gone = np.zeros(len(s.R)), np.zeros(1); track = []; took = []
    def go(ta, tb):
        t_ = ta
        while t_ < tb - 1e-12:
            k = int(math.floor(t_ * Q.TU / SL + 1e-9)); t2 = min(tb, (k + 1) * SL / Q.TU); jj = js[k % len(js)]; was = s.L2 > 0
            s.steps += GA.slow(C.byref(s.p), t_, t2, s.R, s.v, s.m, s.reg, s.TD, s.Tw, s.E, s.L2, jj, 1e30 / Q.TU, .05, s.met, s.gone, U3.RATE); t_ = t2; took.append((jj, float(s.m[(s.L2 > 0) & ~was].sum())))
        assert np.isfinite(s.R).all(); x = s.sample(U.RT, tb); track.append([tb * Q.TU] + x[3].tolist() + x[4].tolist() + x[0].tolist())
    s.go = go; rr, R, S, tr = Q.follow(s, t, M, foot, y0, 1.); return rr, R, S, s, track, took

def fn(name): return "%s/%s.json" % (W, name.replace(":", "_"))
def run(name):
    if os.path.exists(fn(name)): print("there", name); return
    t0 = time.time(); ft, mix, X, h = name.split(":"); a, g = U.HIST[int(h)]; rr, R, S, s, track, took = galaxy(ft, (float(X), a, g), MIX[mix])
    g_ = S[:, 3].mean(0); a0 = Q.A0[ft]; lawg = a0 * Q.law(Q.gb(M, rr) / a0); k = np.argsort(s.R); cq = np.cumsum(s.m[k]); qin = lambda r: float(np.interp(r, s.R[k], cq)) / M
    share = {str(j): sum(m for jj, m in took if jj == j) for j in MIX[mix]}; tot = sum(share.values()) or 1.
    o = dict(name=name, hist=[float(X), a] + list(g), mix=list(MIX[mix]), R=float(R), rr=rr.tolist(), d=np.log10(g_ / lawg).tolist(), g=g_.tolist(), on=(S[:, 0] > 0).mean(0).tolist(), D0=float(s.D0),
             track=track, lawT=(a0 * Q.law(Q.gb(M, U.RT) / a0)).tolist(), q2=qin(2.), q8=qin(R8), q60=qin(60.), share={j: v / tot for j, v in share.items()}, steps=int(s.steps), sec=time.time() - t0)
    json.dump(o, open(fn(name) + ".tmp", "w")); os.replace(fn(name) + ".tmp", fn(name)); print("done", name, "%.0f s" % o["sec"], flush=True)

def names(mix, X, fts=FTS): return ["%s:%s:%s:%d" % (ft, mix, X, h) for ft in fts for h in range(6)]
def tasks(): return ["%s:S:5.41:4" % ft for ft in FTS] + [n for X in ("5.41", "20", "54.1", "13.07", "8.1") for n in names("C", X)] + [n for X in XS["P"] for n in names("P", X)]

def table():
    L = []
    def P(*a):
        s = " ".join(str(x) for x in a); print(s, flush=True); L.append(s)
    miss = [t for t in tasks() if not os.path.exists(fn(t))]
    if miss: P("NOT COMPLETE: %d of %d runs are missing" % (len(miss), len(tasks()))); return
    ld = lambda n: json.load(open(fn(n))); out = {}
    P("UNL5, addendum 1, after the fact: a body whose shells differ in sideways motion. Body D; P8 is log10 of the pull at 8.2 kpc over the law's, last 1 Gyr."); P()
    for ft in FTS:
        a, b = ld("%s:S:5.41:4" % ft), U.ld("%s:main:5.41:0.35:4" % ft); w = abs(U.p8(a) - U.p8(b)); P("check of the slicing, %-9s one value (0.35) in every slice against the page's own run: P8 %+.3f against %+.3f, difference %.3f (line 0.03): %s" % (ft, U.p8(a), U.p8(b), w, "holds" if w < .03 else "DOES NOT HOLD"))
    for ft in FTS:
        mid, lo, hi = MEAS[ft]; P(); P("%s   measured range %+.3f to %+.3f (middle %+.3f)" % (ft, lo, hi, mid)); res = {}
        for mix in ("C", "P"):
            P("  mix %s, j = %s in turn:" % (mix, ", ".join("%g" % j for j in MIX[mix])))
            for X in XS[mix]:
                o = [ld(n) for n in names(mix, X, (ft,))]; x = [U.p8(q) for q in o]; res[(mix, X)] = x
                P("    supply %-5s (k = %.2f)  P8 %s   inside the range %d, below it %d, within 0.10 of the law %d of 6   charge inside 8.2 kpc over the ordinary mass %s   lit to %s kpc" % (X, 5.41 / float(X), " ".join("%+.3f" % y for y in x), sum(lo <= y <= hi for y in x), sum(y < lo for y in x), sum(abs(y) <= .10 for y in x), " ".join("%.2f" % q["q8"] for q in o), " ".join("%.0f" % U3.lit_to(q) for q in o)))
            o = ld(names(mix, "5.41", (ft,))[4]); P("    shares of the charge that turned round under each value (supply 5.41, late, body at 3 Gyr): %s" % ", ".join("%s: %.2f" % (j, v) for j, v in o["share"].items()))
        low = sum((y <= hi) for y in res[("C", "5.41")]); on20 = sum(abs(y) <= .10 for y in res[("C", "20")]); on54 = sum(abs(y) <= .10 for y in res[("C", "54.1")])
        w = "THE AMOUNT SORTS THE BODIES" if low >= 4 and on20 >= 5 and on54 >= 5 else "THE AMOUNT DOES NOT SORT THEM" if min(on20, on54) < 4 else "CANNOT TELL"
        P("  read as, mix C (no vote): with 5.41 inside or below the range %d of 6; with 20 on the law %d of 6; with 54.1 on the law %d of 6: %s" % (low, on20, on54, w)); out[ft] = dict(read=w, P8={"%s:%s" % k: v for k, v in res.items()})
    open(HERE + "/unl5_MIX.out", "w").write("\n".join(L) + "\n"); json.dump(out, open(HERE + "/unl5_MIX.json", "w"), indent=1)

if __name__ == "__main__":
    a = sys.argv[1:]
    if a[0] == "list": print("\n".join(tasks()))
    elif a[0] == "task": [run(x) for x in a[1:]]
    else: table()
