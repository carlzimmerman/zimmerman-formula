"""OHC1 (FROZEN_CRITERIA.md): are the theory's own halos diffuse enough to stay unlit? UNL5's unl5.py, not a line changed, with its work folder
set to _external_data/ohc1 (environment UNL5_WORK), runs UNL3's compiled program.
    python3 -B ohc1.py list                  the runs, one per line
    python3 -B ohc1.py task NAME ...         runs through unl5.run (restartable)
    python3 -B ohc1.py grade                 -> ohc1.out, ohc1.json, ohc1_SAB.out
Information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, json, math
os.environ["UNL5_WORK"] = "ohc1"; sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); UP = os.path.dirname(HERE); ROOT = os.path.dirname(UP)
sys.path.insert(0, os.path.join(UP, "UNL5_the_least_amount_in_motion")); import unl5 as U5
sys.path.insert(0, os.path.join(UP, "UNL1_bodies_below_the_threshold")); import unl1 as U1
import numpy as np
from scipy.optimize import minimize_scalar
FTS = U5.FTS; JS = U5.JS; MB = U5.M; XM = "33.2"
def names(row, X, js, fts=FTS): return ["%s:%s:%s:%s:%d" % (ft, row, X, j, h) for ft in fts for j in js for h in range(6)]
def tasks():
    return (["alt:ka:5.41:0.7:4"] + names("ka", XM, JS) + names("ka", "20.7", ("0.35", "0.7")) + names("ka", "59.9", ("0.35", "0.7"))
            + names("main", XM, ("0.35", "0.7")) + names("ka", "1.1", ("0.35", "0.7")) + names("ka", "332", ("0.35", "0.7")))
def gnfw(r_kpc, Mc, r200, c): x = r_kpc * U1.KPC / r200; return U1.G * Mc * U1.MSUN * U1.m(c * x) / U1.m(c) / (r_kpc * U1.KPC) ** 2
def cfit(rr, g, Mc, r200):
    f = lambda lc: float(np.sum((np.log10(gnfw(rr, Mc, r200, 10 ** lc)) - np.log10(g)) ** 2))
    return 10 ** minimize_scalar(f, bounds=(-1.5, 2.5), method="bounded", options=dict(xatol=1e-7)).x
def read(o, ft):
    X = o["hist"][0]; Mc = X * MB; r200 = U1.edge(np.array([Mc + MB]), U1.RHOC)[0]; rr = np.array(o["rr"]); g = np.array(o["cold"]) * U1.A0[ft]            # stored: cold pull over a0 (departure 1)
    ct = float(U1.c_top(np.array([Mc]), np.array([r200]), U1.A0[ft])[0]); cf = cfit(rr, g, Mc, r200); g2 = float(np.interp(2., rr, g)) / (U1.D0 * U1.A0[ft])
    return dict(X=X, g2=g2, c=cf, ct=ct, unlit=bool(g2 < 1 and cf < ct), P8=float(U5.p8(o)), q60=o["q60"] / X, on=max(o["on"]))
def word(U):
    return "THE THEORY'S OWN HALOS STAY UNLIT" if U >= .9 else "PARTLY" if U >= .5 else "THEY LIGHT UP"
def grade():
    L, SAB = [], []
    def P(s="", to=None): print(s, flush=True); (L if to is None else to).append(s)
    miss = [t for t in tasks() if not os.path.exists(U5.fn(t))]
    if miss: P("NOT COMPLETE: %d of %d runs missing" % (len(miss), len(tasks()))); return
    ld = U5.ld
    P("OHC1: body D (1.4e9 Msun, half inside 4.5 kpc) grown unlit (row ka: no push, no loss) with PAM1's amount, %s times its ordinary mass, in UNL3's program" % XM)
    P(); P("known answers")
    a = ld("alt:ka:5.41:0.7:4"); b = json.load(open(os.path.join(ROOT, "_external_data", "unl5", "alt_ka_5.41_0.7_4.json"))); d = float(np.max(np.abs(np.array(a["cold"]) / np.array(b["cold"]) - 1))); ok = d < 1e-9
    P("  K1 UNL5's stored run alt:ka:5.41:0.7:4 run again here: largest relative difference of the cold pull %.1e (line 1e-9): %s" % (d, "holds" if ok else "DOES NOT HOLD"))
    Mc = 33.2 * MB; r200 = U1.edge(np.array([Mc + MB]), U1.RHOC)[0]; rr = np.linspace(2, 15, 40); c5 = cfit(rr, gnfw(rr, Mc, r200, 5.), Mc, r200); k2 = abs(c5 - 5) < .01; ok &= k2
    P("  K2 NFW fit on a made-up NFW pull, c = 5: %.4f: %s" % (c5, "holds" if k2 else "DOES NOT HOLD"))
    for ft in FTS: P("  K3 %-9s UNL1's c_top for this body (cold %.2e, r200 %.1f kpc): %.2f (PUL1's middle %s)" % (ft, Mc, r200 / U1.KPC, float(U1.c_top(np.array([Mc]), np.array([r200]), U1.A0[ft])[0]), "3.22" if ft == "alt" else "2.71"))
    cdm = None
    try:
        import contextlib, io
        from colossus.cosmology import cosmology; from colossus.halo import concentration as CC
        with contextlib.redirect_stdout(io.StringIO()): cosmology.setCosmology("planck18"); cdm = float(CC.concentration((Mc + MB) * .674, "200c", 0., model="dutton14"))
    except Exception: pass
    out = {}
    for ft in FTS:
        mid, lo, hi = U5.MEAS[ft]; P(); P("%s   measured range of P8 %+.3f to %+.3f" % (ft, lo, hi) + ("" if ok else "   NOT EVALUABLE: a known answer does not hold"))
        R = {j: [read(ld(n), ft) for n in names("ka", XM, (j,), (ft,))] for j in JS}; allr = [x for j in JS for x in R[j]]; U = float(np.mean([x["unlit"] for x in allr])); w = word(U); frag = []
        P("  supply %s, row ka, the 24 runs that count:" % XM)
        for j in JS:
            x = R[j]; P("    j = %-5s g2 over D0 a0 %5.2f to %5.2f | c_fit %5.2f to %5.2f (c_top %.2f) | unlit %d of 6 | P8 %+.3f to %+.3f | cold inside 60 kpc over supply %.2f to %.2f" % (
                j, min(y["g2"] for y in x), max(y["g2"] for y in x), min(y["c"] for y in x), max(y["c"] for y in x), x[0]["ct"], sum(y["unlit"] for y in x), min(y["P8"] for y in x), max(y["P8"] for y in x), min(y["q60"] for y in x), max(y["q60"] for y in x)))
        P("  share unlit U = %.3f -> %s" % (U, w))
        sub = [x for j in ("0.35", "0.7") for x in R[j]]; w0 = word(np.mean([x["unlit"] for x in sub]))
        for X in ("20.7", "59.9"):
            s = [read(ld(n), ft) for n in names("ka", X, ("0.35", "0.7"), (ft,))]; u = float(np.mean([x["unlit"] for x in s])); w2 = word(u)
            P("    row supply %-5s j = 0.35, 0.7: unlit %d of 12 -> %s (supply %s on the same 12: %s); g2 %.2f to %.2f, c_fit %.2f to %.2f (c_top %.2f)" % (X, sum(x["unlit"] for x in s), w2, XM, w0, min(x["g2"] for x in s), max(x["g2"] for x in s), min(x["c"] for x in s), max(x["c"] for x in s), s[0]["ct"]))
            if w2 != w0: frag.append("supply " + X)
        full = w + (", FRAGILE (" + "; ".join(frag) + ")" if frag else "")
        P("  THE WORD IN FULL: %s" % (full if ok else "no word (not evaluable)"))
        cs = [x["c"] for x in allr]; P("  shown: c_fit middle %.2f (%.2f to %.2f) against c_top %.2f and ordinary c200 (Dutton & Maccio 2014) %s" % (np.median(cs), min(cs), max(cs), allr[0]["ct"], "%.2f" % cdm if cdm else "n/a"))
        m = [read(ld(n), ft) for n in names("main", XM, ("0.35", "0.7"), (ft,))]
        P("  shown: row main (the theory as it stands), j = 0.35, 0.7: g2 %.2f to %.2f, push on somewhere in %d of 12, P8 %+.3f to %+.3f; inside the measured range %d of 12" % (min(x["g2"] for x in m), max(x["g2"] for x in m), sum(x["on"] > 0 for x in m), min(x["P8"] for x in m), max(x["P8"] for x in m), sum(lo <= x["P8"] <= hi for x in m)))
        P("  shown: row ka P8 inside the measured range %d of 24" % sum(lo <= x["P8"] <= hi for x in allr))
        for X, want in (("1.1", "THE THEORY'S OWN HALOS STAY UNLIT"), ("332", "THEY LIGHT UP")):
            s = [read(ld(n), ft) for n in names("ka", X, ("0.35", "0.7"), (ft,))]; w2 = word(np.mean([x["unlit"] for x in s])); counts = (X == "1.1") == (not w.startswith("THE THEORY'S"))
            P("sabotage %s, supply %s, j = 0.35, 0.7: unlit %d of 12 -> %s; %s" % (ft, X, sum(x["unlit"] for x in s), w2, ("BITES" if w2 == want else "DOES NOT BITE") + (" (the one that counts)" if counts else " (shown)")), to=SAB)
        out[ft] = dict(word=full if ok else None, U=U, c_mid=float(np.median(cs)), ct=allr[0]["ct"], g2=[x["g2"] for x in allr], P8=[x["P8"] for x in allr], cdm=cdm)
    for s in SAB: L.append(s)
    P(); P("OHC1; information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled")
    open(os.path.join(HERE, "ohc1.out"), "w").write("\n".join(L) + "\n"); open(os.path.join(HERE, "ohc1_SAB.out"), "w").write("\n".join(SAB) + "\n"); json.dump(out, open(os.path.join(HERE, "ohc1.json"), "w"), indent=1)
if __name__ == "__main__":
    a = sys.argv[1:]
    if a[0] == "list": print("\n".join(tasks()))
    elif a[0] == "task": [U5.run(x) for x in a[1:]]
    else: grade()
