"""WKS1 after the word, no votes: the word uses only how the miss goes with gas share. Does the same weight also put the LEVEL right, in every step? Middle miss (seen less said, log speed). python3 -W ignore -B wks1_after_level.py
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys; sys.path.insert(0, os.environ.get("WKS1_LANE", os.path.dirname(os.path.abspath(__file__)))); from wks1 import *
E = [Widths(False), Widths(True), Curves()]
for ft in A0:
    a0 = A0[ft]; q = json.load(open(os.path.join(OUT, "wks1_word.json")))[ft]; B = dict(zip(("constant",) + KINDS, q["best"])); say("[%s] middle miss: line widths by mass step (8, 9, 9.5, 10, 10.5, 11, 11.5); curves by mass step (8, 9, 9.7, 10.3, 11.6) at the last ring / at half the last radius" % ft)
    def line(lab, d, h=None):
        o = []
        for e in E[:2]: y = e.t["v"] - W.fore(e.t, a0); y = y - (d(e.b, e.gs, e.r, e.M) if h is None else W.Q.fore(e.t, h, a0) - W.fore(e.t, a0)); o.append(" ".join("%+.3f" % np.median(y[k]) for k in e.K))
        e = E[2]; D = e.D; i = D["id"]; Y = L10(np.maximum(D["V"], 1.)) - .5 * L10(v2law(e.b, e.r, a0)); Y = Y - (d(e.b, e.gs, e.r, e.M) if h is None else W.D.fore(dict(r=e.r, Ms=10 ** D["ms"][i], Mg=10 ** D["mg"][i], st=np.maximum(e.b - e.gs, 1.), gs=e.gs), h, a0) - .5 * L10(v2law(e.b, e.r, a0))); Z = e.at(Y); o.append(" ".join("%+.3f" % np.nanmedian(Z[e.j == m, 4]) for m in range(4)) + " / " + " ".join("%+.3f" % np.nanmedian(Z[e.j == m, 1]) for m in range(4))); say("   %-22s FASHI %s | ALFALFA %s | curves %s" % (lab, *o))
    gain = lambda wf: (lambda b, gs, r, M: .5 * L10(heavy(b, gs, wf(b, r, M), r, a0, "extra") / v2law(b, r, a0))); line("law, gas fully", lambda b, gs, r, M: 0 * b)
    line("one weight %.2f" % B["constant"][0], gain(lambda b, r, M: 0 * b + B["constant"][0]))
    for k in ("length", "time", "speed", "mass"): lo, hi = np.load(os.path.join(EXT, f"lib_{ft}_extra_{k}.npz"))["span"]; line("ramp in " + k, gain(ramp(k, a0, lo, hi, *B[k], "extra")))
    for h in HAL: line("halos " + h, None, h)
PUT("wks1_after_level")
