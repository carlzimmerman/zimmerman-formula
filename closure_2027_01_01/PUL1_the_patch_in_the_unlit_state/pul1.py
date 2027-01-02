"""PUL1 (FROZEN_CRITERIA.md): PAM1's amount in UNL1's unlit body, for the 143 gas-rich ultra-diffuse galaxies.
    python3 -B pul1.py        -> pul1.out, pul1.json
    python3 -B pul1.py sab    -> pul1_SAB_amount_over_30.out
UNL1's body(), word(), known() and HBM4's loader are imported unedited; PAM1's relations are rebuilt by running pam1.py's own code up to stage 2.
Information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import io, os, sys, json, math, contextlib, warnings
import numpy as np
warnings.filterwarnings("ignore")
SAB = len(sys.argv) > 1 and sys.argv[1] == "sab"; CUT = 30. if SAB else 1.      # read before pam1.py resets sys.argv (departure 1)
HERE = os.path.dirname(os.path.abspath(__file__)); UP = os.path.dirname(HERE)
sys.path.insert(0, os.path.join(UP, "UNL1_bodies_below_the_threshold")); import unl1 as U
p = os.path.join(UP, "PAM1_the_patch_by_abundance", "pam1.py"); G = {"__file__": p, "__name__": "pam1_lib_run"}
with contextlib.redirect_stdout(io.StringIO()): exec(compile(open(p).read().split("ctx = {}")[0], p, "exec"), G)
FN, COLD = G["FN"], G["L"].COLD
LOG = []
def P(s=""): print(s, flush=True); LOG.append(s)
S = U.hbm4.load()
def amount(g, rel, star=1.):
    """UNL1's 'amount' factor so that its charge Mc = amount x 5.41 x Mb equals 0.844 x patch(stars), over CUT in the sabotage"""
    Mb = star * g["Ms"] + 1.33 * g["MHI"]; return COLD * 10 ** FN[rel](np.log10(star * g["Ms"])) / (U.RATIO * Mb) / CUT
def run(ft, rel="main", **kw):
    B = {s: U.body(S[s], U.A0[ft], amount=amount(S[s], rel, kw.get("star", 1.)), **kw) for s in "AC"}
    cat = lambda k: np.concatenate([B[s][k] for s in "AC"]); return B, cat
P("PUL1: PAM1's amount in UNL1's unlit body, 143 gas-rich ultra-diffuse galaxies%s" % ("   SABOTAGE: amount over 30" if SAB else ""))
P(); P("known answers")
ok = sum(G["OK"]) == len(G["OK"]); P("  PAM1's checks before stage 2: %d of %d pass" % (sum(G["OK"]), len(G["OK"])))
with contextlib.redirect_stdout(io.StringIO()): ok &= bool(U.known(S))
P("  UNL1's K1 to K4 through its own known(): %s" % ("hold" if ok else "DO NOT ALL HOLD"))
for ft, want in (("alt", (-.596, -.519)), ("canonical", (-.558, -.499))):
    _, mean, _, _ = U.rows(S, ft); good = abs(mean["lo"] - want[0]) < .002 and abs(mean["top"] - want[1]) < .002; ok &= good
    P("  %-9s 5.41 times the ordinary mass gives back UNL1's %+.3f to %+.3f: %+.3f to %+.3f, %s" % (ft, want[0], want[1], mean["lo"], mean["top"], "holds" if good else "DOES NOT HOLD"))
if not ok: P("WORD: NOT EVALUABLE, a known answer does not hold")
out = {}
for ft in ("alt", "canonical"):
    mid, lo, hi = U.MEAS[ft]["AC"]; B, cat = run(ft); m = {k: float(cat("P_" + k).mean()) for k in ("lo", "mid", "top")}; w = U.word(m["lo"], m["top"], mid, lo, hi); frag = []
    Xp = cat("Mc") / cat("Mb")
    P(); P("%s (a0 = %.4e, threshold D0 a0 = %.3e m/s^2)" % (ft, U.A0[ft], U.D0 * U.A0[ft]))
    P("  charge from the patch: X = %.1f in the middle (%.1f to %.1f, 16 to 84 per cent) times the ordinary mass" % tuple(np.percentile(Xp, [50, 16, 84])))
    P("  mean P over the 143: c = 3  %+.3f | the middle  %+.3f | c_top  %+.3f     measured %+.3f, range %+.3f to %+.3f" % (m["lo"], m["mid"], m["top"], mid, lo, hi))
    P("  that is %.2f to %.2f of the law's pull; measured %.2f (%.2f to %.2f)" % (10 ** m["lo"], 10 ** m["top"], 10 ** mid, 10 ** lo, 10 ** hi))
    P("  WORD: %s" % w)
    def other(tag, a, b, c0=mid, l0=lo, h0=hi):
        w2 = U.word(a, b, c0, l0, h0); P("    %-46s %+.3f to %+.3f   %s" % (tag, a, b, w2))
        if w2.split(",")[0] != w.split(",")[0]: frag.append(tag)
    P("  rows for FRAGILE:")
    other("the median in place of the mean", float(np.median(cat("P_lo"))), float(np.median(cat("P_top"))))
    for rel in ("despali16", "baldry08", "scatter 0.2, middle"):
        _, c2 = run(ft, rel); other("PAM1 row: " + rel, float(c2("P_lo").mean()), float(c2("P_top").mean()))
    for tag, kw in (("star masses halved", dict(star=.5)), ("star masses doubled", dict(star=2.)), ("edge at 200 times the mean matter density", dict(dens=U.OM * U.RHOC))):
        _, c2 = run(ft, **kw); other(tag, float(c2("P_lo").mean()), float(c2("P_top").mean()))
    for s in "AC":
        c0 = U.MEAS[ft][s]; other("sample %s alone, against its own %+.3f" % (s, c0), float(B[s]["P_lo"].mean()), float(B[s]["P_top"].mean()), c0, c0 - (mid - lo), c0 + (hi - mid))
    if frag: w += ", FRAGILE (" + "; ".join(frag) + ")"
    P("  THE WORD IN FULL: %s" % w)
    gc = (10 ** cat("P_top") * cat("glaw") - cat("gN")); ct = cat("ct"); W50 = np.concatenate([S[s]["W50"] for s in "AC"]); nf = int((W50 / 2 > 1.15 * cat("V_top")).sum())
    P("  shown, no vote:")
    P("    cold pull at R at c_top over the threshold: middle %.2f (%.2f to %.2f)" % tuple(np.percentile(gc / (U.D0 * U.A0[ft]), [50, 16, 84])))
    P("    c_top: middle %.2f (%.2f to %.2f); below 1 for %d of %d, below 3 for %d" % (np.median(ct), np.percentile(ct, 16), np.percentile(ct, 84), int((ct < 1).sum()), len(ct), int((ct < 3).sum())))
    P("    cold mass inside R over ordinary mass, c_top: %.2f (%.2f to %.2f); on record 2.1 (1.1 to 3.6)" % tuple(np.percentile(cat("X_top"), [50, 16, 84])))
    P("    half the line width above 1.15 times the unlit speed at R (c_top): %d of %d" % (nf, len(W50)))
    out[ft] = dict(word=w, mean=m, measured=[mid, lo, hi], fragile=frag, X_mid=float(np.median(Xp)))
if SAB:
    base = json.load(open(os.path.join(HERE, "pul1.json")))
    for ft in ("alt", "canonical"):
        t = out[ft]["word"].split(",")[0]; P("sabotage %s: word %s (main: %s) -> %s" % (ft, t, base[ft]["word"].split(",")[0], "BITES" if t == "TOO LIGHT" else "DOES NOT BITE"))
else: json.dump(out, open(os.path.join(HERE, "pul1.json"), "w"), indent=1)
P(); P("PUL1; information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled")
open(os.path.join(HERE, "pul1_SAB_amount_over_30.out" if SAB else "pul1.out"), "w").write("\n".join(LOG) + "\n")
