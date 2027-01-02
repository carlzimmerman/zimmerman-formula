"""PAM1 addendum 1: the Milky Way row against VIR1's mass without the correction for the Large Magellanic Cloud.
Shown, not a vote. Runs pam1.py's own code up to its stage 2 fields (relations, known answers, layout B), then reads every row's X
against a window built the page's way. Information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import io, contextlib, math, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); p = os.path.join(HERE, "pam1.py"); G = {"__file__": p, "__name__": "pam1_lib_run"}
src = open(p).read().split("ctx = {}")[0]
with contextlib.redirect_stdout(io.StringIO()): exec(compile(src, p, "exec"), G)
L, FN, MB, cold, A0 = G["L"], G["FN"], G["MB"], G["cold"], G["A0"]
OK = []
def P(s=""): print(s, flush=True)
def check(s, good): OK.append(bool(good)); P("  %s  %s" % ("PASS" if good else "FAIL", s))
P("PAM1 addendum 1: the Milky Way without the correction for the Large Magellanic Cloud (shown, not a vote)")
P("  known answers of pam1.py's own code, rerun here: %d of %d pass" % (sum(G["OK"]), len(G["OK"])))
def mass(X, r, f): return MB + np.minimum(X * MB, cold(MB, r, A0[f]))          # layout B: X times ordinary, at most the law's cold mass inside r
def window(M, e, r, f, k=2.):
    xs = np.arange(0., 60., .001); m = np.array([float(mass(x, r, f)) for x in xs[::100]]); m = np.interp(xs, xs[::100], m)
    ok = (m >= (M - k * e) * 1e12) & (m <= (M + k * e) * 1e12); return (float(xs[ok][0]), float(xs[ok][-1])) if ok.any() else (np.nan, np.nan)
R0 = 221.6; R1 = R0 * (1.50 / 1.24) ** (1 / 3.)
for f in ("alt", "canonical"):
    P("\n%s: law's cold mass inside %.1f kpc %.3e (X %.1f), inside %.1f kpc %.3e (X %.1f)" % (f, R0, float(cold(MB, R0, A0[f])), float(cold(MB, R0, A0[f])) / MB, R1, float(cold(MB, R1, A0[f])), float(cold(MB, R1, A0[f])) / MB))
    w0 = window(1.24, .19, R0, f); check("%s: 1.24 +- 0.19e12 at %.1f kpc gives the page's window %.2f to %.2f (11.9 to 23.2)" % (f, R0, *w0), abs(w0[0] - 11.9) < .1 and abs(w0[1] - 23.2) < .1)
    w1 = window(1.50, .19, R1, f); check("%s: 1.50 +- 0.19e12 at %.1f kpc gives %.2f to %.2f (CAN1: 15.8 to 27.1)" % (f, R1, *w1), abs(w1[0] - 15.8) < .1 and abs(w1[1] - 27.1) < .1)
    w2 = window(1.50, math.hypot(.19, .08 * 1.50), R1, f); P("  shown: 1.50 +- 0.225 (8 per cent scatter added): %.2f to %.2f" % w2)
    rows = [(k, float(L.X_of(None, FN[k](math.log10(5.4e10)), MB))) for k in ("main", "despali16", "baldry08", "scatter 0.2, middle", "scatter 0.2, lower 16 per cent")]
    rows.append(("main, stars 6.08e10", float(L.X_of(None, FN["main"](math.log10(6.08e10)), MB))))
    for k, x in rows:
        wd = lambda w: "PASSES" if w[0] <= x <= w[1] else "FAILS"
        P("  %-32s X %5.1f | with the correction (%.1f to %.1f) %-6s | without (%.1f to %.1f) %-6s, margin to the top %+.1f | without, 0.225 (%.1f to %.1f) %s" % (k, x, *w0, wd(w0), *w1, wd(w1), w1[1] - x, *w2, wd(w2)))
    m = float(mass(rows[0][1], R1, f)) / 1e12; P("  main row's mass inside %.1f kpc: %.3fe12, %+.2f errors from 1.50 (0.19); with the correction %+.2f errors from 1.24" % (R1, m, (m - 1.50) / .19, (float(mass(rows[0][1], R0, f)) / 1e12 - 1.24) / .19))
P("\n%d of %d checks pass" % (sum(OK), len(OK)))
P("PAM1 addendum 1; information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled")
