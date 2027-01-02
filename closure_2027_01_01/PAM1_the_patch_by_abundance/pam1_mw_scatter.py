"""PAM1 addendum 2: stars 6.08e10 over their own ordinary mass, and the Milky Way as one draw from the scatter of patches at fixed stars.
Information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import io, contextlib, math, os, warnings
import numpy as np
warnings.filterwarnings("ignore")
HERE = os.path.dirname(os.path.abspath(__file__)); p = os.path.join(HERE, "pam1.py"); G = {"__file__": p, "__name__": "pam1_lib_run"}
with contextlib.redirect_stdout(io.StringIO()): exec(compile(open(p).read().split("ctx = {}")[0], p, "exec"), G)
L, FN, MB, cold, A0, DN, rsc = G["L"], G["FN"], G["MB"], G["cold"], G["A0"], G["DN"], G["rsc"]
def P(s=""): print(s, flush=True)
P("PAM1 addendum 2 (shown beside the stage 2 word)")
P("  known answers of pam1.py's own code, rerun here: %d of %d pass" % (sum(G["OK"]), len(G["OK"])))
Q = np.linspace(.0005, .9995, 2000)
READ = {"corrected (1.24 +- 0.19, 221.6 kpc)": (1.24, .19, 221.6), "uncorrected (1.50 +- 0.19, 236.1 kpc)": (1.50, .19, 221.6 * (1.50 / 1.24) ** (1 / 3.))}
for ms in (5.4e10, 6.08e10):
    Mo = MB - 5.4e10 + ms; lgs = math.log10(ms)
    lq = L.patch_at_stars([lgs], DN["tinker08"], rsc, .2, tuple(Q))[0]; Xq = L.X_of(None, lq, Mo)
    P("\nstars %.2e, ordinary %.3e: X main (no scatter) %.1f; with 0.2 dex scatter: middle %.1f, 16 to 84 per cent %.1f to %.1f, 2.5 per cent %.1f" % (ms, Mo, float(L.X_of(None, FN["main"](lgs), Mo)), np.interp(.5, Q, Xq), np.interp(.16, Q, Xq), np.interp(.84, Q, Xq), np.interp(.025, Q, Xq)))
    for f in ("alt", "canonical"):
        for lab, (M, e, r) in READ.items():
            cap = float(cold(Mo, r, A0[f])) / Mo; lo, hi = (M - 2 * e) * 1e12 / Mo - 1, min((M + 2 * e) * 1e12 / Mo - 1, cap)
            ins = float(np.mean((Xq >= lo) & (Xq <= hi))); qt = float(np.interp(hi, Xq, Q)) if Xq[0] <= hi else 0.
            xm = float(L.X_of(None, FN["main"](lgs), Mo))
            P("  %-9s %-40s window X %.1f to %.1f (law's cap %.0f) | main row %s | share of the spread inside %.3f, top crossed at the %.3f quantile -> %s" % (f, lab, lo, hi, cap, "PASSES" if lo <= xm <= hi else "FAILS", ins, qt, "CONSISTENT" if ins >= .05 else "FAILS"))
P("\nPAM1 addendum 2; information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled")
