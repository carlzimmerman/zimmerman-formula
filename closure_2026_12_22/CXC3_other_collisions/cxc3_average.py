"""CXC3, extra without a vote (DEPARTURES.md D7): the clock's AVERAGE lens lag over gas lag, as a slope over all looks weighted by time, against the published average over 30 systems.
  python3 -B cxc3_average.py -> cxc3_average.out.  Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import sys; sys.dont_write_bytecode = True
import numpy as np, cxc3_grid as G
LG = []; P = lambda s="": (print(s, flush=True), LG.append(s)); WB = {0.: .02, .15: .16, .3: .33, .45: .49}
def slope(runs, sm=1, gmin=0.):
    a = b = lo = tt = 0.; each = []
    for o in runs:
        F = o["F"]; keep = (F[:, 3] < 2) & (F[:, 21] > .99); F = F[keep]
        if len(F) < 3: continue
        t = F[:, 0]; w = np.gradient(t) * WB[round(o["b"], 2)]; g = np.r_[F[:, 5], F[:, 13]]; x = np.r_[F[:, 6 + sm], F[:, 14 + sm]]; w = np.r_[w, w] / max(t[-1] - t[0], 1e-9); q = g >= gmin
        a += (w * x * g)[q].sum(); b += (w * g * g)[q].sum(); lo += (w * (x <= .29 * g))[q & (g >= .05)].sum(); tt += w[q & (g >= .05)].sum(); each.append((w * x * g)[q].sum() / max((w * g * g)[q].sum(), 1e-12))
    return (a / b, lo / tt, np.min(each), np.max(each), len(each)) if b else (np.nan,) * 5
if __name__ == "__main__":
    C, B = G.load(), G.load("bodies"); P("slope of the lens lag against the gas lag, looks weighted by time (each run counts once, times the chance of its offset); in brackets the share of the time with a lag of at most 0.29 of the gas lag; then the smallest and largest single run"); P("measured, 72 pieces of 30 systems: -0.04 +- 0.07 (Harvey et al. 2015); at most 0.23 to 0.29 at 95 per cent after the corrections of Wittman et al. 2018\n")
    for lab, S in (("clock", C), ("bodies that pass", B)):
        for R in sorted({o["R"] for o in S}):
            r = [];
            for v in sorted({o["vf"] for o in S}): z = slope([o for o in S if o["R"] == R and o["vf"] == v]); r.append("start x%g: %.2f (%.2f; %.2f to %.2f, %d)" % (v, *z))
            P("%-17s R %.1f  %s" % (lab, R, "; ".join(r)))
    P(); o = {R: slope([o for o in C if o["R"] == R and o["vf"] < 1.6]) for R in sorted({o["R"] for o in C})}; b = {R: slope([o for o in B if o["R"] == R and o["vf"] < 1.6]) for R in sorted({o["R"] for o in B})}
    for R, z in o.items(): P("ordinary falls (start speeds 1 and 1.5), clock, R %.1f: %.2f, that is %.1f errors from -0.04 +- 0.07; maps smoothed by 50 and 150 kpc: %.2f and %.2f; gas lag at least 100 kpc: %.2f" % (R, z[0], (z[0] + .04) / .07, slope([q for q in C if q["R"] == R and q["vf"] < 1.6], 0)[0], slope([q for q in C if q["R"] == R and q["vf"] < 1.6], 2)[0], slope([q for q in C if q["R"] == R and q["vf"] < 1.6], 1, .1)[0]))
    for R, z in b.items(): P("ordinary falls, bodies that pass, R %.1f: %.2f, %.1f errors" % (R, z[0], (z[0] + .04) / .07))
    P("\nCXC3; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"); open(G.HERE + "/cxc3_average.out", "w").write("\n".join(LG) + "\n")
