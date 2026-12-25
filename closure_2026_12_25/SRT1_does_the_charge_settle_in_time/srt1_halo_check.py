"""SRT1: the theory's own halos with rarer touches (srt1_halos.py) beside the simple rule of srt1.py. No measured speed is read.
python3 -W ignore -B srt1_halo_check.py      Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, math; sys.dont_write_bytecode = True; HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import srt1_size as C, numpy as np; L10, OUT = np.log10, []; BS = os.path.join(HERE, "..", "..", "_external_data", "srt1"); NS = (1, 10, 30, 100, 0)
def P(s=""): print(s, flush=True); OUT.append(s)
tag = lambda n: "none" if n == 0 else "1over%g" % n
def load(f, M, n):
    p = "%s/%s_%g_%s.npz" % (BS, f, M, tag(n)); return np.load(p) if os.path.exists(p) else None
def smooth(x, y, at, w=.12): k = np.exp(-.5 * ((L10(x)[None] - L10(at)[:, None]) / w) ** 2); return (k * y[None]).sum(1) / k.sum(1)
def main():
    P("Miss in pull (dex) of the theory's halos against the law, read at 0.5, 1, 1.5, 2 and 3 middle disc edges: the radius where the charge's settling time by its own rate is 0.44 Gyr is the middle disc edge"); fit = []
    for f, a0 in C.A0.items():
        for M in (1e9, 1e10, 1e11):  # the run at the own rate is the yardstick; where it is not in yet, the law itself
            z1 = load(f, M, 1); Z1 = [q for q in (load(f, M, n) for n in NS) if q is not None]
            if not Z1: continue
            r = np.geomspace(1, 300, 600); t = C.clocks(4.30091e-6 * M / r, r, a0)[0]["MEET"]; edge = np.interp(.44, t, r); at = edge * np.array([.5, 1, 1.5, 2, 3]); at = at[at < .9 * Z1[0]["R"]]; tt = np.interp(at, r, t); sh = np.interp(at, r, C.clocks(4.30091e-6 * M / r, r, a0)[1])
            P(f"\n{f}, {M:g} Msun: middle edge {edge:.1f} kpc; radii {np.round(at, 1)} kpc; own settling time {np.round(tt, 2)} Gyr; charge's share of the pull {np.round(sh, 2)}")
            for n in NS:
                z = load(f, M, n)
                if z is None: continue
                y = smooth(z["rr"], z["d"], at); P(f"   touches {'none' if n == 0 else '1/%g' % n:6s}: seen " + " ".join(f"{v:+.3f}" for v in y) + ("" if n == 1 else "   rule " + " ".join(f"{v:+.3f}" for v in L10(1 - C.DEEP * sh * (1 if n == 0 else np.exp(-C.AGE / (n * tt)))))) + f"   (whole halo: worst {z['worst']:+.3f})")
                base = 0. if z1 is None else smooth(z1["rr"], z1["d"], at); lost = (1 - 10 ** (y - base)) / sh; fit += [(f, M, n, float(a), float(b), float(s)) for a, b, s in zip(tt, lost, sh)]
    F = np.array([(n, t, l) for _, _, n, t, l, _ in fit]); P("\nPart of the charge's pull that is lost, against settling time over 10 Gyr (own rate slowed n times)")
    x = np.where(F[:, 0] > 0, F[:, 0] * F[:, 1] / 10., np.inf)
    for a, b in ((0, .03), (.03, .1), (.1, .2), (.2, .4), (.4, .8), (.8, 1.6), (1.6, 4), (4, 1e9), (np.inf, None)):
        k = np.isinf(x) if b is None else (x >= a) & (x < b) & np.isfinite(x)
        if k.any(): q = F[k, 2]; P(f"   {'never touching' if b is None else '%g to %g' % (a, b):16s}: {np.median(q):+.2f} ({q.min():+.2f} to {q.max():+.2f}, {k.sum()} places)" + ("" if b is None else f"; rule: {C.DEEP * np.exp(-C.AGE / 10 / np.median(x[k])):.2f}"))
    P("\nThe rule's two numbers, set here: pull lost = DEEP x share x exp(-AGE / (n t)). Root mean square miss in pull (dex) at 0.35 to 2 middle edges, canonical runs with rarer or no touches"); rows = []
    for M in (1e9, 1e10, 1e11):
        for n in (10, 30, 100, 0):
            z = load("canonical", M, n)
            if z is None: continue
            r = np.geomspace(1, 300, 600); c = C.clocks(4.30091e-6 * M / r, r, C.A0["canonical"]); t = c[0]["MEET"]; at = np.interp(.44, t, r) * np.array([.35, .5, .7, 1, 1.5, 2]); at = at[at < .9 * z["R"]]; rows += [(n, a, b, d) for a, b, d in zip(np.interp(at, r, t), smooth(z["rr"], z["d"], at), np.interp(at, r, c[1]))]
    n, t, y, sh = np.array(rows).T; g = [(float(np.sqrt(np.mean((L10(1 - d * sh * np.where(n > 0, np.exp(-A / (np.maximum(n, 1e-9) * t)), 1)) - y) ** 2))), A, d) for A in (2, 3, 4, 5, 7, 10) for d in (.46, .5, .54, .58, .62, .66)]; b = min(g); P("   best: AGE %g Gyr, DEEP %.2f, miss %.3f; along AGE with its best DEEP: " % (b[1], b[2], b[0]) + ", ".join("%g: %.2f, %.3f" % (A, *min((q[0], q[2]) for q in g if q[1] == A)[::-1]) for A in (2, 3, 4, 5, 7, 10)))
    P("SRT1; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"); open(os.path.join(HERE, "srt1_halo_check.out"), "w").write("\n".join(OUT) + "\n")
if __name__ == "__main__": main()
