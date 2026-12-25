"""LTG1 limit, no measured speed: how much of the gas CAN be late, disc by disc, if stars need gas to be born?
The kindest history for late gas: gas jumped up in one step T billion years ago and star birth jumped with it (birth rate as gas to the power N; N = 1 is kindest). Before and after the jump both are steady. Then the disc's own rate over its star mass fixes the size of the jump:
   star mass / (rate now x (1 - .43)) = T + (12.5 - T) x (gas before / gas now)^N
The charge knows only of the ordinary mass that was there before the jump. No free number but T; the star-mass scale is what matters, so three are shown.
python3 -W ignore -B ltg1_limit.py     Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys; sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); import ltg1_size as Z; S, L10, EXT, A0 = Z.S, Z.L10, Z.EXT, Z.A0; import numpy as np; OUT = []; Q = 4.30091e-6
def P(s=""): print(s, flush=True); OUT.append(s)
def step(ss, T, N=1., gs=None):
    """stars then / now and gas then / now, for log(rate / star mass per year). A disc that made its stars faster than today's pace had more gas before; a disc too young for the step has none. gs = gas over stars now: then no disc had more ordinary mass before than now (no gas thrown out)"""
    s = 10. ** (-ss - 9) / (1 - Z.BACK); s = np.maximum(s, T); so, go = 1 - T / s, np.minimum(((s - T) / (Z.T0 - T)) ** (1 / N), 30.); return so, go if gs is None else np.minimum(go, 1 + (1 - so) / gs)
if __name__ == "__main__":
    p, _ = Z.rule(); W = np.load(os.path.join(EXT, "ltg1_widths.npz")); D = S.get(); C = np.load(os.path.join(EXT, "ltg1_curves.npz")); k = S.sets(D)["ALL"] & np.isfinite(C["gr"]); G = S.sub(D, k); gr = C["gr"][k]; c = np.searchsorted(G["id"], np.arange(len(gr) + 1)); e = c[1:] - 1
    f = np.isfinite(W["ls"]); r = 1.1 * 10 ** (.506 * (W["mg"] - S.A.HE) - 3.293) / 2; m = L10(10 ** G["ms"] + 10 ** G["mg"]); x = G["mg"] - G["ms"] - S.A.mid(np.clip(m, 8.5, 11.5))
    sam = {"1,082 line-width discs, own fitted rate": (W["ms"][f], W["mg"][f], W["x"][f], W["mb"][f], (W["ls"] - W["ms"])[f], (1.12 * Q * 10 ** W["ms"] / r)[f], (1.28 * Q * 10 ** W["mg"] / r)[f], r[f], None),
           "8,523 line-width discs, rate from colour": (W["ms"], W["mg"], W["x"], W["mb"], p[0] + p[1] * (W["gr"] - .5) + p[2] * (W["ms"] - 10), 1.12 * Q * 10 ** W["ms"] / r, 1.28 * Q * 10 ** W["mg"] / r, r, None),
           "288 measured curves, rate from colour": (G["ms"], G["mg"], x, m, p[0] + p[1] * (gr - .5) + p[2] * (G["ms"] - 10), G["st"][e], G["gs"][e], G["r"][e], G["src"])}
    for ft, a0 in A0.items():
        for lab, (ms, mg, xx, mb, ss, st, gs, rr, src) in sam.items():
            hi, lo = xx > np.percentile(xx, 67), xx < np.percentile(xx, 33); beta = (lambda y: S.A.beta(y, xx, mb)) if src is None else (lambda y: S.robust(S.design(mb, xx, xx, src, False), y)[0][-1]); P(f"\n{ft}, {lab}; middle years of star birth at today's pace, gas-rich third: {np.median((10. ** (-ss - 9) / (1 - Z.BACK))[hi]):.1f} billion, gas-poor third {np.median((10. ** (-ss - 9) / (1 - Z.BACK))[lo]):.1f}. Wanted: slope on gas share {'-0.055' if src is not None else '-0.06, or -0.01 to -0.06 after LWT1'}")
            P("  %-66s | %s" % ("star masses taken for the ages", " | ".join(f"T = {T}: gas then/now (rich third; all), slope" for T in (1, 2, 3, 5))))
            for w, d in (("as the rates' own catalogue (0.3 lighter)", .3), ("as listed", 0.), ("as weighed by motion (0.2 heavier)", -.2)):
                for N, free in (((1., 0), (1.4, 0), (1., 1)) if d == .3 else ((1., 0),)):
                    o = []
                    for T in (1, 2, 3, 5): so, go = step(ss + d, T, N, None if free else 10 ** (mg - ms)); y = Z.dv(st, gs, rr, a0, so, go); o.append(f"{np.median(go[hi]):.2f} ({(10 ** mg * go).sum() / (10 ** mg).sum():.2f}), {beta(y):+.3f}")
                    P("  %-66s | %s" % (w + (", birth as gas^1.4" if N > 1 else ", gas may be thrown out" if free else ""), " | ".join(o)))
    P("\nPublished, for comparison (stacked 21-cm light): the hydrogen density of the universe has not changed measurably over the last 2.4 billion years (arXiv 1308.1462) and up to redshift 0.4, 4 billion years ago (1909.05905); a fit over all of it is (1+z)^0.68 (1907.10375).")
    P("Information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"); open(os.path.join(HERE, "ltg1_limit.out"), "w").write("\n".join(OUT) + "\n")
