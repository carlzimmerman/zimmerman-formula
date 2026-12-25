"""After the fact: which is biased, the line fit or the half-peak width? Lines of known V sin i laid on real line-free stretches of sample A's
own spectra at the real source's flux; read by the line fit and by a half-peak width (RAW10's, the way surveys do). No law, no D."""
import warnings; warnings.filterwarnings("ignore")
import sys, math, numpy as np, hbm1_lib as L
sys.argv = ["x", "none"]; src = open("hbm1_controls.py").read().split('if sys.argv[1] == "plant":')[0]; exec(src)
rg = np.random.default_rng(4242); A = L.sample_A(); pr = np.exp(-.5 * ((L.SG - 8.5) / 1.) ** 2)[None, :, None]; out = []; LLs = []
for rep in range(4):
    for r in A:
        st = stretch(r, rg)
        if st is None: continue
        c0, kk = st; sig, rt, a = rg.normal(8.5, 1), rg.uniform(.02, .8), float(np.clip(rg.normal(0, .25), -.6, .6)); sig = float(np.clip(sig, 4, 12)); u = 10 ** rg.uniform(.9, 1.7)
        W50 = float(np.interp(math.log10(u), L.LU, L.bil(L.F50A, sig, rt))); sn = r["snc"] / math.sqrt(W50)
        if sn + rg.standard_normal() < 6.5: continue                                                   # found or not, as the survey does
        x = math.log10(u); i = int((x - L.LU[0]) / L.DLU); fi = (x - L.LU[i]) / L.DLU; T = 0
        for ii, wi in ((i, 1 - fi), (i + 1, fi)): T = T + wi * (bilv(np.moveaxis(L.TA0[ii], 2, 0), sig, rt) + a * bilv(np.moveaxis(L.TA1[ii], 2, 0), sig, rt))
        keep = (np.abs(r["v"] - r["cz"]) > 300) & np.isfinite(r["f"]); v = r["v"][keep]; y = r["f"][keep] + r["S"] * 1e3 * np.interp(v - c0 - rg.normal(0, 8), L.VG, T / T.sum(), left=0, right=0)
        l = L.line_like(v, y, r["rms"], c0); m = L.M.measure_spec(v, y, c0); w = m.get("W50", np.nan) if m.get("ok") else np.nan
        out.append((u, sig, W50, w, sn)); LLs.append(l)
LL = L.up(np.maximum(np.array(LLs), -60)); o = np.array(out); g = np.isfinite(o[:, 3]) & (o[:, 3] > 5)
k = np.exp(-.5 * ((L.SF - 8.5) / 1.) ** 2); k /= k.sum()
Lline = np.einsum("s,strj->rj", k, np.exp(LL).transpose(0, 1, 2, 3)) if False else np.tensordot(k, np.exp(LL), axes=(0, 0)).mean(0)          # J x u, averaged over turbulence and rise
tab = L.F50A; e = np.maximum(.05 * o[:, 3], 8 * 5.3 ** .5 * o[:, 2] ** .5 / o[:, 4] / 2)                                                      # width error: survey-like, by signal to noise
Lw = np.zeros_like(Lline)
for a_, wt in enumerate(k): Lw += wt * np.exp(-.5 * ((np.where(g, o[:, 3], 50)[:, None, None] - tab[a_].T[None]) / e[:, None, None]) ** 2).mean(2)
B = np.linspace(-.6, .6, 241)
def pop(Lk, sel):
    """common shift b of 2 log V sin i that makes the true values most likely, all lines together (as the population fit uses them); its error"""
    lt = np.log10(o[sel, 0]); x = np.clip((lt[:, None] + B[None] / 2 - L.LU[0]) / L.DLU, 0, len(L.LU) - 1.001); i = x.astype(int); f = x - i; r = np.arange(len(lt))[:, None]; Z = np.log(np.maximum(Lk[sel][r, i] * (1 - f) + Lk[sel][r, i + 1] * f, 1e-6)); t = Z.sum(0); p = np.exp(t - t.max()); p /= p.sum(); m = (p * B).sum(); return m, ((p * (B - m) ** 2).sum()) ** .5
print(f"{len(o)} fake lines of known V sin i on real noise, {g.sum()} with a half-peak width. Common error of 2 log V sin i when all lines are used together:")
bins = [("all", np.ones(len(o), bool))] + [(f"signal to noise {lo}-{hi}", (o[:, 4] >= lo) & (o[:, 4] < hi)) for lo, hi in ((0, 10), (10, 14), (14, 99))] + [(f"true W50 {lo}-{hi}", (o[:, 2] >= lo) & (o[:, 2] < hi)) for lo, hi in ((0, 35), (35, 50), (50, 80), (80, 400))]
for n, s_ in bins:
    s_ = s_ & g; a1, b1 = pop(Lline, s_); a2, b2 = pop(Lw, s_); print(f"  {n:24s} n {s_.sum():3d}  line fit {a1:+.3f} +- {b1:.3f}   half-peak width {a2:+.3f} +- {b2:.3f}   raw width read/true, 2 log: {np.median(2*np.log10(o[s_,3]/o[s_,2])):+.3f}")
