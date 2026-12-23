"""Step 4: rows. Joined error as in s_main (cubes or shuffles, the larger)."""
from s_lib import *
d, z = load(); st = d.set.values; Y = split(d, z["y"]); C = split(d, z["cube"]); L = split(d, z["lone"]); A = {s: np.ones(len(Y[s]), bool) for s in SETS}
def wise(d):
    ok = d.w1.values > 0; l = np.full(len(d), np.nan); l[ok] = np.log10(d.w1.values[ok]*d.D.values[ok]**2)
    for s in SETS: i = st == s; l[i] += np.nanmedian(d.lms.values[i]-l[i])
    return np.where(ok, l, d.lms.values), ok
if __name__ == "__main__":
    lw, ok = wise(d); mw = np.log10(10**lw + 1.33*10**d.lmhi.values); okw = ok & (mw > 9) & (mw < 11.5)
    print("WISE masses: no light", (~ok).sum(), " out of the mass range", (ok & ~okw).sum(), " scatter to colour masses", {s: round(float(1.4826*np.median(abs(lw-d.lms)[(st==s)&ok])), 3) for s in SETS})
    for foot in A0:
        O = build(d, foot); print("==", foot); sel = lambda v: split(d, v)
        def row(n, o=O, y=Y, i=A, sets=SETS):
            y = {s: np.nan_to_num(y[s]) for s in SETS}; print(show(n, measure({s: o[s] for s in sets}, y, i, C)))
        row("main")
        W5 = build(d, foot, W=np.where(np.isnan(d.W50), d.W20, d.W50)); row("W50 (cf4 has only W20)", W5); row("W50, one + edge only", W5, sets=["one", "edge"])
        W2 = build(d, foot, W=np.where(np.isnan(d.WA20), np.fmax(d.W20, d.W50), d.WA20)); row("set one with the other survey's W20", W2, sets=["one"])
        for s in SETS: row("without "+s, sets=[a for a in SETS if a != s])
        row("snr 15 and up", i=sel(d.snr >= 15)); row("D beyond 60 Mpc", i=sel(d.D > 60)); row("D within 60 Mpc", i=sel(d.D <= 60))
        row("most crowded tenth of each set out", i={s: Y[s] < np.quantile(Y[s], .9) for s in SETS})
        for n, k, m in (("nearer", "yn", "okn"), ("farther", "yf", "okf")):
            i = sel(z[m]); row(f"placebo: counts 25 Mpc {n}", y=sel(z[k]), i=i); row(f"   true counts, the same discs", i=i)
        dw = d.copy(); dw["lms"] = np.where(okw, lw, d.lms); OW = build(dw, foot); row("star masses from WISE light", OW, i=sel(okw)); row("   colour masses, the same discs", i=sel(okw))
