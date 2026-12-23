"""CNL1 blind, check estimator: per ring of distance a binned Poisson fit of a normal spread plus a flat floor within 1500 km/s; each width becomes a need by the same Jeans table. kappa = 1/2, 5.41 and L* are FITTED; footings never pooled.
python3 -W ignore -B blind_second.py sim|sky -> blind_second_<mode>.out/.json (sim first; sky uses its planted ratios)"""
from blind_lib import *; import blind_worlds as bw
RG = np.array([30., 75, 130, 200, 300]); BV = np.arange(0, 1501, 50.); SG = np.geomspace(50, 900, 90); mid = .5 * (BV[1:] + BV[:-1]); _c = np.array([erf(BV / s / np.sqrt(2)) for s in SG]); PG = np.diff(_c, axis=1) / _c[:, -1:]; PF = np.full(len(mid), 1 / len(mid)); FR = np.linspace(.02, .995, 50); MIX = FR[None, :, None] * PG[:, None] + (1 - FR)[None, :, None] * PF; LMX = np.log(MIX)
def fit(h):
    """width of greatest likelihood for histogram(s) h [draw, bin], share of the floor free"""
    L = np.einsum("db,sfb->dsf", h, LMX).max(2); k = L.argmax(1); k = np.clip(k, 1, len(SG) - 2); r = np.arange(len(h)); a, b, c = L[r, k - 1], L[r, k], L[r, k + 1]; d = np.where(a - 2 * b + c < 0, .5 * (a - c) / (a - 2 * b + c), 0); return SG[k] * np.exp(np.clip(d, -1, 1) * np.log(SG[1] / SG[0]))
def second(P, tabs, nd=60, seed=3, irs=None):
    W = np.vstack([np.ones((1, P.nh), "f4"), draws(P.nh, nd, seed)]); out = dict(sd=[], need={f: [] for f in tabs}); one = np.ones((1, P.nh)); ir = []
    for g in range(3): n, b = counts(P, np.flatnonzero(GROUP == g), one); ir.append(fit_rs(n[0], b[0], .5))
    for q in range(NR):
        sd, L = [], {f: [] for f in tabs}
        for a in range(4):
            m = np.flatnonzero((P.rg == q) & (P.R >= RG[a]) & (P.R < RG[a + 1]) & (P.v < 1500))
            if len(m) < 15: sd.append(None); continue
            b = np.minimum((P.v[m] / 50).astype(int), len(mid) - 1); H = np.array([np.bincount(b, w[P.h[m]], len(mid)) for w in W]); s = fit(H); e = np.std(np.log(s[1:])); sd.append([float(s[0]), float(e)])
            for f, T in tabs.items():
                S = np.array([np.log(np.exp(width(T, ir[GROUP[q]], P.lm[m] + n / np.log(10), P.R[m])).mean()) for n in NG]); L[f].append((np.interp(np.log(s), S, NG), 1 / np.interp(np.log(s[0]), S, np.gradient(NG, S)) ** 2 / max(e, .03) ** 2))
        out["sd"].append(sd)
        for f in tabs:
            if not L[f]: out["need"][f].append(None); continue
            w = np.array([x[1] for x in L[f]]); y = (np.array([x[0] for x in L[f]]) * w[:, None]).sum(0) / w.sum(); lo, hi = np.percentile(y[1:], [16, 84]); out["need"][f].append([float(np.exp(y[0])), float(np.hypot((hi - lo) / 2, .05))])
    return out
if __name__ == "__main__":
    mode = sys.argv[1]; OUT = []; J = {}; tabs = {f: table(f) for f in FT}
    def Q(s): print(s, flush=True); OUT.append(s)
    n = lambda r, f: " ".join(f"{a[0]:7.2f}" if a else "      -" for a in r["need"][f]); e = lambda r, f: " ".join(f"{a[1]:5.2f}" if a else "    -" for a in r["need"][f])
    if mode == "sim":
        for cl in (2, 1):
            S = bw.load(cl)
            for arm in ("fresh", "catalogue"):
                r = second(bw.build(S, arm), tabs, 20); J[f"{arm}|{cl}|halos"] = r["need"]; Q(f"{arm} class {cl} ordinary halos: need canonical {n(r, 'canonical')} | alt {n(r, 'alt')}")
                for f in FT: v, M, _, _ = bw.plant(S, f, cl); P = bw.build(bw.recount(S, v), arm); r = second(P, {f: tabs[f]}, 20); t = bw.truth(P, M); ra = [a[0] / b if a else None for a, b in zip(r["need"][f], t)]; J[f"{arm}|{cl}|{f}"] = ra; Q(f"{arm} class {cl} law planted {f}: found {n(r, f)} RATIO {' '.join(f'{a:.2f}' for a in ra)}")
    else:
        import blind_sky as bs; Z = bs.sky(); B = json.load(open(os.path.join(HERE, "blind_second_sim.json")))
        for arm in ("fresh", "catalogue"):
            for cl in (2, 1):
                r = second(bs.make(Z, cl, arm), tabs, 200); J[f"{arm}|{cl}"] = r; Q(f"\n{arm} class {cl}: widths per ring (rows = rungs) " + " / ".join(",".join(f"{a[0]:.0f}" if a else "-" for a in s) for s in r["sd"]))
                for f in FT: ra = np.array(B[f"{arm}|{cl}|{f}"]); c = [a[0] / max(b, 1) if a else None for a, b in zip(r["need"][f], ra)]; Q(f"  {f:9s} need raw {n(r, f)} | err ln {e(r, f)} | planted ratio off {' '.join(f'{a:7.2f}' if a else '      -' for a in c)}")
    json.dump(J, open(os.path.join(HERE, f"blind_second_{mode}.json"), "w"), indent=1); open(os.path.join(HERE, f"blind_second_{mode}.out"), "w").write("\n".join(OUT) + "\n")
