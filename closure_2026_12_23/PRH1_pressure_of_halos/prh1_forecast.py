"""PRH1 forecast and method check, before the sky's signal is read: the two simulated universes at full size (their S is the zero point), then as noisy as the sky (light errors from the cross signal, as many pairs as the sky has). Truth: 1, and 0.7 planted by raising the light.
python3 -B prh1_forecast.py um|tng [option] -> forecast_<name>.out"""
import json; from prh1_fit import *
def skyneff():
    p = W + "/neff.json"
    if not os.path.exists(p):
        S = skyset(); np.save(W + "/share.npy", shares(S)); o = []
        for a in ALL: r = reduce(S, a); H = r["H"].sum(0)[:, :int(VM[a] / 40)]; L = r["L"].sum(0); o.append(dict(neff=float(H.sum() ** 2 / r["H2"].sum(0)[:, :int(VM[a] / 40)].sum()), e=(np.sqrt(L[5]) / L[2]).tolist(), hosts=r["nh"], companions=r["np"], pairs=r["pairs"]))
        json.dump(o, open(p, "w"))
    return json.load(open(p))
if __name__ == "__main__":
    nm = sys.argv[1]; NE = skyneff(); B = boxset(nm, np.load(W + "/share.npy")); LOG = []; out = {}
    def say(s): P(s); LOG.append(s)
    say(f"{nm}: S read where the truth is 1; box error = jackknife over 48 cells times sqrt 3; then trials as noisy as the sky")
    for a in ALL:
        r = reduce(B, a); e = np.array(NE[a]["e"]); b = jack(r, e=e); rng = np.random.default_rng(a); H = r["H"].sum(0); T = {}
        for tr in (1., .7):
            t = []
            for i in range(25):
                q = dict(r, H=None); h = rng.poisson(H / H.sum() * NE[a]["neff"]).astype(float); q.update(H=h[None], H2=h[None], N=r["N"].sum(0)[None], N2=r["N2"].sum(0)[None], L=r["L"].sum(0)[None]); t.append(solve(q, None, MAIN, b["q"], Y=b["Y"] / tr + e * rng.normal(size=11), e=e)["lnS"])
            T[tr] = np.array(t)
        out[a] = dict(lnS=float(b["lnS"]), err=b["err"] * 3 ** .5, sky=float(T[1.].std(ddof=1)), bias=float(T[1.].mean() - b["lnS"]), planted=float(np.exp(T[.7].mean() - b["lnS"])), logM=float(np.log10(b["M"])))
        say(f"class {a} ({EB[a]} to {EB[a + 1]}): S0 {np.exp(b['lnS']):.3f} +- {out[a]['err'] * np.exp(b['lnS']):.3f}; log M {np.log10(b['M']):.2f}; light S/N {np.sqrt(((b['Y'] / e)[1:9] ** 2).sum()):.0f}; error of ln S on the sky {out[a]['sky']:.3f}; mean of trials less S0 {out[a]['bias']:+.3f}; planted 0.7 read as {out[a]['planted']:.3f}; {time.time() - T0:.0f} s")
    json.dump(out, open(os.path.join(HERE, f"forecast_{nm}.json"), "w"), indent=1); open(os.path.join(HERE, f"forecast_{nm}.out"), "w").write("\n".join(LOG) + "\n")
