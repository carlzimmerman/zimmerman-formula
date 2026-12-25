"""Before the real pairs: the teacher on made-up skies. Scatter of what it explains, and planted trends.  python3 -B testC.py -> testC.out"""
from learn import *
for f in FOOTS:
    T = Teach(f); K = {l: Kind(l, f) for l in WIDE}; print(f, "teaching pairs", len(T.D), "properties", len(T.which), "columns", len(T.col), flush=True); B = T.fit(data()); eT = {l: max(K[l].base("strong").std(ddof=1), boots(K[l], "strong", sky(l)[0], 60).std(ddof=1)) for l in WIDE}; w = join({l: 0 for l in WIDE}, eT)[1]
    ex = lambda B, g=None: sum(w[l] * (T.pred(l, B, g)[:, K[l].weak[:0]].sum(1) + (T.pred(l, B, g) @ (K[l].w["strong"][0] / K[l].w["strong"][0].sum() - K[l].w["strong"][1] / K[l].w["strong"][1].sum()))) for l in WIDE)
    print("  what all groups explain in Newton skies: mean %+.4f, scatter %.4f" % (ex(B).mean(), ex(B).std(ddof=1))); BB = T.fit(data("B_" + f)); print("  in the law's skies: mean %+.4f" % ex(BB).mean())
    for i, g in enumerate(GROUPS): b = T.fit(data(), [i]); print("  group %-24s alone: scatter %.4f" % (g, ex(b).std(ddof=1)))
    for nm, j in (("clash size", -1), ("RUWE bright", 9), ("ln distance", 5), ("ln error", 6), ("excess bright (squared)", 2)):
        V = data(rows=slice(0, 16)); d = {}
        for q, l in list(V):
            for who, key in ((l if q == "mid" else CL[l], (q, l)),) + (((l, ("strong", l)),) if q == "mid" else ()):
                h = np.concatenate([feats(who)[x] for x in GROUPS], 1)[:, j]; a, b = T.kn[j][0], T.kn[j][-1]; h = (np.clip(np.where(np.isfinite(h), h, a), a, b) - a) / (b - a); h = h ** 2 if "sq" in nm else h; d[key] = -.15 * h
            V[q, l] = V[q, l] + d[q, l]
        P = ex(T.fit(V)) - ex(B[:16]); tru = sum(w[l] * (d["strong", l] @ (K[l].w["strong"][0] / K[l].w["strong"][0].sum() - K[l].w["strong"][1] / K[l].w["strong"][1].sum())) for l in WIDE); rms = np.mean([np.corrcoef((T.pred(l, T.fit(V)) - T.pred(l, B[:16])).mean(0)[K[l].strong], d["strong", l][K[l].strong])[0, 1] for l in WIDE]); sl = np.mean([np.polyfit(d["strong", l][K[l].strong], (T.pred(l, T.fit(V)) - T.pred(l, B[:16])).mean(0)[K[l].strong], 1)[0] for l in WIDE])
        print("  planted trend in %-26s true contrast %+.4f, taught %+.4f; slope of taught against planted %.2f, correlation %.2f" % (nm, tru, P.mean(), sl, rms), flush=True)
