"""SAC1, before the rules: what can the marks see? A made-up library galaxy gets the discs' own spread of colour and marks (weights turned until every mark's spread at one colour is the discs'), with the discs' errors.
Slopes: extra log10 star mass per unit of r light for each mark left over at one colour. Share seen = part of the hidden star-mass spread at one colour that the marks catch. Levers: if place moved ONE hidden thing (dust, metals, age, a late cut in star making, a burst), how much of the star-mass error would the marks show? No crowding used. -> sac1_reach.out, sac1_slopes.json"""
import json; from sac1_k import *; OUT.clear()
ERR = dict(gr=.02, rz=.02, dn=.03, hd=.95, rw=.06); LIBS = dict(main={}, nocut=dict(quench=0, burst=0), littledust=dict(taumax=.5), muchdust=dict(taumax=3.), poor=dict(zhi=-.2), rich=dict(zlo=-.3), bursts=dict(burst=1.))
def rake(m, D, names, rounds=30):
    """weights that give the library the discs' spread of colour and of every mark at one colour"""
    Xd = base(D.gr); w = np.ones(len(m["gr"])); eg = np.quantile(D.gr, np.linspace(0, 1, 16)); eg[0], eg[-1] = -9, 9; dl = {n: left(D[n].values, Xd)[0] for n in names}; ed = {n: np.r_[-99, np.quantile(dl[n], np.linspace(0, 1, 11)[1:-1]), 99] for n in names}; ig = np.digitize(m["gr"], eg) - 1; inside = (m["gr"] > D.gr.quantile(.005)) & (m["gr"] < D.gr.quantile(.995)); w = w * inside; X = base(m["gr"])
    for _ in range(rounds):
        h = np.bincount(ig, w, 15); w = w * (len(w) / 15 / np.maximum(h, 1e-9))[ig]
        for n in names:
            r = left(m[n], X, w)[0]; i = np.digitize(r, ed[n]) - 1; h = np.bincount(i, w, 10); w = w * np.clip(h.sum() / 10 / np.maximum(h, 1e-9), .2, 5)[i]
    w = np.minimum(w, 30 * np.median(w[w > 0])); return w / w.sum()
def learn(lib, D, marks, seed=2, n=40000):
    m = models(n=n, seed=seed, **LIBS[lib]) if isinstance(lib, str) else lib; rng = np.random.default_rng(seed + 9); o = {k: m[k] + (ERR[k] * rng.standard_normal(len(m[k])) if k in ERR else 0) for k in m}; w = rake(o, D, marks); X = base(o["gr"]); s = np.sqrt(w); R = np.stack([left(o[k], X, w)[0] for k in marks], 1); y, by = left(o["ml"], X, w, 9.); b = np.linalg.lstsq(R * s[:, None], y * s, rcond=None)[0]; tot, lef = np.average(y ** 2, weights=w) ** .5, np.average((y - R @ b) ** 2, weights=w) ** .5; lv = {}
    for k, u in dict(dust=o["tv"], metals=o["met"], age=o["age"], cut=1 - o["fq"], burst=np.log10(np.maximum(o["fb"], 1e-3))).items(): u = left(u, X, w, 9.)[0]; su = np.average(u ** 2, weights=w) ** .5; c = np.average(y * u, weights=w) / su; lv[k] = (c, float(np.average((R @ b) * u, weights=w) / su / c) if abs(c) > .005 else np.nan, [float(np.average(R[:, i] * u, weights=w) / su) for i in range(len(marks))])
    return dict(marks=list(marks), slopes=list(map(float, b)), colour=list(map(float, by)), share=float(1 - (lef / tot) ** 2), hidden=float(tot), left=float(lef), neff=float(1 / (w ** 2).sum()), levers={k: [float(a), float(c)] for k, (a, c, _) in lv.items()}, shifts={k: v[2] for k, v in lv.items()}, spreads={k: [float(np.average(R[:, i] ** 2, weights=w) ** .5), float(np.std(left(D[k].values, base(D.gr))[0]))] for i, k in enumerate(marks)})
if __name__ == "__main__":
    t = pd.concat([q.m for q in discs()[0]], ignore_index=True); D = t[t.spec & t.phot & t.wise].reset_index(drop=True); say(f"discs with spectrum, colours and WISE {len(D)}; with spectrum and colours {(t.spec & t.phot).sum()}; with colours {t.phot.sum()} of {len(t)}"); res = {}
    for lib in LIBS:
        m = models(n=40000, seed=2, **LIBS[lib])
        for mk, marks in MARKS.items():
            if lib != "main" and mk in ("age", "spectra"): continue
            r = learn(m, D, marks); res[f"{lib}|{mk}"] = r; say(f"{lib:10s} {mk:8s} slopes " + " ".join(f"{n} {v:+.3f}" for n, v in zip(marks, r["slopes"])) + f" | hidden {r['hidden']:.3f} left {r['left']:.3f} SEES {r['share']:.2f} | levers, dex per spread and share seen: " + " ".join(f"{k} {a:+.3f} {c:.2f};" for k, (a, c) in r["levers"].items()) + f" | n {r['neff']:.0f}")
            if mk == "wise": say("      spread at one colour, library / discs: " + ", ".join(f"{k} {a:.3f}/{b:.3f}" for k, (a, b) in r["spreads"].items()))
    json.dump(res, open(os.path.join(HERE, "sac1_slopes.json"), "w"), indent=1); open(os.path.join(HERE, "sac1_reach.out"), "w").write("\n".join(OUT) + "\nNo crowding used. Adopts nothing. kappa = 1/2 FITTED; not theory closed.\n")
