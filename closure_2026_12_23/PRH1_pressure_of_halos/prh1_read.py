"""PRH1 step 5 (FROZEN_CRITERIA.md, 8f86f6a066, AMENDMENT_A1.md): zero point from the simulated universes, then the sky, once.
python3 -B -W ignore prh1_read.py zero   S0 for every variant -> zero.json, prh1_zero.out
python3 -B -W ignore prh1_read.py sky    the reading -> prh1_sky.json, prh1_sky.out
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED."""
import json; from concurrent.futures import ProcessPoolExecutor; from scipy.stats import chi2 as CH2; from prh1_fit import *; from prh1_forecast import skyneff
VAR = dict(main={}, rin100=dict(rin=100.), rout1=dict(rout=1.), conc30=dict(sc=.30), inner=dict(rv=.7)); LOG = []; NE = skyneff(); FC = {n: json.load(open(os.path.join(HERE, f"forecast_{n}.json"))) for n in ("um", "tng")}
def say(s): P(s); LOG.append(s)
wof = lambda S: 2 / 3 * (S - 1) / (2 - S)
def zjob(a):
    nm, tag, noise, ext, keep, lo, hi = a; sh = np.load(W + "/share.npy").copy(); sh[:, :lo] = 0; sh[:, hi:] = 0; sh /= np.maximum(sh.sum(1), 1e-9)[:, None]; B = boxset(nm, sh, noise, ext, keep); o = {}
    for c in ALL: r = reduce(B, c); o[c] = {v: float(solve(r if v != "inner" else reduce(B, c, dict(MAIN, **q)), None, dict(MAIN, **q), e=np.array(NE[c]["e"]))["lnS"]) for v, q in (VAR if tag == "base" else dict(main={})).items()}
    return nm, tag, o
def zero():
    J = [(n, t, *q) for n in ("um", "tng") for t, q in dict(base=(.12, 1.6, 1., 0, 5), noise20=(.2, 1.6, 1., 0, 5), ext13=(.12, 1.3, 1., 0, 5), ext20=(.12, 2., 1., 0, 5), near=(.12, 1.6, 1., 0, 2), far=(.12, 1.6, 1., 2, 5), lost5=(.12, 1.6, .5, 0, 5)).items() if not (n == "tng" and t == "lost5")]
    with ProcessPoolExecutor(4) as e: R = list(e.map(zjob, J))
    Z = {}
    for n, t, o in R: Z.setdefault(n, {})[t] = o; say(f"{n:4s} {t:8s} S0 by class " + " ".join(f"{np.exp(o[c]['main']):.3f}" for c in ALL) + ("" if t != "base" else "".join(f" | {v} " + " ".join(f"{np.exp(o[c][v]):.3f}" for c in ALL) for v in VAR if v != "main")))
    json.dump(Z, open(HERE + "/zero.json", "w"), indent=1); open(HERE + "/prh1_zero.out", "w").write("\n".join(LOG) + "\n")
_S = {}
def sjob(a):
    part, src, v, c, half, J = a; o = dict(MAIN, src=src, **dict(VAR, boost=dict(boost=True))[v]); k = (part, src)
    if k not in _S: _S[k] = skyset(part, o)
    S = _S[k]; sel = None if half is None else (S["q"] < 2) if half == "near" else (S["q"] >= 2); r = reduce(S, c, o, sel); b = jack(r, o) if J else solve(r, None, o); use = (RED[:-1] >= o["rin"]) & (RED[1:] <= RC[c] * o["rout"]); L = r["L"].sum(0)
    return dict(key=(part, src, v, c, half), lnS=float(b["lnS"]), err=float(b.get("err", 0)), M=float(b["M"]), conc=float(b["c"]), x2=float(b["x2"]), nr=b["nr"], Y=b["Y"].tolist(), e=b["e"].tolist(), x=(L[1] / L[2]).tolist(), rnd=(L[3] / L[4]).tolist(), use=use.tolist(), s2=b["s2"].tolist(), mix=float(b["q"][1]), hosts=r["nh"], comp=r["np"], pairs=r["pairs"], boost=((L[2] / L[4]) / (L[2, 8:].sum() / L[4, 8:].sum())).tolist(), nu=[float(x) for x in b["nu"]], H=r["H"].sum(0).tolist())
if __name__ == "__main__":
    if sys.argv[1] == "zero": zero(); sys.exit()
    Z = json.load(open(HERE + "/zero.json")); assert not os.path.exists(HERE + "/prh1_sky.json"), "read once"
    z0 = lambda n, v="main", t="base": np.array([Z[n][t][str(c)][v if t == "base" else "main"] for c in ALL]); zp = lambda v="main", t="base": .5 * (z0("um", v, t) + z0("tng", v, t))
    J = [("both", "", v, c, None, v == "main") for v in (*VAR, "boost") for c in ALL] + [(p, "", "main", c, None, True) for p in ("kids", "decade") for c in ALL] + [("both", "near", "main", c, None, False) for c in ALL] + [("both", "", "main", c, h, True) for h in ("near", "far") for c in ALL]
    with ProcessPoolExecutor(5) as e: R = {tuple(r["key"]): r for r in e.map(sjob, J)}
    json.dump([dict(r, key=list(k)) for k, r in R.items()], open(HERE + "/prh1_sky.json", "w")); g = lambda k, p="both", s="", v="main", h=None: np.array([R[(p, s, v, c, h)][k] for c in ALL]); eb = np.array([.5 * np.hypot(FC["um"][str(c)]["err"], FC["tng"][str(c)]["err"]) for c in ALL]); er = np.hypot(g("err"), eb); hd = .5 * (z0("um") - z0("tng"))
    def joint(l, e, use=np.ones(5, bool)): w = use / e ** 2; return (w * l).sum() / w.sum(), w.sum() ** -.5, w / w.sum()
    m, s, wt = joint(g("lnS") - zp(), er); sh = {"noise 0.20": (wt * (zp(t="noise20") - zp())).sum(), "halos cut at 1.3": (wt * (zp(t="ext13") - zp())).sum(), "at 2.0": (wt * (zp(t="ext20") - zp())).sum(), "half of the lost": (wt * .5 * (z0("um", t="lost5") - z0("um"))).sum()}; rm = np.sqrt(np.mean(np.array(list(sh.values())) ** 2)); cm = np.sqrt((wt * hd).sum() ** 2 + .05 ** 2 + rm ** 2); T = np.hypot(s, cm); hw = lambda m, T: (wof(np.exp(m)), (wof(np.exp(m + T)) - wof(np.exp(m - T))) / 2)
    for c in ALL: r = R[("both", "", "main", c, None)]; say(f"class {EB[c]} to {EB[c + 1]}: hosts {r['hosts']}, companions {r['comp']:.0f}; light: log M {np.log10(r['M']):.2f}, c {r['conc']:.1f}, chi2 {r['x2']:.1f} of {r['nr']}, p {CH2.sf(r['x2'], r['nr'] - 1):.3f}; S sky {np.exp(r['lnS']):.3f} +- {np.exp(r['lnS']) * r['err']:.3f}; S0 {np.exp(z0('um')[c]):.3f} / {np.exp(z0('tng')[c]):.3f}; S' {np.exp(r['lnS'] - zp()[c]):.3f} +- {np.exp(r['lnS'] - zp()[c]) * er[c]:.3f} (chance), w {hw(r['lnS'] - zp()[c], er[c])[0]:+.3f} +- {hw(r['lnS'] - zp()[c], er[c])[1]:.3f}; spread light asks for {np.sqrt(r['s2']).round(0).tolist()}, mixture {r['mix']:.2f}; own light rings {np.round(np.array(r['Y'])[r['use']], 1).tolist()} +- {np.round(np.array(r['e'])[r['use']], 1).tolist()}")
    wj, E = hw(m, T); say(f"common error of ln S': half box difference {(wt * hd).sum():+.3f}, light scale 0.05, options " + ", ".join(f"{k} {v:+.3f}" for k, v in sh.items()) + f" (rms {rm:.3f}) -> {cm:.3f}"); say(f"JOINT ln S' = {m:+.3f} +- {s:.3f} (chance) +- {cm:.3f} (common); S' = {np.exp(m):.3f} +- {np.exp(m) * T:.3f}; w = {wj:+.3f} +- {E:.3f}; weights {np.round(wt, 2).tolist()}")
    lm = np.log10(g("M")); et = np.hypot(er, np.std(hd, ddof=1)); w = 1 / et ** 2; xb = (w * lm).sum() / w.sum(); y = g("lnS") - zp(); sl = (w * (lm - xb) * y).sum() / (w * (lm - xb) ** 2).sum(); es = (w * (lm - xb) ** 2).sum() ** -.5; say(f"slope of ln S' per dex of halo mass {sl:+.3f} +- {es:.3f} -> {'TREND' if abs(sl) >= 3 * es else 'NO TREND'}")
    pt = {p: joint(g("lnS", p) - zp(), np.hypot(g("err", p), eb))[:2] for p in ("kids", "decade")}; pd = {p: joint(g("lnS", p) - zp(), g("err", p))[:2] for p in pt}; say("sky by sky: " + "; ".join(f"{p} ln S' {v[0]:+.3f} +- {v[1]:.3f}, classes " + " ".join(f"{np.exp(x):.2f}" for x in g("lnS", p) - zp()) for p, v in pt.items()))
    def word(m, T, same=True): w, E = hw(m, T); q = abs(w) / E; return "PRESSURE SEEN" if q >= 3 and same else "HINT OF PRESSURE" if q >= 2 else "NO PRESSURE SEEN" if E <= .10 else "CANNOT TELL"
    same = np.sign(pt["kids"][0]) == np.sign(pt["decade"][0]) == np.sign(m); W0 = word(m, T, same); V = {}
    for v in ("rin100", "rout1", "conc30", "inner"): V[v] = joint(g("lnS", v=v) - zp(v), er)[0]
    V["sources 0.2 behind"] = joint(g("lnS", s="near") - zp(), er)[0]; V["surplus of sources corrected"] = joint(g("lnS", v="boost") - zp(), er)[0]; V["UniverseMachine alone"] = joint(g("lnS") - z0("um"), er)[0]; V["TNG300 alone"] = joint(g("lnS") - z0("tng"), er)[0]; V["without 11.2 to 11.5"] = joint(g("lnS") - zp(), er, np.arange(5) != 2)[0]
    HF = {h: joint(g("lnS", h=h) - zp(t=h), np.hypot(g("err", h=h), eb)) for h in ("near", "far")}; Vw = {k: word(x, T, same) for k, x in V.items()}; [Vw.__setitem__(f"redshift {h}", word(x[0], np.hypot(x[1], cm), same)) for h, x in HF.items()]; [V.__setitem__(f"redshift {h}", x[0]) for h, x in HF.items()]
    for k in V: say(f"   {k}: ln S' {V[k]:+.3f}, w {wof(np.exp(V[k])):+.3f} -> {Vw[k]}")
    X_ = np.array([[(x / e) for x, e in zip(R[("both", "", "main", c, None)]["x"], R[("both", "", "main", c, None)]["e"])][1:9] for c in ALL]); p1 = CH2.sf((X_ ** 2).sum(), 40); rr = np.concatenate([(np.array(R[("both", "", "main", c, None)]["rnd"]) / np.array(R[("both", "", "main", c, None)]["e"]))[R[("both", "", "main", c, None)]["use"]] for c in ALL]); p3 = [CH2.sf(R[("both", "", "main", c, None)]["x2"], R[("both", "", "main", c, None)]["nr"] - 1) for c in ALL]; d4 = (pd["kids"][0] - pd["decade"][0]) / np.hypot(pd["kids"][1], pd["decade"][1]); C = [p1 > .01, np.sqrt((rr ** 2).mean()) < 1 / 3, min(p3) > .001, abs(d4) < 2.5]
    say(f"checks: 1 cross chi2 {(X_ ** 2).sum():.1f} of 40, p {p1:.3f} {C[0]}; 2 random points rms {np.sqrt((rr ** 2).mean()):.2f} of the error {C[1]}; 3 smallest p of the light fits {min(p3):.4f} {C[2]}; 4 KiDS less DECADE {d4:+.2f} errors {C[3]}")
    say(f"WORD: {W0 if all(C[:3]) else 'CANNOT TELL'}{', FRAGILE' if (len(set(Vw.values()) | {W0}) > 1 or not C[3]) else ', not fragile'}"); open(HERE + "/prh1_sky.out", "w").write("\n".join(LOG) + "\n")
