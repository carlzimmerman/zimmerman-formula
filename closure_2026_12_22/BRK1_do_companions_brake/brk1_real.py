#!/usr/bin/env python3
"""BRK1 step 5: companions by star mass and ring round lone galaxies on the sky (WFI5's library and weights), and the fit. python3 -W ignore -B brk1_real.py hosts | sky | fit [row number ...] | words. Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled, none enters."""
import os, sys, json, pickle; sys.dont_write_bytecode = True; import numpy as np; import brk1_model as B, brk1_fit as F
X, HERE = B.X, B.HERE; NB = 200; LB = np.arange(10.6, 11.701, .05); LIGHT = [-.33, -.23, -.47]
def load(): return pickle.load(open(os.path.join(X, "sky.pkl"), "rb"))
def cells(H, u, wh, f0=False, nb=NB, seed=1):
    """net companions per host [draw, class, companion bin, ring] and the hosts' weight by star mass"""
    import brk1_box as b; c = np.digitize(H["lm"], B.MB) - 1; rng = np.random.default_rng(seed); M = np.vstack([np.ones(len(u)), rng.poisson(1., (nb, len(u)))]) * u * wh; k = u[H["I"]] & (np.abs(H["dv"]) < 1500); I = H["I"][k]; rg = b.L.ringof(H["R"][k]); cb = np.digitize(H["lmj"][k], b.CB) - 1; q = (rg >= 0) & (cb >= 0) & (cb < B.NC); I, rg, cb, w = I[q], rg[q], cb[q], H["w"][k][q]
    key = c[I] * B.NC * 6 + cb * 6 + rg; N = np.array([np.bincount(key, w * m[I], 3 * B.NC * 6) for m in M]).reshape(-1, 3, B.NC, 6); W = np.array([np.bincount(c, m, 3) for m in M]); return (N[..., :5] - N[..., 5:] * B.AR) / W[:, :, None, None], np.histogram(H["lm"], LB, weights=M[0])[0], [int(((c == i) & u).sum()) for i in range(3)]
def skycounts(o):
    S = load(); N, E, mix, nh = [], [], {}, []
    for s in B.SM:
        H = S[s]; u = H[o.get("iso", "iso")].copy()
        if o.get("red") is not None: u &= H["red"] == o["red"]
        n, m, h = cells(H, u, H["wh"] if o.get("hw", True) else np.ones(len(u))); N.append(n[0]); E.append(n[1:].std(0)); mix[s] = m; nh.append(h)
    return np.array(N), np.array(E), mix, nh
ROWS = [("main", {}), ("model constant 0.44", dict(fy=.44)), ("model constant 1.0", dict(fy=1.)), ("tides half", dict(tag="_A05")), ("tides 1.5 times", dict(tag="_A15")), ("lost at 0.006 of the mass", dict(tag="_d006")), ("lost at 0.05 of the mass", dict(tag="_d05")), ("area 2600", dict(box="um2600")), ("area 3000", dict(box="um3000")), ("hosts not weighted", dict(hw=False)), ("from 60 kpc", dict(r0=1)), ("from 100 kpc", dict(r0=2)), ("no companions above 10.9", dict(cmax=4)), ("common errors 15 per cent", dict(corr=.15)), ("Simba", dict(box="simba", o=0., fy=.63)),
        ("(no word) red hosts", dict(red=True)), ("(no word) blue hosts", dict(red=False)), ("(no word) near sample", dict(use=0)), ("(no word) far sample", dict(use=1)), ("(no word) deep sample", dict(use=2)), ("(no word) hosts 10.6 to 10.9", dict(cls=0)), ("(no word) hosts 10.9 to 11.2", dict(cls=1)), ("(no word) hosts 11.2 to 11.7", dict(cls=2))]
def chance(r):
    from scipy.stats import chi2; return float(chi2.sf(r["chi2"], max(r["cells"] - 5, 1)))
def dofit(o, floors=(.10, .15, .20, .30)):
    box = B.Box(o.get("box", "um"), o.get("tag", "")); box.fy = o.get("fy", .63); N, e, mix, nh = skycounts(o); hw = {}
    for s in B.SM: i = np.clip(np.digitize(box.P[s]["lm"], LB) - 1, 0, len(LB) - 2); n = np.bincount(i, minlength=len(LB) - 1); hw[s] = (mix[s] / np.maximum(n, 1) * len(i) / max(mix[s].sum(), 1e-9))[i]
    T = F.grid(box, hw); eb = F.boxerr(box, hw); use = np.ones(N.shape, bool)
    if "r0" in o: use[..., :o["r0"]] = False
    if "cmax" in o: use[..., o["cmax"]:, :] = False
    if "use" in o: use[[i for i in range(3) if i != o["use"]]] = False
    if "cls" in o: use[:, [i for i in range(3) if i != o["cls"]]] = False
    for fl in floors:
        r, ok = F.fit(T, N, e, eb, floor=fl, corr=o.get("corr", .07), ofix=o.get("o"), use=use); r["floor"] = fl; r["chance"] = chance(r)
        if r["chance"] >= .01: break
    l, _ = F.fit(T, N, e, eb, floor=r["floor"], corr=o.get("corr", .07), ofix=o.get("o"), use=use, hfix=LIGHT); r["light"] = dict(f=l["f"], two=l["two"], worse=l["low"] - r["low"], best=l["best"], chi2=l["chi2"]); r["hosts"] = nh
    n1 = T[list(F.FG).index(1.), list(F.HG).index(0.)]; r["ratio"] = np.where(ok, N / np.maximum(n1.sum(0), 1e-9), np.nan).round(3).tolist(); r["err"] = np.where(ok, e / np.maximum(n1.sum(0), 1e-9), np.nan).round(3).tolist(); return r
if __name__ == "__main__" and sys.argv[1] == "hosts":                     # numbers of lone hosts only, to give the planted-answer runs the sky's true errors; no companion is counted
    import brk1_box as b
    def f():
        W = b.L.world(); return W, b.L.ptable(W)
    W, P = b.L.cached("world", f); S = {s: b.L.sky(W, P, s) for s in B.SM}
    for s in B.SM: S[s] = {k: v for k, v in S[s].items() if k not in ("T", "NA", "NM")}
    pickle.dump(S, open(os.path.join(X, "sky.pkl"), "wb"), 4); n = {s: [int((S[s]["iso"] & (np.digitize(S[s]["lm"], B.MB) - 1 == i)).sum()) for i in range(3)] for s in B.SM}; json.dump(n, open(os.path.join(X, "sky_hosts.json"), "w")); print("lone hosts by sample and class", n)
if __name__ == "__main__" and sys.argv[1] == "fit":
    for i in ([int(a) for a in sys.argv[2:]] or range(len(ROWS))):
        nm, o = ROWS[i]; r = dofit(o); r["name"] = nm; json.dump(r, open(os.path.join(X, f"fit_{i:02d}.json"), "w")); print(i, nm, "done", flush=True)
if __name__ == "__main__" and sys.argv[1] == "words":
    O = []; P = lambda s="": (print(s), O.append(s)); R = {}
    for i, (nm, o) in enumerate(ROWS):
        p = os.path.join(X, f"fit_{i:02d}.json"); R[nm] = json.load(open(p)) if os.path.exists(p) else None
    P("BRK1: how hard companions are braked, f = 1 for an ordinary halo. DESI against UniverseMachine. Information only; kappa = 1/2, 5.41 and L* FITTED; footings never pooled, none enters\n"); P(f"{'row':30s} {'f':>5s} {'1 error':>12s} {'2 errors':>12s} {'3 errors':>12s} {'chi2/cells':>10s} {'floor':>5s} orphans halos (dex)          worse: none stars x10 | light's halos: worse, f, orphans")
    for nm, r in R.items():
        if r is None: P(f"{nm:30s} not run"); continue
        iv = lambda t: f"{r[t][0]:.2f}-{r[t][1]:.2f}"; P(f"{nm:30s} {r['f']:5.2f} {iv('one'):>12s} {iv('two'):>12s} {iv('three'):>12s} {r['chi2']:5.0f}/{r['cells']:<4d} {r['floor']:5.2f} {r['best'][0]:5.1f}   {str([round(h, 2) for h in r['best'][1]]):22s} {r['zero']:9.0f} {r['stars']:5.0f} {r['stars10']:4.0f} | {r['light']['worse']:5.0f} {r['light']['f']:5.2f} {r['light']['best'][0]:4.1f}")
    m = R["main"]; g = [(n, r) for n, r in R.items() if r is not None and not n.startswith("(")]; no = lambda r: min(r["zero"], r["stars"], r["stars10"]); bad = m["chance"] < .01
    w1 = "CANNOT TELL" if bad else "BRAKING SEEN" + ("" if all(no(r) >= 25 for _, r in g) else " [FRAGILE: " + ", ".join(n for n, r in g if no(r) < 25) + "]") if no(m) >= 25 else "NO BRAKING SEEN" if no(m) < 4 else "CANNOT TELL"
    t = lambda r, one: "LIKE AN ORDINARY HALO" if .67 <= r["f"] <= 1.5 and all(.5 <= q["f"] <= 2 for _, q in one) else "WEAKER" if r["three"][1] < .7 and all(q["f"] < .7 for _, q in one) else "HARDER" if r["three"][0] > 1.4 and all(q["f"] > 1.4 for _, q in one) else "CANNOT TELL"
    L_ = m["light"]["worse"]; P(f"\nWORD 1: {w1}\nWORD 2: {'CANNOT TELL' if bad else t(m, g)} (main fit alone: {t(m, [('main', m)])}; rows' best f from {min(r['f'] for _, r in g):.2f} to {max(r['f'] for _, r in g):.2f})\nWORD 3: {'CANNOT TELL' if bad else 'IT CAN' if L_ < 9 else 'IT CANNOT' if L_ >= 25 else 'CANNOT TELL'} (light's halos worse by {L_:.0f}, at f = {m['light']['f']:.2f})")
    N = np.array(m["ratio"], float); E = np.array(m["err"], float); P("\nSky over the simulation at f = 1, all orphans, halos as they are; rings 30 to 60, 100, 150, 250, 500 kpc; by companion's star mass")
    for si, s in enumerate(B.SM):
        for c, a in enumerate(("10.6-10.9", "10.9-11.2", "11.2-11.7")):
            for b, k in enumerate(("9.5-10.0", "10.0-10.3", "10.3-10.6", "10.6-10.9", "10.9-11.5")):
                if np.isfinite(N[si, c, b]).any(): P(f"  {s:5s} hosts {a} companions {k}: " + "  ".join("   -       " if not np.isfinite(x) else f"{x:.2f}+-{y:.2f}" for x, y in zip(N[si, c, b], E[si, c, b])))
    open(os.path.join(HERE, "brk1_real.out"), "w").write("\n".join(O) + "\n"); json.dump(R, open(os.path.join(HERE, "brk1_real.json"), "w"))
