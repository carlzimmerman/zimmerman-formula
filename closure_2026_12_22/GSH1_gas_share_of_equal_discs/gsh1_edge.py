#!/usr/bin/env python3
"""GSH1 addendum A2: does the law's miss at the EDGE of a disc, minus its miss INSIDE the same disc, go with gas share? Tilt cancels, distance nearly.
python3 -B gsh1_edge.py plan | run      plan: SPARC and made-up speeds only; run needs ADDENDUM_A2.md committed
Information only. Adopts nothing; no gate word moves. kappa = 1/2 FITTED; not theory closed."""
import sys, os, csv, json, math, subprocess; sys.dont_write_bytecode = True
import gsh1 as A, apf1_light as LI, numpy as np
P, D, B = A.P, A.D, A.B; HERE = A.HERE; L10 = np.log10; LN = P.LN; S = P.Out(); R = {}; MOD = ("law", "count", "moster", "behroozi", "lensing"); J = json.load(open(os.path.join(HERE, "..", "APF1_apertif_fresh_outer_speeds", "apf1_light.json"))); num = LI.f if hasattr(LI, "f") else P.num
def pick(r, Rd, how):
    """inside: rings from one disc length (or the first ring) to half the last radius; how = 'half' or '1to3'"""
    return (r >= Rd) & (r <= (0.5 * r[-1] if how == "half" else 3 * Rd)) & (r <= r[-1] / 1.5)
def sparc(rough=False):
    G = []
    for n, m in P.meta().items():
        fn = os.path.join(P.DATA, "sparc_data", n + "_rotmod.dat")
        if not os.path.exists(fn) or m["Q"] > 2 or m["inc"] < 30: continue
        d = np.loadtxt(fn, ndmin=2); d = d[(d[:, 0] > 0) & (d[:, 1] > 0)]; r = d[:, 0]; st = 0.5 * d[:, 4] * abs(d[:, 4]) + 0.7 * d[:, 5] * abs(d[:, 5]); gs = d[:, 3] * abs(d[:, 3]); Ms = 0.5 * m["L"]
        if rough:   # as the fresh galaxies are seen: about six rings, stars as one plain disc
            k = np.unique([int(np.argmin(abs(r - a))) for a in np.arange(1, 7) * r[-1] / 6]); r, d, gs = r[k], d[k], gs[k]; st = P.exp_v2(r, Ms, m["Rd"])
        if len(r) >= 3: G.append(dict(n=n, r=r, V=d[:, 1], eV=np.maximum(d[:, 2], 3.3), st=st, gs=gs, Ms=Ms, Mg=1.33 * m["MHI"], Rd=m["Rd"], src="SPARC"))
    return G
def atlas():
    rows = list(csv.DictReader(open(LI.SGA))); L = [LI.light(x) for x in rows]
    for a, x in zip(L, rows): t = LI.f(x["flux_r"]); a["tot"] = L10(t * 10 ** (0.4 * LI.EXT["r"] * LI.f(x["ebv"])) / a["fr"]) if t > 0 and a["fr"] > 0 else float("nan"); a["name"] = x["galaxy"]
    return L
def mk(n, D_, a, r, V, eV, hr, hs, MHI, src):
    kpc = D_ * 1e3 / 206264.8; r = np.array(r) * kpc; gs, _ = P.disc_v2(r, np.array(hr) * kpc, np.array(hs) * 1.33e6, 0.1); Ms = 0.5 * 10 ** (J["fr"]["c0"] + J["fr"]["c1"] * (a["gr"] - 0.6)) * a["fr"] * D_ * D_; Rd = J["size"]["k"] * a["a50"] * kpc; return dict(n=n, r=r, V=np.array(V), eV=np.maximum(np.where(np.array(eV) > 0, eV, 0.1 * np.array(V)), 3.3), st=P.exp_v2(r, Ms, Rd), gs=gs, Ms=Ms, Mg=1.33 * MHI, Rd=Rd, src=src, tot=a["tot"])
def apertif(L):
    T = P.fresh(say=lambda s: S(s)); g = {q["AWES"]: q for q in P.tsv(os.path.join(P.FR, "galaxies.tsv"))}; K, H, G = {}, {}, []; n_ = P.num
    for q in P.tsv(os.path.join(P.FR, "kinem.tsv")): K.setdefault(q["AWES"], []).append((n_(q["rad-arcsec"]), n_(q["Vcirc"]), n_(q["e_Vcirc"])))
    for q in P.tsv(os.path.join(P.FR, "density.tsv")): H.setdefault(q["AWES"], []).append((n_(q["rad-arcsec"]), max(n_(q["SigmaHI"]), 0.0)))
    d26 = np.array([a["d26"] for a in L]); ra, de = np.array([a["ra"] for a in L]), np.array([a["dec"] for a in L])
    for n, Ms0 in zip(T["n"], T["Ms"]):
        q = g[n]; s = np.hypot((ra - n_(q["RAJ2000"])) * math.cos(math.radians(n_(q["DEJ2000"]))), de - n_(q["DEJ2000"])) * 3600; near = [j for j in np.where(s < np.maximum(20, 0.25 * d26 * 60))[0] if not (L[j]["z"] > 0 and abs(L[j]["z"] * 299792.458 - n_(q["Vsyskin"])) > 600)]; a = L[max(near, key=lambda j: d26[j])]
        k = sorted(u for u in K[n] if u[1] > 0); h = sorted(u for u in H[n] if u[1] == u[1]); D_ = n_(q["Dcf4-1"])
        if a["a50"] > 0: G.append(mk(n, D_, a, *zip(*k), *zip(*h), 1e9 * n_(q["MHI"]), "Apertif")); assert abs(G[-1]["Ms"] / Ms0 - 1) < 1e-6
    return G
def wallaby(L):
    F = os.path.join(B.REPO, "_external_data", "wrb1"); lst = lambda s: np.array([P.num(a) for a in s.split(",")]); best, src, G = {}, {}, []; rd = lambda f: csv.DictReader(open(os.path.join(F, f)))
    for f in ("AS102.wallaby_pilot_dr1_kinmodel_cat_v01.csv", "AS102.wallaby_pdr2_kinematic_models_v01.csv"): best.update({r["name"]: r for r in rd(f)})
    for f in ("AS102.wallaby_pilot_dr1_sourcefind_cat_v01.csv", "AS102.wallaby_pdr2_sourcecatalogue_v01.csv"): src.update({r["name"]: r for r in rd(f)})
    sp = {LI.key(n) for n in P.meta()}; ra, de = np.array([a["ra"] for a in L]), np.array([a["dec"] for a in L])
    for n, r in sorted(best.items()):
        if not (P.num(r["qflag_model"]) <= 1 and 35 <= P.num(r["inc_model"]) <= 80): continue
        x, v = lst(r["rad"]), lst(r["vrot_model"]); ev = np.hypot(lst(r["e_vrot_model"]), lst(r["e_vrot_model_inc"])); s = np.hypot((ra - P.num(r["ra_model"])) * math.cos(math.radians(P.num(r["dec_model"]))), de - P.num(r["dec_model"])) * 3600; near = [j for j in np.where(s < 60)[0] if not (L[j]["z"] > 0 and abs(L[j]["z"] * 299792.458 - P.num(r["vsys_model"])) > 500)]
        if len(v) < 3 or len(near) != 1 or LI.key(L[near[0]]["name"] or "-") in sp: continue
        a = L[near[0]]; q = src[n]; D_ = P.num(q["dist_h"]); mh = P.num(q.get("log_m_hi_corr") or ""); mh = mh if mh == mh else P.num(q["log_m_hi"]); hr, hs = lst(r["rad_sd"]), lst(r["sd_fo_model"] if "sd_fo_model" in r else r["sd_model"]); k = np.isfinite(hs) & np.isfinite(hr)
        if a["fr"] > 0 and -0.3 < a["gr"] < 1.6 and a["a50"] > 0 and D_ > 0 and mh == mh and k.sum() > 2: G.append(mk(n, D_, a, x, v, ev, hr[k], np.maximum(hs[k], 0), 10 ** mh, "WALLABY"))
    return G
def prep(G, how="half", tot=0.15):
    o = []
    for g in G:
        i = pick(g["r"], g["Rd"], how); mb = L10(g["Ms"] + g["Mg"]); x = L10(g["Mg"] / g["Ms"]) - A.mid(np.clip(mb, 8.5, 11.5))
        if mb >= 9 and i.sum() >= 1 and not abs(g.get("tot", 0.0)) > tot: o.append(dict(g, i=i, mb=mb, x=x))
    return o
def misses(G, m, a0):
    """edge miss and inside miss (middle of its rings), dex in speed"""
    n = [len(g["r"]) for g in G]; c = lambda k: np.concatenate([g[k] for g in G]); e = lambda k: np.repeat([g[k] for g in G], n).astype(float); b = c("st") + c("gs"); y = L10(c("V")) - D.fore(dict(r=c("r"), Ms=e("Ms"), Mg=e("Mg"), st=np.where(b > 1, c("st"), 1.0), gs=np.where(b > 1, c("gs"), 0.0)), m, a0); y = np.split(y, np.cumsum(n)[:-1]); return np.array([[q[-1], np.median(q[g["i"]])] for q, g in zip(y, G)]).T
def slope(y, G, rng, M=300):
    x, mb = np.array([g["x"] for g in G]), np.array([g["mb"] for g in G]); n = len(y); f = lambda w=None: A.beta(y, x, mb, w, 0.5, 5); return f(), (float(np.std([f(np.bincount(rng.integers(0, n, n), minlength=n).astype(float)) for _ in range(M)])) if M else 0.0)
def fake(G, rng, a0, plant=0.0, own=0.03):
    """the law true in these galaxies, or its edge minus inside made to lean by `plant`; then the errors of what is seen: star mass 0.15 dex, gas 0.05, distance 0.07, star size 0.08, each ring's own speed error, a slow warp of 0.03 dex from inside to edge"""
    o = []
    for g in G:
        es, eg, d, er = rng.normal(size=4) * (0.15, 0.05, 0.07, 0.08) if g["src"] != "SPARC" else rng.normal(size=4) * (0.10, 0.05, 0.05, 0.0); r = g["r"] * 10 ** d; Ms = g["Ms"] * 10 ** (es + 2 * d); st = P.exp_v2(r, Ms, g["Rd"] * 10 ** (d + er)); st = g["st"] * 10 ** (es + d) if g["src"] == "SPARC" else st; b = np.maximum(st + g["gs"] * 10 ** (eg + d), 1.0); t = np.clip((r / r[-1] - 0.25) / 0.75, 0, 1); v = P.law(b, r, a0) * 10 ** ((plant * g["x"] + rng.normal() * own) * t); o.append(dict(g, V=np.maximum(v + rng.normal(size=len(r)) * np.minimum(g["eV"], 0.15 * v), 5)))
    return o
def trial(lab, G, rng, M=40):
    for plant in (0.0, -0.06):
        b = [slope(np.diff(misses(fake(G, rng, P.A0["canonical"], plant), "law", P.A0["canonical"])[::-1], axis=0)[0], G, rng, 0)[0] for _ in range(M)]; S(f"  {lab:46s} n {len(G):3d}: planted {plant:+.2f} comes back as {np.mean(b):+.3f}, one sample scatters by {np.std(b):.3f}"); R[f"trial|{lab}|{plant}"] = (float(np.mean(b)), float(np.std(b)))
def report(lab, G, rng, foot=tuple(P.A0)):
    for m, ft in [("law", f) for f in foot] + [(m, "canonical") for m in MOD[1:]]:
        e, i = misses(G, m, P.A0[ft]); o = [slope(y, G, rng) for y in (e - i, e, i)]; R[f"{lab}|{m}|{ft}"] = dict(n=len(G), d=o[0], edge=o[1], inside=o[2], z=o[0][0] / o[0][1], level=(float(np.median(e)), float(np.median(i)))); S(f"  {lab:40s} n {len(G):3d} {m + (' ' + ft if m == 'law' else ''):14s} edge minus inside {o[0][0]:+.3f} +- {o[0][1]:.3f} ({o[0][0] / o[0][1]:+.1f}) | edge {o[1][0]:+.3f} +- {o[1][1]:.3f}, inside {o[2][0]:+.3f} +- {o[2][1]:.3f} | middle miss edge {np.median(e):+.3f}, inside {np.median(i):+.3f}")
def shape(lab, G): q = lambda v: "/".join(f"{a:.1f}" for a in np.percentile(v, (16, 50, 84))); S(f"  {lab:9s} n {len(G):3d}: rings {q([len(g['r']) for g in G])}, inside rings {q([g['i'].sum() for g in G])} at {q([np.median(g['r'][g['i']] / g['Rd']) for g in G])} disc lengths, edge at {q([g['r'][-1] / g['Rd'] for g in G])}; spread of gas share {np.std([g['x'] for g in G]):.2f}")
if __name__ == "__main__" and sys.argv[1:] == ["plan"]:
    rng = np.random.default_rng(3303)
    for how in ("half", "1to3"):
        S(f"inside = {how}")
        for lab, G in (("SPARC, all points", sparc()), ("SPARC as roughly seen as the fresh ones", sparc(True))): G = prep(G, how); shape("SPARC", G); report(lab, G, rng, ("canonical",))
    L = atlas(); FG = dict(Apertif=apertif(L), WALLABY=wallaby(L))
    for how in ("half", "1to3"):
        S(f"fresh galaxies, layout and made-up speeds only; inside = {how}")
        for lab, G in FG.items(): a = prep(G, how, 9); G = prep(G, how); S(f"  {lab}: {len(a) - len(G)} left out for broken light"); shape(lab, G); trial(lab, G, rng)
        trial("both", prep(FG["Apertif"] + FG["WALLABY"], how), rng)
    open(os.path.join(HERE, "gsh1_edge_plan.out"), "w").write("\n".join(S.L) + "\nAdopts nothing. kappa = 1/2 FITTED; not theory closed.\n")
def total(lab, G, rng, m, ft, step=0.5, steps_need=5):
    """slope of edge minus inside with its full error"""
    d = lambda H: (lambda q: q[0] - q[1])(misses(H, m, P.A0[ft])); x, mb = np.array([g["x"] for g in G]), np.array([g["mb"] for g in G]); n = len(G); f = lambda y, w=None: A.beta(y, x, mb, w, step, steps_need); y = d(G); b = f(y); st = float(np.std([f(y, np.bincount(rng.integers(0, n, n), minlength=n).astype(float)) for _ in range(300)]))
    re = lambda g, s=0.0, h=0.0, z=0.0: dict(g, Ms=g["Ms"] * 10 ** s, Mg=g["Mg"] * 10 ** h, gs=g["gs"] * 10 ** h, st=P.exp_v2(g["r"], g["Ms"] * 10 ** s, g["Rd"] * 10 ** z)); sy = [f(d([re(g, **k) for g in G])) - b for k in (dict(s=0.10), dict(h=0.04), dict(z=0.05))]; er = math.sqrt(st ** 2 + sum(a * a for a in sy) + 0.003 ** 2); return dict(n=n, slope=b, err=er, chance=st, shared=sy, z=b / er)
SP = (-0.053, 0.015)
def word(o): gap = abs(o["slope"] - SP[0]) / math.hypot(o["err"], SP[1]); return "DOES NOT REPEAT" if gap > 2 else "REPEATS" if o["z"] <= -2 else "CANNOT TELL"
if __name__ == "__main__" and sys.argv[1:] == ["run"]:
    q = lambda *a: subprocess.run(["git", "-C", HERE, *a], capture_output=True, text=True).stdout.strip(); assert q("log", "-1", "--format=%h", "--", "ADDENDUM_A2.md") and not q("status", "--porcelain", "--", "ADDENDUM_A2.md"), "the addendum is not committed: nothing is run"
    rng = np.random.default_rng(3304); L = atlas(); AP, WA = apertif(L), wallaby(L); inc = {n: i for n, i in zip(*(lambda T: (T["n"], T["inc"]))(P.fresh(say=lambda s: 0)))}
    for g in WA: inc[g["n"]] = None
    ALL = AP + WA; main = prep(ALL); shape("both", main); report("both, chance errors only", main, rng); report("Apertif", prep(AP), rng); report("WALLABY", prep(WA), rng)
    cutring = lambda H: [dict(g, i=k) for g in H for k in [g["i"] & (np.arange(len(g["r"])) > 0)] if k.any()]; far = lambda H: [dict(g, i=k) for g in H for k in [g["i"] & (g["r"] >= 1.5 * g["Rd"])] if k.any()]; less = lambda H: [dict(g, **{k: g[k][:-1] for k in ("r", "V", "eV", "st", "gs")}) for g in H if len(g["r"]) > 3]
    V = dict(e1=("inside one to three disc lengths", prep(ALL, "1to3")), e2=("Apertif alone", prep(AP)), e3=("without the innermost ring", cutring(main)), e4=("no cut on broken light", prep(ALL, tot=99)), e5=("mass steps 0.25", main), e6=("tilt 50 to 75", [g for g in main if g["src"] == "WALLABY" or 50 <= inc[g["n"]] <= 75]), e7=("last ring but one as the edge", prep(less(ALL))), e8=("inside beyond 1.5 disc lengths", far(main)))
    for ft in P.A0:
        o = total("main", main, rng, "law", ft); w = word(o); S(f"[{ft}] LAW: edge minus inside {o['slope']:+.3f} +- {o['err']:.3f} (chance {o['chance']:.3f}, shared {', '.join(f'{a:+.3f}' for a in o['shared'])}), {o['z']:+.1f} errors: {'HOLDS' if abs(o['z']) <= 2 else 'STRAINED' if abs(o['z']) <= 3 else 'BREAKS'}; word {w}"); bad = []; vs = {}
        for k, (t, H) in V.items(): u = total(k, H, rng, "law", ft, 0.25 if k == "e5" else 0.5); vs[k] = dict(u, word=word(u)); bad += [k] * (word(u) != w); S(f"    {k} {t:36s} n {u['n']:3d}: {u['slope']:+.3f} +- {u['err']:.3f} ({u['z']:+.1f}) {word(u)}")
        c = [(SP[0] / SP[1] ** 2 + o["slope"] / o["err"] ** 2) / (1 / SP[1] ** 2 + 1 / o["err"] ** 2), (1 / SP[1] ** 2 + 1 / o["err"] ** 2) ** -0.5]; S(f"  FINAL [{ft}]: {w}{' FRAGILE (' + ', '.join(bad) + ')' if bad else ''}; with SPARC {c[0]:+.3f} +- {c[1]:.3f} ({c[0] / c[1]:+.1f})"); R["final|" + ft] = dict(o, word=w, fragile=bad, variants=vs, with_sparc=c)
    for m in MOD[1:]: o = total("main", main, rng, m, "canonical"); S(f"{m:9s}: {o['slope']:+.3f} +- {o['err']:.3f}, {o['z']:+.1f} errors: {'HOLDS' if abs(o['z']) <= 2 else 'STRAINED' if abs(o['z']) <= 3 else 'BREAKS'}"); R["model|" + m] = o
    json.dump(R, open(os.path.join(HERE, "gsh1_edge.json"), "w"), indent=1, default=float); open(os.path.join(HERE, "gsh1_edge.out"), "w").write("\n".join(S.L) + "\nAdopts nothing. kappa = 1/2 FITTED; not theory closed.\n")
