#!/usr/bin/env python3
"""GOC3, AMENDMENT_A2.md (after the word was read; changes no word): is the rise of the distant clusters on the sky, in the telescope, or in the catalogue?
    python3 goc3_after.py both       -> work3/both_ACT.npz     set S clusters read on ACT, with empty places and model pictures there
    python3 goc3_after.py blur SET   -> work3/blur_SET.npz     model pictures with the beam 1.1, 1.2, 1.3 times wider
    python3 goc3_after.py            -> goc3_after.out, goc3_after.json"""
import sys; _S = sys.argv[1] if len(sys.argv) > 1 else "fit"; _G = sys.argv[2] if len(sys.argv) > 2 else None; sys.argv = [sys.argv[0], "none"]
import goc3 as m; from goc3 import *; from astropy.io import fits
OUT = m.OUT; WIDE = (1.1, 1.2, 1.3)
def P(s=""): print(s, flush=True); OUT.append(s)
goc2.P = P
def column(c): return np.asarray(fits.open(os.path.join(REPO, "_external_data", "erass1_clusters_bulbul2024", "erass1cl_primary_v3.2.fits"))[1].data[c], float)
def blurred(i): th = C["th"][i]; p = m.PRO[m.W, bool(gm(i))][:, :NS8]; sb = SB2 if m.W == "S" else SB; q = m.rings(C["ra"][i], C["de"][i], th, prof=np.concatenate([smooth(p, b * sb / th) for b in WIDE], 1), noy=True); return np.stack([q[4][0][..., k * NS8:(k + 1) * NS8] for k in range(len(WIDE))])
def onact(i):
    e = m.empty(i); x = m.picture(i); return None if x is None or not np.isfinite(e[0, 0]) else (e, x[0][0], *m.readone((i, 0)))
def fits_(D, **k): return fit2(D, **k)
def main_():
    J = {}; f = lambda o: dict(N=o["N"], s_in=o["q"][0], s_out=o["q"][1], e_out=eo(o), s_far=o["q"][2], X=o["x"], S=o["S"], eS=o["eS"], chi2=o["chi2"], dof=o["dof"]); P("GOC3, after the word was read (AMENDMENT_A2.md). Changes no word."); T = {(n, g): m.stack(n, g) for n in NAMES for g in (True, False)}; G2 = real(); G2 = {True: G2.take(gm(G2.i)), False: G2.take(~gm(G2.i))}
    P("1. The same clusters on two telescopes (set S clusters that ACT also covers)"); z = np.load(w3("both_ACT")); pos = {int(a): k for k, a in enumerate(z["i"])}
    for g, l in ((True, "graded"), (False, "heavy")):
        a = T["S", g]; a = a.take(np.array([int(i) in pos for i in a.i])); k = [pos[int(i)] for i in a.i]; X = np.array(z["X"][k], float); X[..., -2:] /= C["A"][a.i][:, None, None]; b = Data(a.i, U * z["y"][k][:, 0] / C["A"][a.i][:, None], X, a.w, a.x, a.c5, m.spread3(z["e"][k], a.i, X)); K = np.random.default_rng(9).integers(len(a.w), size=(1000, len(a.w))); x, y = fit2(a, boot=K), fit2(b, boot=K); tell(f"{l}, South Pole", x); tell(f"{l}, ACT", y); d = x["q"] - y["q"]; e = (x["b"] - y["b"]).std(0); P(f"    South Pole less ACT: s_in {d[0]:+.3f} +- {e[0]:.3f} ({d[0] / e[0]:+.1f}), s_out {d[1]:+.3f} +- {e[1]:.3f} ({d[1] / e[1]:+.1f} sigma), s_far {d[2]:+.2f} +- {e[2]:.2f} ({d[2] / e[2]:+.1f})"); J["both " + l] = dict(spt=f(x), act=f(y), diff=list(d), err=list(e))
    P("2. Blur: the beam wider by a factor, new sets (chi2 with the weights of the fit)"); B = {n: np.load(w3("blur_" + n)) for n in NAMES}
    def wide(n, g, b):
        D = T[n, g]
        if b == 1: return D
        X = D.X.copy()
        if b in (1.05, .95): X = m.stack(n, g, beam=0 if b == 1.05 else 1).X
        else: at = {int(a): k for k, a in enumerate(B[n]["i"])}; X[..., :NS8] = B[n]["X"][[at[int(i)] for i in D.i]][:, WIDE.index(b)]
        return Data(D.i, D.T, X, D.w, D.x, D.c5, D.V)
    for b in (.95, 1, 1.05) + WIDE: go = [fit2(wide(n, True, b), seed=SEED[n]) for n in NAMES]; ho = [fit2(wide(n, False, b), seed=SEED[n]) for n in NAMES]; x, y = join(go), join(ho); fa = join(go[:2]); P(f"  {b:.2f}: chi2 graded " + ", ".join(f"{n} {o['chi2']:.1f}" for n, o in zip(NAMES, go)) + "; heavy " + ", ".join(f"{n} {o['chi2']:.1f}" for n, o in zip(NAMES, ho)) + f"; new graded S {x['S']:+.3f} +- {x['eS']:.3f}, S and D alone {fa['S']:+.3f} +- {fa['eS']:.3f}; heavy {y['S']:+.3f} +- {y['eS']:.3f}; weighed inside over X-ray gas, S and D {fa['q'][0] / fa['x']:.2f}, heavy {y['q'][0] / y['x']:.2f}"); J[f"blur {b}"] = dict(new=f(x), far=f(fa), heavy=f(y))
    P("3. Distant graded clusters (redshift 0.35 or more, all three sets) split at the median of each set"); ex, el, dl = column("EXP"), column("EXT_LIKE"), column("DET_LIKE_0"); far = {n: T[n, True].take(C["z"][T[n, True].i] >= .35) for n in NAMES}; v = xyz(C["ra"], C["de"]); ok = np.isfinite(C["ra"]) & (C["pc"] < .5); tr = cKDTree(v[ok]); ids_ = np.where(ok)[0]
    def near_other(i): s = 2 * math.sin(math.radians(min(4 * C["th"][i], 60) / 60) / 2); return any(ids_[k] != i for k in tr.query_ball_point(v[i], s))
    no = {n: np.array([near_other(i) for i in far[n].i]) for n in NAMES}; tell("all distant graded", join([fit2(far[n], seed=SEED[n]) for n in NAMES if len(far[n].w) > 25]))
    def split(name, q):
        o = []
        for up in (False, True):
            r = []
            for n in NAMES:
                D = far[n]; c = q(D.i, n); s = (c > np.median(c)) == up if c.dtype != bool else c == up; D = D.take(s)
                if len(D.w) > 20: r.append(fit2(D, seed=SEED[n]))
            o.append(join(r))
        lo, hi = o; d = hi["S"] - lo["S"]; e = math.hypot(hi["eS"], lo["eS"]); tell(f"{name}: low / no", lo); tell(f"{name}: high / yes", hi); P(f"    high less low: S {d:+.3f} +- {e:.3f} ({d / e:+.1f} sigma); weighed over X-ray gas inside {lo['q'][0] / lo['x']:.2f} and {hi['q'][0] / hi['x']:.2f}"); J["split " + name] = dict(low=f(lo), high=f(hi))
    split("exposure", lambda i, n: ex[i]); split("counts", lambda i, n: C["cts"][i]); split("extent likelihood", lambda i, n: el[i]); split("PCONT", lambda i, n: C["pc"][i]); split("other cluster within 4 R500", lambda i, n: no[n]); split("mass", lambda i, n: C["M5"][i]); split("spectroscopic redshift", lambda i, n: SPEC[i])
    P("4. Outliers: more than 3 robust standard deviations off in any ring left out")
    def tame3(D): A = C["A"][D.i]; mu = (D.w[:, None] * D.T).sum(0) / D.w.sum(); r = A[:, None] * (D.T - mu) * (np.sqrt(D.w) / A)[:, None]; r = r - np.median(r, 0); return (np.abs(r) < 3 * 1.4826 * np.median(np.abs(r), 0)).all(1)
    ds = [G2[True]] + [T[n, True] for n in NAMES]; hs = [G2[False]] + [T[n, False] for n in NAMES]; sd = [7] + [SEED[n] for n in NAMES]; go = [fit2(d.take(tame3(d)), seed=s) for d, s in zip(ds, sd)]; ho = [fit2(d.take(tame3(d)), seed=s) for d, s in zip(hs, sd)]; tell("graded number", join(go), join(ho)); tell("new clusters alone", join(go[1:]), join(ho[1:])); J["tame3"] = dict(all=f(join(go)), new=f(join(go[1:])))
    P("5. Near and far apart (split at redshift 0.35), graded against heavy at the same distance"); R = {}
    for l, q in (("near", lambda i: C["z"][i] < .35), ("far", lambda i: C["z"][i] >= .35)):
        for g in (True, False): R[l, g] = join([fit2(d.take(q(d.i)), seed=s) for d, s in zip(ds if g else hs, sd) if q(d.i).sum() > 25])
        a, h = R[l, True], R[l, False]; tell(f"{l}, graded", a, h); tell(f"{l}, heavy", h); u = lambda o: (o["q"][1] / o["q"][0], o["b"][:, 1] / o["b"][:, 0]); (p, pb), (r, rb) = u(a), u(h); P(f"    weighed outside over weighed inside: graded {p:.2f} +- {pb.std():.2f}, heavy {r:.2f} +- {rb.std():.2f}, ratio {p / r:.2f} +- {(pb / rb).std():.2f} ({(p / r - 1) / (pb / rb).std():+.1f} sigma); weighed over X-ray gas inside: graded {a['q'][0] / a['x']:.2f} +- {(a['b'][:, 0] / a['xb']).std():.2f}, heavy {h['q'][0] / h['x']:.2f} +- {(h['b'][:, 0] / h['xb']).std():.2f}"); J[l] = dict(graded=f(a), heavy=f(h), rise=p, e_rise=pb.std(), heavy_rise=r, e_heavy_rise=rb.std())
    a, b = R["far", True], R["near", True]; P(f"  far less near, graded: S {a['S'] - b['S']:+.3f} +- {math.hypot(a['eS'], b['eS']):.3f} ({(a['S'] - b['S']) / math.hypot(a['eS'], b['eS']):+.1f} sigma); s_out {a['q'][1] - b['q'][1]:+.3f} +- {math.hypot(eo(a), eo(b)):.3f}"); P("  the same, all clusters joined: weighed outside over weighed inside"); go = join([fit2(d, seed=s) for d, s in zip(ds, sd)]); ho = join([fit2(d, seed=s) for d, s in zip(hs, sd)]); u = lambda o: (o["q"][1] / o["q"][0], o["b"][:, 1] / o["b"][:, 0]); (p, pb), (r, rb) = u(go), u(ho); P(f"    graded {p:.2f} +- {pb.std():.2f}, heavy {r:.2f} +- {rb.std():.2f}, ratio {p / r:.2f} +- {(pb / rb).std():.2f} ({(p / r - 1) / (pb / rb).std():+.1f} sigma)")
    P("6. Added after 1 to 5 were seen"); g4 = [fit2(d, seed=s) for d, s in zip(ds, sd)]; S_, e_ = np.array([o["S"] for o in g4]), np.array([o["eS"] for o in g4]); w = 1 / e_ ** 2; mu = (w * S_).sum() / w.sum(); Q = (w * (S_ - mu) ** 2).sum(); tau2 = max(0, (Q - 3) / (w.sum() - (w ** 2).sum() / w.sum())); w2 = 1 / (e_ ** 2 + tau2); P(f"  the four parts scatter in S by chi2 {Q:.1f}/3; if that is real and goes into the error (extra scatter {tau2 ** .5:.2f}): S {(w2 * S_).sum() / w2.sum():+.3f} +- {w2.sum() ** -.5:.3f} ({(w2 * S_).sum() / w2.sum() * w2.sum() ** .5:+.1f} sigma)"); J["random"] = dict(S=(w2 * S_).sum() / w2.sum(), e=w2.sum() ** -.5, Q=Q)
    h4 = [fit2(d, seed=s) for d, s in zip(hs, sd)]; P("  one part left out at a time: " + "; ".join(f"without {n}: S {o['S']:+.3f} +- {o['eS']:.3f} ({o['S'] / o['eS']:+.1f} sigma), {word(o, h)}" for n, o, h in ((n, join([g for q, g in enumerate(g4) if q != k]), join([g for q, g in enumerate(h4) if q != k])) for k, n in enumerate(("GOC2",) + NAMES))))
    import goc2_both; goc2.P = P; A_, _ = goc2_both.actdata(); A_ = A_.take(~np.isin(A_.i, np.r_[G2[True].i, G2[False].i])); GA = A_.take(gm(A_.i)); HA = A_.take(~gm(A_.i)); P("  by redshift: graded and heavy, data that did not give the idea; then with GOC1's map and clusters as well")
    for lo_, hi_ in ((.04, .15), (.15, .25), (.25, .35), (.35, .45), (.45, .55), (.55, .9)):
        q = lambda i: (C["z"][i] >= lo_) & (C["z"][i] < hi_); r = {}
        for l, L in (("graded", ds), ("heavy", hs)): k = [fit2(d.take(q(d.i)), seed=s) for d, s in zip(L, sd) if q(d.i).sum() > 20]; r[l] = join(k) if k else None
        g, h = r["graded"], r["heavy"]; t = f"    z {lo_:.2f} to {hi_:.2f}: graded N {g['N']:4d} s_in {g['q'][0]:.2f} +- {g['b'][:, 0].std():.2f}, s_out {g['q'][1]:.2f} +- {eo(g):.2f}, X {g['x']:.2f}, S {g['S']:+.2f} +- {g['eS']:.2f}; heavy N {h['N']:4d} s_out {h['q'][1]:.2f} +- {eo(h):.2f}, S {h['S']:+.2f} +- {h['eS']:.2f}" if g and h else f"    z {lo_:.2f} to {hi_:.2f}: too few"
        if q(GA.i).sum() > 20 and g: j = join([g, fit2(GA.take(q(GA.i)), seed=8)]); t += f"; with GOC1 N {j['N']}, s_out {j['q'][1]:.2f} +- {eo(j):.2f}, S {j['S']:+.2f} +- {j['eS']:.2f}"
        P(t)
    nr = [d.take(C["z"][d.i] < .35) for d in ds]; P("  near graded clusters by apparent size"); sm = join([fit2(d.take(C["th"][d.i] < 3.5), seed=s) for d, s in zip(nr, sd) if (C["th"][d.i] < 3.5).sum() > 20]); lg = join([fit2(d.take(C["th"][d.i] >= 3.5), seed=s) for d, s in zip(nr, sd) if (C["th"][d.i] >= 3.5).sum() > 20]); tell("theta500 below 3.5 arcmin", sm); tell("theta500 above", lg)
    n1 = join([join([fit2(d, seed=s) for d, s in zip(nr, sd) if len(d.w) > 25]), fit2(GA.take(C["z"][GA.i] < .35), seed=8)]); P("  near graded clusters of all three tests (GOC1's part gave the idea)"); tell("near, all tests", n1); f1 = R["far", True]; P(f"    far less near: S {f1['S'] - n1['S']:+.3f} +- {math.hypot(f1['eS'], n1['eS']):.3f} ({(f1['S'] - n1['S']) / math.hypot(f1['eS'], n1['eS']):+.1f} sigma)"); J["near all tests"] = f(n1)
    m2 = nfwm(2.0, CC["D", True][0]); st = .012 / CB; f2 = lambda x, s_, l: (x * (1 + FSTAR[l]) + (s_ + st) * (m2 - 1)) / m2; P("  what is found: baryons that light and medium clusters lack inside R500 against heavy ones, and what they hold more from R500 to 2 R500 (graded number's data; share of M500)")
    for l, q in (("light", lambda i: C["M5"][i] < 1.5e14), ("middle", lambda i: C["M5"][i] >= 1.5e14)): a = join([fit2(d.take(q(d.i)), seed=s) for d, s in zip(ds, sd)]); h = join(h4); u = lambda x, y: h[x] * (1 + FSTAR["heavy"]) - a[x] * (1 + FSTAR[l]) if y is None else (a[y][..., 1] - h[y][..., 1]) * (m2 - 1); w_ = u("x", None), u("xb", None); o_ = u(None, "q"), u(None, "b"); g_ = f2(h["x"], h["q"][1], "heavy") - f2(a["x"], a["q"][1], l), f2(h["xb"], h["b"][:, 1], "heavy") - f2(a["xb"], a["b"][:, 1], l); P(f"    {l}: lack {w_[0]:.3f}, more outside {o_[0]:.3f} +- {o_[1].std():.3f}: {o_[0] / w_[0]:.2f} +- {(o_[1] / w_[1]).std():.2f} of it; inside 2 R500 short of heavy clusters by {g_[0]:+.3f} +- {g_[1].std():.3f} of a full share")
    P("  dust: usual ACT map and dust-cleaned map, same clusters, weights and resamplings"); zd = {"D": np.load(w3("dust_D")), "GOC1": np.load(os.path.join(WORK, "act_dust.npz"))}; at = {n: {int(a): k for k, a in enumerate(z["i"])} for n, z in zd.items()}
    for l, D, n in (("D graded", T["D", True], "D"), ("D heavy", T["D", False], "D"), ("GOC1 graded", GA, "GOC1"), ("GOC1 heavy", HA, "GOC1")):
        for lo_, hi_ in ((.04, .35), (.35, .45), (.45, .9)):
            a = D.take((C["z"][D.i] >= lo_) & (C["z"][D.i] < hi_))
            if len(a.w) < 80: continue
            b = Data(a.i, U * zd[n]["y"][[at[n][int(i)] for i in a.i]] / C["A"][a.i][:, None], a.X, a.w, a.x, a.c5, a.V); K = np.random.default_rng(9).integers(len(a.w), size=(1000, len(a.w))); x, y = fit2(a, boot=K), fit2(b, boot=K); d = y["q"] - x["q"]; e = (y["b"] - x["b"]).std(0); P(f"    {l}, z {lo_:.2f} to {hi_:.2f}, N {len(a.w)}: s_in {x['q'][0]:.2f} to {y['q'][0]:.2f} ({d[0]:+.3f} +- {e[0]:.3f}), s_out {x['q'][1]:.2f} +- {eo(x):.2f} to {y['q'][1]:.2f} +- {eo(y):.2f} ({d[1]:+.2f} +- {e[1]:.2f}), S {x['S']:+.2f} +- {x['eS']:.2f} to {y['S']:+.2f} +- {y['eS']:.2f}")
    P(f"[{time.time() - T0:.0f} s]"); json.dump(J, open(os.path.join(HERE, "goc3_after.json"), "w"), indent=1, default=float); m.save("goc3_after.out")
SPEC = None
if __name__ == "__main__":
    if _S == "both":
        i = np.load(w3("models_S"))["i"]; i = i[C["de"][i] > -61.5]
        with Pool(NW_, m.begin_all, ("D", {("D", g): allsets(CC["S", g][0]) for g in (True, False)})) as p: r = p.map(onact, i, chunksize=2)
        k = [j for j, x in enumerate(r) if x is not None]; np.savez(w3("both_ACT"), i=i[k], e=np.array([r[j][0] for j in k]), X=np.array([r[j][1] for j in k]), y=np.array([r[j][2] for j in k]), h=np.array([r[j][3] for j in k]), rms=np.array([r[j][4] for j in k])); print(f"{len(k)} of {len(i)} on ACT, graded {gm(i[k]).sum()}, {time.time() - T0:.0f} s")
    elif _S == "blur":
        i = np.load(w3("models_" + _G))["i"]; r = m.run(blurred, i, _G, {(_G, g): allsets(CC[_G, g][0]) for g in (True, False)}); np.savez(w3("blur_" + _G), i=i, X=np.array(r, "f4")); print(f"blur {_G}: {len(i)}, {time.time() - T0:.0f} s")
    else: SPEC = np.array([str(x).strip() != "photo_z" for x in fits.open(os.path.join(REPO, "_external_data", "erass1_clusters_bulbul2024", "erass1cl_primary_v3.2.fits"))[1].data["BEST_Z_TYPE"]]); main_()
