#!/usr/bin/env python3
"""KMP2: why were catalogue 1's discs left out before, and are they really unused?
python3 -B kmp2_check.py   No speed is read against anything new. Information only. Adopts nothing; no gate word moves. kappa = 1/2 FITTED; not theory closed."""
import kmp2 as K, numpy as np, pandas as pd, os
B, L, say = K.B, K.L, K.say; K.OUT.clear(); say("--- why left out ---")
d = K.ALL[0]; f = K.f.copy(); link = pd.read_csv(B.P("_external_data/fashi_dr2_2026_10_18/fashi_alfalfa.csv")); link["AGC"] = link.AGCNr.astype(str).str.strip().str.lstrip("0")
g = f[f.fashi_id.isin(K.both)]; key = {(round(r, 6), round(q, 6)): i for r, q, i in zip(g.ra, g.dec, g.fashi_id)}; d["id"] = [key[(round(r, 6), round(q, 6))] for r, q in zip(d.ra, d.dec)]; d = d.merge(link[["FASHI_ID", "AGC"]].drop_duplicates("FASHI_ID"), left_on="id", right_on="FASHI_ID", how="left")
usedA, calA = set(K.S["A"].id), set(map(str, B.NUM["calibrators_alfalfa_agc"])); same = d.AGC.isin(usedA); say(f"{len(d)} FASHI discs of catalogue 1; their ALFALFA source is one KMP1B used after all: {int(same.sum())}; a calibrating galaxy: {int(d.AGC.isin(calA).sum())}; two of them on one ALFALFA source: {int(d.AGC.duplicated().sum())}")
d = d[~same & ~d.AGC.isin(calA) & ~d.AGC.duplicated()].reset_index(drop=True); say("really unused:", len(d))
h = B.tsv("alfalfa_a100_haynes2018.tsv").set_index("AGC"); t = B.tsv("alfalfa_sdss_durbala2020_t1.tsv").drop_duplicates("AGC").set_index("AGC"); q = d.AGC
W, eW, sn, hi, D = (q.map(h[c]) for c in ("W50", "e_W50", "SNR", "HI", "Dist")); i1 = pd.Series(B.tilt(q.map(t["b/a"]).values)); snw = sn * np.sqrt(W / 200)
R = [("not in ALFALFA's table by that number", W.isna()), ("ALFALFA calls the line doubtful", hi != 1), ("ALFALFA signal too weak (below 12)", ~(snw >= 12)), ("ALFALFA width error above 20 per cent", ~(eW < .2 * W)), ("no SDSS shape", i1.isna()), ("SDSS tilt outside 45 to 80", ~((i1 >= 45) & (i1 <= 80))), ("SDSS and atlas tilts differ by more than 8", ~((i1 - d.inc).abs() <= 8))]
left = pd.Series(True, index=d.index)
for lab, m in R: say(f"  {lab:46s} first reason for {int((left & m).sum()):5d}"); left &= ~m
say(f"  {'none of these (mass, partner, distance)':46s} {int(left.sum()):5d}")
bad = i1.notna() & ((i1 - d.inc).abs() > 8); say(f"with an SDSS tilt that differs from the atlas's by more than 8 degrees: {int(bad.sum())}; that agrees: {int((i1.notna() & ~bad).sum())}; none: {int(i1.isna().sum())}")
say("signal to noise in FASHI: 10-15", int((d.snr < 15).sum()), "| 15-30", int(((d.snr >= 15) & (d.snr < 30)).sum()), "| 30 up", int((d.snr >= 30).sum()))
say("--- expected errors with honest spreads ---")
a0 = L.A0["canonical"]; M = {k: L.Prep(K.S[k], "F" if k != "A" else "A", a0, K.big) for k in "FAN"}; sp = {k: np.array([np.median(m.s[m.k == i]) if (m.k == i).any() else np.median(m.s) for i in range(10)]) for k, m in M.items()}; say("middle spread of log V already seen in KMP1B's samples: " + ", ".join(f"{n} {np.median(m.s):.4f}" for n, m in zip(("FASHI", "ALFALFA (two tilts agree)", "FASHI snr 8 to 15"), M.values())))
_, e0, w0 = K.REF["canonical"]
def err(x, one):
    x = x.reset_index(drop=True); y = x.copy(); y["ra"], y["dec"] = y.ra_, y.dec_; _, SS = L.forecast(y, "F", a0); X, k = L.design(y, y.x.values); s = np.where(y.snr >= 15, sp[one][k], sp["N"][k]); n = np.log10(1 + L.overmean(K.big.count(L.unit(y.ra, y.dec), y.D.values, K.big.own(y.ra, y.dec, y.cz)), y.D.values, np.ones(len(y), bool))[0])
    return e0 * float(np.linalg.norm(L.Slope(np.zeros(len(y)), n, SS, s, X, L.groups(y), L.pos(y), boot=False).v)) / w0
for lab, k_, one, true in (("ALFALFA", "A", "A", .0355), ("FASHI snr 8 to 15", "N", "N", .0698)): v = K.S[k_]; v = v[(v.D >= 20) & (v.D <= 120)].reset_index(drop=True); v["ra_"], v["dec_"] = v.ra, v.dec; say(f"  the ruler tried where the true error is known, own spread: {lab} {len(v)} discs, expected {err(v, one):.4f}, true {true}")
i1 = i1.values; agree = np.isfinite(i1) & (abs(i1 - d.inc.values) <= 8); G = {}
for lab, m, one in (("all really unused", d.snr > 0, "F"), ("signal 15 and up", d.snr >= 15, "F"), ("SDSS tilt agrees", agree, "F"), ("SDSS tilt agrees, spread as ALFALFA's", agree, "A"), ("no SDSS tilt that disagrees", ~bad.values, "F")): G[lab] = err(d[m], one); say(f"  {lab:40s} {int(np.sum(m)):5d} discs, expected error {G[lab]:.4f}; errors seen for -0.133 / -0.10 / -0.063: " + " / ".join(f"{s / G[lab]:.1f}" for s in (.133, .1, .063)))
c4 = K.R["2 Cosmicflows-4"]["canonical"]
for lab in ("all really unused", "no SDSS tilt that disagrees"): e = (G[lab] ** -2 + c4 ** -2) ** -.5; say(f"  {lab} with Cosmicflows-4: {e:.4f}: {K.W(e)}")
e = (G["all really unused"] ** -2 + c4 ** -2 + .0256 ** -2) ** -.5; say(f"  put together with KMP1B's own discs in the end: about {e:.4f}")
u = pd.concat([K.S["F"], K.S["A"]]); T = K.cKDTree(L.pos(u[(u.D >= 20) & (u.D <= 120)])); y = d.copy(); y["ra"], y["dec"] = y.ra_, y.dec_; far = T.query(L.pos(y))[0]; say(f"nearest used disc: middle {np.median(far):.1f} Mpc away; {100 * np.mean(far < 8):.0f} per cent of the unused discs have a used one within 8 Mpc")
say("--- what looser cuts would bring, count only ---")
def loose(lab, tilt=(45, 80), lo=10, nbr=False, D=(20, 120), rel=.10):
    tot = {}; take = set(K.used)
    for n, (c, rad, near, largest) in K.T.items():
        if n[0] in "36": continue
        x = pd.DataFrame({k: np.asarray(v, float) for k, v in c.items()}).rename(columns=dict(mhi="lmhi")); x = x[np.isfinite(x[["ra", "dec", "cz", "D", "lmhi"]]).all(axis=1)]; x["snr"] = x.snr if "snr" in x else 99.; x = x.sort_values("rel").reset_index(drop=True); x["k"], x["nb"] = PT[n] if n in PT else PT.setdefault(n, K.partner(x.ra, x.dec, x.cz, rad, near, largest)); x = x[x.k >= 0]; s = K.a.iloc[x.k.values]; inc, D_ = B.tilt(s.ba.values), x.D.values; mb = B.mbx(B.logms(s.r0.values, s.gr.values, D_), x.lmhi.values)[0]
        m = (D_ >= D[0]) & (D_ <= D[1]) & ~x.k.isin(take).values & (inc >= tilt[0]) & (inc <= tilt[1]) & s.good.values & (s.ebv.values < .15) & (mb >= 9) & (mb <= 11.5) & (x.lmhi.values > 7) & (x.rel.values < rel) & (x.snr.values >= lo) & (nbr | ~x.nb.values); q = x[m].drop_duplicates("k"); take |= set(q.k); tot[n[0]] = tot.get(n[0], 0) + len(q)
    say(f"  {lab:44s} " + ", ".join(f"cat {a}: {b}" for a, b in tot.items()) + f"; total {sum(tot.values())}")
PT = {}
loose("the page's cuts"); loose("edge-on discs too (45 to 90)", tilt=(45, 90)); loose("a like neighbour within 3 arcmin allowed", nbr=True); loose("out to 135 Mpc", D=(20, 135)); loose("tilt from 35", tilt=(35, 80))
say("--- edge-on discs (atlas tilt 80 to 90), never used: every FASHI source, then ALFALFA and Cosmicflows-4 ---")
cats = {"FASHI, all sources": (dict(ra=f.ra, dec=f.dec, cz=f.v_opt, D=f.distance, mhi=f.mass, rel=f.W_50_err / f.W_50, snr=f.snr, eg=f.mass_err), 90, 180, True), "ALFALFA": K.T["1 ALFALFA, left out before"], "Cosmicflows-4": K.T["2 Cosmicflows-4"]}; take, E = set(K.used), []
for n, (c, rad, near, largest) in cats.items():
    x = pd.DataFrame({k: np.asarray(v, float) for k, v in c.items()}).rename(columns=dict(mhi="lmhi")); x = x[np.isfinite(x[["ra", "dec", "cz", "D", "lmhi"]]).all(axis=1)]; x["snr"] = x.snr if "snr" in x else 99.; x["egas"] = x.eg if "eg" in x else .06; x = x[(x.D >= 20) & (x.D <= 120) & (x.rel < .10) & (x.snr >= 10) & (x.lmhi > 7)].sort_values("rel").reset_index(drop=True); x["k"], x["nb"] = K.partner(x.ra, x.dec, x.cz, rad, near, largest); x = x[(x.k >= 0) & ~x.nb & ~x.k.isin(take)].drop_duplicates("k").reset_index(drop=True)
    s = K.a.iloc[x.k.values].reset_index(drop=True); x["inc"] = B.tilt(s.ba.values); x["lms"] = B.logms(s.r0.values, s.gr.values, x.D.values); x["mb"], x["x"] = B.mbx(x.lms, x.lmhi); x["ra_"], x["dec_"] = s.ra, s.dec; x = x[(x.inc > 80) & s.good & (s.ebv < .15) & (x.mb >= 9) & (x.mb <= 11.5)]; take |= set(x.k); E.append(x); say(f"  {n:20s} {len(x)}")
E = pd.concat(E, ignore_index=True); ee = err(E, "F"); say(f"  together {len(E)}, expected error {ee:.4f}")
for lab, q in (("catalogue 1, Cosmicflows-4 and edge-on discs", (G["all really unused"], c4, ee)),): e = sum(v ** -2 for v in q) ** -.5; say(f"  {lab}: {len(d) + K.R['2 Cosmicflows-4']['n'] + len(E)} discs, expected error {e:.4f}; errors seen for -0.133 / -0.10 / -0.063: " + " / ".join(f"{v / e:.1f}" for v in (.133, .1, .063)) + f"; {K.W(e)}")
say(f"  all of it put together with KMP1B's own discs: about {(e ** -2 + .0256 ** -2) ** -.5:.4f}")
open(os.path.join(K.HERE, "kmp2_check.out"), "w").write("\n".join(K.OUT) + "\nAdopts nothing. kappa = 1/2 FITTED; not theory closed.\n")
