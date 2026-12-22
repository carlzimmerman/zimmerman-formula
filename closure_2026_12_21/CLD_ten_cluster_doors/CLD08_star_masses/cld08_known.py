#!/usr/bin/env python3
"""CLD08 known answers: clusters with published star masses or K-band light inside the DESI footprint, through cld08_count.py's own functions.
    python3 -I cld08_known.py -> cld08_known.out, cld08_known.json     (about 30 s)      Positions of the named clusters are recalled (checked by the central galaxy found there)."""
import json, math, os, sys
HERE = os.path.dirname(os.path.abspath(__file__)); src = open(os.path.join(HERE, "cld08_count.py")).read(); n = {"__file__": os.path.join(HERE, "cld08_count.py"), "__name__": "cld08_count_ro"}; exec(compile(src[:src.index("# ---------------- second route, variations, mutation")], "cld08_count_ro", "exec"), n)
import numpy as np
from types import SimpleNamespace as S
N = S(**n); OUT = []; RES = {}
def P(s=""): print(s, flush=True); OUT.append(s)
def one(name, a, b, z, r5, M=None):
    ok = [N.covered(a, b, z, r5, lo) for lo in (200,)]; g = N.gather(a, b, z, r5, False); c, s, cyl, bk, k, i = N.count(g, N.STK, N.MSF); lc, ls, lcyl, lbk, *_ = N.count(g, N.STK, N.L0); ns, sp = N.cells(g, i); return dict(name=name, cov=ok[0], cen=c, sat=s, cyl=cyl, bk=bk, n=k, z=g["z"], lcen=lc, lsat=ls, lcyl=lcyl, lbk=lbk, f=N.faint(z), w=ns[:9].sum() / max(sp[:9].sum(), 1), i=i)
P("\n--- Kravtsov et al. 2018, their R500; star masses in 1e12 Sun. Theirs: Chabrier, satellites in the sphere, central extrapolated")
q = []
for nm_, a, b, z, r5, cen, non, en in (("A2029", 227.734, 5.745, .0779, 1.387, 4.14, 8.21, 1.05), ("MKW3s", 230.466, 7.708, .045, .873, .79, 1.89, .49), ("A2052", 229.185, 7.021, .0345, .840, 1.26, 2.22, .47)):
    o = one(nm_, a, b, z, r5); q.append((math.log10(o["sat"] / 1e12 / non), en / non / math.log(10))); P(f"  {nm_:6s} covered {o['cov']} spectra {o['n']:3d} targets/spectrum {o['w']:.2f} faint x{o['f']:.2f}: satellites {o['sat'] / 1e12:.2f} against {non} +- {en} ({q[-1][0]:+.3f} +- {q[-1][1]:.3f} dex); light {o['lsat'] / 1e12:.2f}e12 (theirs / 2.65: {non / 2.65:.2f}); central {o['cen'] / 1e12:.2f} against {cen}; cylinder {o['cyl'] / 1e12:.2f} minus {o['bk'] / 1e12:.2f}")
w = np.array([1 / e ** 2 for _, e in q]); P(f"  mean {float((w * [v for v, _ in q]).sum() / w.sum()):+.3f} +- {float(w.sum() ** -.5):.3f} dex"); RES["K18"] = [float((w * [v for v, _ in q]).sum() / w.sum()), float(w.sum() ** -.5)]
# ---- LoCuSS (Mulroy et al. 2019, K-band light of member galaxies inside r500 of the lensing mass, central included); compared with the cylinder counted here
LO = json.load(open(os.path.join(N.REPO, "closure_2026_11_19", "CAG2_per_cluster_lensing_amplitude", "cag2_samples.json")))["S1"]; POS = {"Abell2697": (.7991, -6.0860), "Abell0068": (9.2785, 9.1567), "Abell0209": (22.971, -13.611), "Abell0267": (28.1762, 1.0125), "Abell0291": (30.4296, -2.1966), "Abell0521": (73.528, -10.223), "Abell0586": (113.0845, 31.6335), "ZwCl0857.9+2107": (135.1537, 20.8946), "Abell0750": (137.3007, 10.9736), "Abell0773": (139.4745, 51.7270),
    "ZwCl0949.6+5207": (148.2048, 51.8849), "Abell0907": (149.5917, -11.0640), "Abell0963": (154.2652, 39.0471), "Abell1423": (179.3223, 33.6110), "ZwCl1231.4+1007": (188.573, 9.7663), "Abell1682": (196.708, 46.559), "Abell1689": (197.873, -1.3411), "Abell1763": (203.8337, 41.0012), "Abell1835": (210.2588, 2.8786), "Abell1914": (216.486, 37.816), "ZwCl1454.8+2233": (224.3130, 22.3428), "Abell2009": (225.0813, 21.3694), "RXCJ1504.1-0248": (226.0313, -2.8047), "Abell2111": (234.919, 34.424),
    "Abell2204": (248.1956, 5.5758), "Abell2219": (250.0825, 46.7115), "RXJ1720.1+2638": (260.0418, 26.6256), "Abell2261": (260.6133, 32.1326), "RXJ2129.6+0005": (322.4165, .0892), "Abell2390": (328.4034, 17.6955)}
P("\n--- LoCuSS: counted cylinder (faint end included), 1e12 Sun, against 0.75 x K-band light"); q = []
for c in LO:
    if c["name"] not in POS or not c["LK"]: continue
    a, b = POS[c["name"]]; z = c["z"]; r5 = (3 * c["M_lens"] * 1e14 / (4 * math.pi * 500 * N.C.critical_density(z).to("Msun/Mpc3").value)) ** (1 / 3)
    if not N.covered(a, b, z, r5): continue
    o = one(c["name"], a, b, z, r5); cb = N.A22B(c["M_lens"] * 1e14, z); lost = not (o["cen"] > .32 * cb); cc = cb if lost else o["cen"]; t = cc + (o["cyl"] - o["bk"]) * o["f"]; q.append((math.log10(t / (.75e12 * c["LK"])), t, .75e12 * c["LK"], N.A22(c["M_lens"] * 1e14, z, 0.))); P(f"  {c['name']:16s} z {z:.3f} spectra {o['n']:3d} faint x{o['f']:.2f}: {t / 1e12:6.2f} against {.75 * c['LK']:6.2f} ({q[-1][0]:+.3f}); Akino's relation at the lensing mass, sphere {q[-1][3] / 1e12:.2f}; counted sphere {(cc + o['sat']) / 1e12:.2f}{'; central not in the table, filled' if lost else ''}")
v = np.array(q); P(f"  mean {v[:, 0].mean():+.3f} +- {v[:, 0].std(ddof=1) / math.sqrt(len(v)):.3f} dex over {len(v)} clusters; ratio of sums {math.log10(v[:, 1].sum() / v[:, 2].sum()):+.3f}; 0.75 x K light over Akino's relation (sphere), ratio of sums {math.log10(v[:, 2].sum() / v[:, 3].sum()):+.3f}"); RES["LoCuSS"] = [v[:, 0].mean(), v[:, 0].std(ddof=1) / math.sqrt(len(v)), len(v)]
# ---- redMaPPer: number of members above 0.2 L* inside R_lambda against the richness, and is the central galaxy in the table at all?
R = np.array([[float(x) for x in l.split("\t")] for l in open(os.path.join(N.REPO, "campaign_fresh_gravity", "CFG668_count_magnification", "redmapper_all_z01_06.tsv")) if l[:1].strip() and l[0] in "0123456789" and len(l.split("\t")) == 4]); s = (R[:, 2] < .15) & (R[:, 3] > 25); R = R[s]; dd, ii = N.T.query(N.vec(R[:, 0], R[:, 1]), distance_upper_bound=math.radians(3 / 3600)); num = []
for (a, b, z, lam), hit, i in zip(R, np.isfinite(dd), ii):
    rl = (lam / 100) ** .2 / .7
    if not N.covered(a, b, z, rl): continue
    zz = float(N.G["Z"][i]) if hit and N.SP[i] and abs(N.G["Z"][i] - z) < .03 else z; g = N.gather(a, b, zz, rl, not (hit and N.SP[i])); one_ = (N.L0 > 10 ** (.4 * (19.85 + 4.65))).astype(float); rd = one_ * (N.G["G_R"] > .75); out = [];
    for m in (one_, rd): c, sat, cyl, bk, k, j = N.count(g, N.STK, m, cut=0); out.append((0 if not np.isfinite(c) else c) + cyl - bk)
    num.append((lam, *out, hit, bool(hit and N.SP[i])))
w = np.array(num, float); bt = np.random.default_rng(3); e = [np.std([w[k, c].sum() / w[k, 0].sum() for k in bt.integers(0, len(w), (1000, len(w)))]) for c in (1, 2)]; P(f"\n--- redMaPPer, z 0.10 to 0.15, richness > 25: {len(w)} clusters covered; members above 0.2 L* counted per unit richness: all colours {w[:, 1].sum() / w[:, 0].sum():.2f} +- {e[0]:.2f}, red {w[:, 2].sum() / w[:, 0].sum():.2f} +- {e[1]:.2f}; central galaxy in the table {w[:, 3].mean():.2f}, with a spectrum {w[:, 4].mean():.2f}"); RES["redmapper"] = [w[:, 1].sum() / w[:, 0].sum(), w[:, 2].sum() / w[:, 0].sum(), float(w[:, 3].mean()), len(w)]
# ---- Akino's own clusters (HSC-XXL) that the table covers
XX = [l.rstrip("\n").split("\t") for l in open(os.path.join(N.REPO, "_external_data", "cag2", "hscxxl_table2.tsv")) if l.strip() and l[0] != "#" and l.split("\t")[0].strip().isdigit()]; q = []
for l in XX:
    a, b, z = float(l[2]), float(l[3]), float(l[4])
    try: M = float(l[21]) * 1e14 if l[21].strip() else float(l[17]) * 1e14
    except ValueError: continue
    if not .03 < z < .25 or not M > 0: continue
    r5 = (3 * M / (4 * math.pi * 500 * N.C.critical_density(z).to("Msun/Mpc3").value)) ** (1 / 3)
    if not N.covered(a, b, z, r5): continue
    o = one("XXL", a, b, z, r5); cb = N.A22B(M, z); lost = not np.isfinite(o["cen"]); q.append(((cb if lost else o["cen"]) + o["sat"], N.A22(M, z, 0.), o["cen"], cb, M, z))
v = np.array(q)
if len(v) > 4: bs = [math.log10(v[k, 0].sum() / v[k, 1].sum()) for k in bt.integers(0, len(v), (2000, len(v)))]; P(f"\n--- Akino's own HSC-XXL clusters covered here, z < 0.25: {len(v)} (median M500 {np.median(v[:, 4]):.1e}, z {np.median(v[:, 5]):.2f}): counted over their relation, sums {math.log10(v[:, 0].sum() / v[:, 1].sum()):+.3f} +- {np.std(bs):.3f}, medians {np.median(np.log10(v[:, 0] / v[:, 1])):+.3f}; central {np.nanmedian(np.log10(v[:, 2] / v[:, 3])):+.3f}"); RES["XXL"] = [math.log10(v[:, 0].sum() / v[:, 1].sum()), float(np.std(bs)), len(v)]
json.dump(RES, open(os.path.join(HERE, "cld08_known.json"), "w"), indent=1, default=float); open(os.path.join(HERE, "cld08_known.out"), "w").write("\n".join(OUT) + "\n")
