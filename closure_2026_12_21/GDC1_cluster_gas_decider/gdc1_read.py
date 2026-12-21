#!/usr/bin/env python3
"""GDC1 read-out (FROZEN_CRITERIA.md, commit b832a2fdfc): checks, the word, the fragility list and the reported items.
    python3 -I gdc1_read.py       -> gdc1.out, gdc1.json          kappa = 1/2, 5.41 and L* FITTED; adopts nothing."""
import glob, json, math, os
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); TMP = os.path.join(HERE, "tmp"); REPO = os.path.dirname(os.path.dirname(HERE)); LG = np.round(np.arange(-0.6, 0.6 + 1e-9, 0.002), 4)
OUT = []; J = {}
def P(s=""): print(s); OUT.append(s)
J1 = lambda n: json.load(open(os.path.join(TMP, n)))
def dl(d, e):
    """inverse-variance mean with a DerSimonian-Laird scatter term"""
    d, e = np.asarray(d, float), np.asarray(e, float); w = 1 / e ** 2; m = (w * d).sum() / w.sum(); q = (w * (d - m) ** 2).sum(); c = w.sum() - (w ** 2).sum() / w.sum()
    t2 = max(0.0, (q - (len(d) - 1)) / c) if len(d) > 1 else 0.0; w = 1 / (e ** 2 + t2); return float((w * d).sum() / w.sum()), float(math.sqrt(1 / w.sum())), math.sqrt(t2)
def boot(d, e, fn, nb=2000, seed=17):
    rng = np.random.default_rng(seed); n = len(d); d, e = np.asarray(d), np.asarray(e); return float(np.std([fn(d[i], e[i]) for i in rng.integers(0, n, (nb, n))]))
mean = lambda d, e: dl(d, e)[0]; med = lambda d, e: float(np.median(d))
def word(D, s):
    if abs(D) <= 2 * s and D + 2 * s < 0.094: return "RAW ROUTE CONFIRMED"
    if D - 2 * s > 0: return "RAW ROUTE READS HIGH" if D + 2 * s >= 0.094 else "PARTLY HIGH"
    return "RAW ROUTE READS LOW" if D + 2 * s < 0 else "NOT DECIDED"
P("GDC1: raw eRASS1 photon gas against published Chandra / XMM gas on the same clusters (lg raw/published); X-ray data only; kappa = 1/2, 5.41 and L* FITTED")
# ---------------------------------------------------------------- checks
KA = [np.load(f) for f in sorted(glob.glob(os.path.join(TMP, "fit_ka_*.npz")))]; nm = np.concatenate([k["name"] for k in KA]); LL = np.concatenate([k["L"] for k in KA]); Mg = np.concatenate([k["Mg"] for k in KA]); net = np.concatenate([k["net"] for k in KA])
ST = json.load(open(os.path.join(REPO, "closure_2026_12_09", "RAW13b_g13a_slope_and_emissivity", "raw13b_apec_fit.json")))["sweep"]["central"]
tc = np.where(Mg < 7.37e12, 1, np.where(Mg < 1.73e13, 2, 3)); ok = True; dA = {}
for t in (1, 2, 3):
    d = float(LG[np.argmax(LL[tc == t, 0].sum(0))]); dA[t] = d; r = ST[str(t)]["d_s2777"]; ok &= abs(d - r) <= 0.003; P(f"KA tercile {t}: n {(tc == t).sum()}, d at slope 2.777 {d:+.3f}, RAW13b stored {r:+.3f} (best-slope {ST[str(t)]['d']:+.3f})")
P(f"KA {'PASS' if ok else 'FAIL'}"); R = J1("fit_PX.json"); kp = np.array(R["plant"]); m, s, _ = dl(kp[:, 0], kp[:, 1]); okp = abs(m - 0.10) <= 0.03
P(f"KP plant at +0.100 on {len(kp)} random positions: {m:+.3f} +- {s:.3f}: {'PASS' if okp else 'FAIL'}"); FIT = R["fit"]
def sample(sets, lab="central"):
    k = [n for n, o in FIT.items() if o["set"] in sets and lab in o["sweep"]]; return k, np.array([FIT[n]["sweep"][lab]["d"] for n in k]), np.array([FIT[n]["sweep"][lab]["e"] for n in k])
k, d, e = sample("P"); mu = np.array([R["mutate"][n][0] for n in k]); bites = np.std(mu) >= 2 * np.std(d); P(f"MUTATE (published masses permuted): rms {np.std(d):.3f} -> {np.std(mu):.3f}: {'BITES' if bites else 'DOES NOT BITE'}")
# ---------------------------------------------------------------- sample P
P("\nSample P (not X-COP) and sample X, one line per cluster: raw/published, and catalogue/published at the same radius")
for n, o in sorted(FIT.items(), key=lambda t: (t[1]["set"], -t[1].get("net", 0))):
    c = o["sweep"].get("central")
    if not c: P(f"  {o['set']} {n:20s} no background exposure"); continue
    cat = o.get("cat"); o["C"] = None if not cat or cat["edge"] else c["d"] - cat["d"]
    P(f"  {o['set']} {n:20s} z {o['z']:.3f} net {o['net']:7.0f} cts  raw/pub {c['d']:+.3f} +- {c['e']:.3f} (tables {', '.join(f'{a} {b:+.3f}' for a, b in zip(o['tabs'], c['per']))}){' EDGE' if c['edge'] else ''}" + (f"  raw/cat {cat['d']:+.3f} +- {cat['e']:.3f}  cat/pub {c['d'] - cat['d']:+.3f}" if cat else "  (no catalogue entry)"))
D, s_in, tau = dl(d, e); sD = boot(d, e, mean); W = word(D, sD) if ok and okp else "NOT EVALUABLE"
P(f"\nD = {D:+.4f} +- {sD:.4f} (bootstrap; formal {s_in:.4f}; scatter {tau:.3f}; n {len(d)}); median {np.median(d):+.4f} +- {boot(d, e, med):.4f}"); P(f"distance from 0: {D / sD:+.1f} sigma; from +0.094: {(D - 0.094) / sD:+.1f} sigma")
FR = {}
for lab in R["fit"][k[0]]["sweep"]:
    if lab == "central": continue
    _, a, b = sample("P", lab); x, y = mean(a, b), boot(a, b, mean); P(f"  {lab:10s} D {x:+.4f} +- {y:.4f}  {word(x, y)}")
    if word(x, y) != W: FR[lab] = word(x, y)
_, a, b = sample("PX"); x, y = mean(a, b), boot(a, b, mean); P(f"  {'+ X-COP':10s} D {x:+.4f} +- {y:.4f}  {word(x, y)} (n {len(a)})"); J["with_xcop"] = [x, y]
if word(x, y) != W: FR["X-COP added"] = word(x, y)
y = boot(d, e, med); w_ = word(float(np.median(d)), y)
if w_ != W: FR["median"] = w_
for i, n in enumerate(k):
    a, b = np.delete(d, i), np.delete(e, i); x, y = mean(a, b), boot(a, b, mean)
    if word(x, y) != W: FR[f"drop {n}"] = f"{word(x, y)} ({x:+.3f} +- {y:.3f})"
P(f"\nWORD: {W}{' [FRAGILE: ' + '; '.join(f'{a} -> {b}' for a, b in FR.items()) + ']' if FR else ''}")
# ---------------------------------------------------------------- reported
C = [(FIT[n]["C"], math.hypot(FIT[n]["sweep"]["central"]["e"], FIT[n]["cat"]["e"])) for n in k if FIT[n].get("C") is not None]; c, ce = map(np.array, zip(*C)); cm, cs = mean(c, ce), boot(c, ce, mean)
P(f"\n1. catalogue / published on sample P: C {cm:+.4f} +- {cs:.4f} (median {np.median(c):+.4f}, n {len(c)})"); kc = [n for n in k if FIT[n].get("C") is not None]; dc = np.array([FIT[n]["cat"]["d"] for n in kc]); de = np.array([FIT[n]["cat"]["e"] for n in kc])
P(f"   raw / catalogue on the same clusters: {mean(dc, de):+.4f} +- {boot(dc, de, mean):.4f} (lensing clusters: {dA[1]:+.3f} / {dA[2]:+.3f} / {dA[3]:+.3f})")
P("2. X-COP with the grader's shape and X-COP's own gas mass (4 keV | own T), and with X-COP's own profile:"); xs = []
for n, v in R["xcop_shape"].items():
    if v: P(f"   {n:7s} {v['shape_4keV'][0]:+.3f} | {v['shape_ownT'][0]:+.3f} ; own profile {R['xcop_own_profile'].get(n, float('nan')):+.3f}"); xs.append((v["shape_4keV"][0], v["shape_ownT"][0], R["xcop_own_profile"].get(n, np.nan)))
xs = np.array(xs); P(f"   medians {np.nanmedian(xs[:, 0]):+.3f} | {np.nanmedian(xs[:, 1]):+.3f} ; {np.nanmedian(xs[:, 2]):+.3f}")
E = J1("fit_E.json")["fit"]; g = [(o["sweep"]["central"]["d"], o["sweep"]["central"]["e"], o["cat"]["d"], o["cat"]["e"], o["cat"]["cts"], o["net"]) for o in E.values() if "central" in o["sweep"] and "cat" in o]; g = np.array(g)
for lab, m_ in (("all", g[:, 4] > 0), ("below 100 counts", g[:, 4] < 100)):
    a, b = g[m_, 0], g[m_, 1]; a2, b2 = g[m_, 2], g[m_, 3]; P(f"3. raw / eFEDS deep, {lab}: n {m_.sum()}, mean {mean(a, b):+.4f} +- {boot(a, b, mean):.4f}, median {np.median(a):+.4f} +- {boot(a, b, med):.4f}; raw / catalogue on the same: mean {mean(a2, b2):+.4f}, median {np.median(a2):+.4f}")
H = J1("fit_H.json"); J["H"] = H["stack"]; P("4. HSC lensing clusters in the tiles, raw / catalogue by gas tercile: " + "; ".join(f"{t} (n {v['n']}) {v['d_s2825'][0]:+.3f} +- {v['d_s2825'][1]:.3f}" for t, v in sorted(H["stack"].items())))
for t in (1, 2, 3):
    m_ = tc == t; o = np.argsort(-net * m_)[: m_.sum()]; h = m_.sum() // 2; B, Fa = o[:h], o[h:]; q = [LG[np.argmax(LL[i, 0].sum(0))] for i in (B, Fa)]; top = o[: max(1, m_.sum() // 10)]
    P(f"5. tercile {t}: bright half {q[0]:+.3f} ({net[B].sum():.0f} net cts), faint half {q[1]:+.3f} ({net[Fa].sum():.0f}); without the brightest tenth {LG[np.argmax(LL[np.setdiff1d(o, top), 0].sum(0))]:+.3f}"); J[f"split{t}"] = [float(q[0]), float(q[1])]
A4 = [math.log10(x) for x in (1.406047524129914, 1.2941958414499861, 1.241652307592411)]
J.update(word=W, fragile=FR, D=D, sD=sD, median=float(np.median(d)), n=len(d), C=[cm, cs], KA=bool(ok), KP=bool(okp), bites=bool(bites), lgF_A4=A4, lgF_cal=[a - D for a in A4], fit=FIT)
P(f"\nHands to MIC1: lg F_cal = " + " / ".join(f"{a - D:+.4f}" for a in A4) + f" (A4 {A4[0]:+.4f} / {A4[1]:+.4f} / {A4[2]:+.4f} minus D), bracket +- {sD:.4f}")
json.dump(J, open(os.path.join(HERE, "gdc1.json"), "w"), indent=1); open(os.path.join(HERE, "gdc1.out"), "w").write("\n".join(OUT) + "\n")
