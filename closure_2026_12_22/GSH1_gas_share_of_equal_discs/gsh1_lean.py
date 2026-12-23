#!/usr/bin/env python3
"""GSH1 addendum A1: does the lean of the width rule on gas share repeat in WALLABY, with ALFALFA's widths, and with one tilt for both speed and width? Rules: ADDENDUM_A1.md
python3 -B gsh1_lean.py   Information only. Adopts nothing; no gate word moves. kappa = 1/2 FITTED; not theory closed."""
import sys, os, csv, json, math, subprocess; sys.dont_write_bytecode = True
import gsh1 as A, numpy as np
B, P, D, LI, B2 = A.B, A.P, A.D, A.LI, A.B2; HERE = A.HERE; LN = P.LN; L10 = np.log10; mid = A.mid; S = P.Out(); R = {}
q = lambda *a: subprocess.run(["git", "-C", HERE, *a], capture_output=True, text=True).stdout.strip()
assert q("log", "-1", "--format=%h", "--", "ADDENDUM_A1.md") and not q("status", "--porcelain", "--", "ADDENDUM_A1.md"), "the addendum is not committed: nothing is run"
def fit(y, x, dp, e):
    """level, slope with width, lean on gas share; own scatter and clipping as in gsh1_width.py"""
    X = np.stack([np.ones(len(x)), x, dp], 1); best = None
    for s in np.linspace(0, 0.12, 61):
        w = 1 / (e ** 2 + s * s)
        for _ in range(8): N = np.linalg.inv((X.T * w) @ X); p = N @ (X.T * w) @ y; r = y - X @ p; w = 1 / (e ** 2 + s * s) * np.minimum(1, 2.5 / np.maximum(abs(r) / np.sqrt(e ** 2 + s * s), 1e-9))
        c = float((np.minimum((r * r) / (e ** 2 + s * s), 9) + np.log(e ** 2 + s * s)).sum())
        if best is None or c < best[0]: best = (c, p, N, s)
    return best
def lean(lab, y, x, dp, e):
    b = fit(y, x, dp, e); rng = np.random.default_rng(3301); bs = [fit(*(a[i] for a in (y, x, dp, e)))[1][2] for i in (rng.integers(0, len(y), len(y)) for _ in range(60))]; er = max(b[2][2, 2] ** .5, float(np.std(bs)))
    S(f"  {lab:66s} n {len(y):3d}: slope {b[1][1]:.3f}, own scatter {b[3]:.3f}, lean {b[1][2]:+.3f} +- {b[2][2, 2] ** .5:.3f} (redrawn galaxies {np.std(bs):.3f})"); R[lab] = dict(n=len(y), lean=float(b[1][2]), err=er, slope=float(b[1][1]), own=float(b[3])); return float(b[1][2]), er
# T: the frozen galaxies, tilt of the rotation curve for both
ns = {"__file__": os.path.join(HERE, "gsh1_width.py"), "__name__": "x"}; exec(open(os.path.join(HERE, "gsh1_width.py")).read().split("one = np.ones")[0], ns); g = lambda *a: [ns[k][ns["k"]] for k in a]; Y, X, DP, E = g("y", "x", "dp", "e"); lean("the frozen 128, atlas tilt for the width", Y, X, DP, E)
V, eV, inc, SR = g("V", "eV", "inc", "src"); W, eW = ns["T"]["W"][ns["j"]][ns["k"]], ns["T"]["eW"][ns["j"]][ns["k"]]; X1 = L10(W / 2 / np.sin(np.radians(inc)) / 150); E1 = np.sqrt((np.maximum(eV, 3.3) / V / LN) ** 2 + (eW / W / LN) ** 2)
lean("T: the same, tilt of the rotation curve for both", Y, X1, DP, E1); t = L10(np.sin(np.radians(inc)) / np.sin(np.radians(ns["il"][ns["k"]]))); S(f"      tilts alone: log sin(curve) - log sin(atlas) goes with gas share by {np.polyfit(DP, t, 1)[0]:+.3f}")
# A: ALFALFA's widths for SPARC and Apertif
na = {"__file__": os.path.join(HERE, "..", "DSC2_line_width_ladder", "dsc2_width.py"), "__name__": "x"}; exec(open(na["__file__"]).read().split("def fit(k)")[0], na); k, T, j = na["k"], na["T"], na["j"]; mg, ms = T["mhi"][j] + A.HE, T["msS"][j]; k = k & np.isfinite(mg) & np.isfinite(ms); mb = L10(10 ** ms + 10 ** mg); dp = mg - ms - mid(np.clip(mb, 8.5, 11.5)); lean("A: ALFALFA's widths, SPARC and Apertif, atlas tilt", na["y"][k], na["x"][k], dp[k], na["e"][k])
iA = np.array([c["inc"] for c in na["C"]], float); lean("A, tilt of the rotation curve for both", na["y"][k], L10(T["W"][j] / 2 / np.sin(np.radians(iA)) / 150)[k], dp[k], np.sqrt((np.maximum(np.array([c["eV"] for c in na["C"]], float), 3.3) / na["V"] / LN) ** 2 + (T["eW"][j] / T["W"][j] / LN) ** 2)[k])
# W: WALLABY
FO = os.path.join(B.REPO, "_external_data", "wrb1"); best, src = {}, {}; num = lambda s: float(s) if s not in ("", None, "null") else float("nan"); lst = lambda s: np.array([num(a) for a in s.split(",")])
for f in ("AS102.wallaby_pilot_dr1_kinmodel_cat_v01.csv", "AS102.wallaby_pdr2_kinematic_models_v01.csv"):
    for r in csv.DictReader(open(os.path.join(FO, f))): best[r["name"]] = r
for f in ("AS102.wallaby_pilot_dr1_sourcefind_cat_v01.csv", "AS102.wallaby_pdr2_sourcecatalogue_v01.csv"):
    for r in csv.DictReader(open(os.path.join(FO, f))): src[r["name"]] = r
rows = list(csv.DictReader(open(LI.SGA))); L = [LI.light(x) for x in rows]; sp = {LI.key(n) for n in P.meta()}; ra, dec = (np.array([a[c] for a in L], float) for c in ("ra", "dec")); ok = np.isfinite(ra) & np.isfinite(dec); ix = np.flatnonzero(ok); TR = B.cKDTree(B.xyz(ra[ok], dec[ok])); JL = json.load(open(os.path.join(HERE, "..", "APF1_apertif_fresh_outer_speeds", "apf1_light.json")))["fr"]; G = []; n_ = dict(models=len(best), flag=0, tilt=0, rings=0, atlas=0, light=0, mass=0)
for n, r in sorted(best.items()):
    if not num(r["qflag_model"]) <= 1: continue
    n_["flag"] += 1; i = num(r["inc_model"])
    if not 35 <= i <= 80: continue
    n_["tilt"] += 1; rad, v = lst(r["rad"]), lst(r["vrot_model"]); ev = np.hypot(lst(r["e_vrot_model"]), lst(r["e_vrot_model_inc"]))
    if len(v) < 3: continue
    n_["rings"] += 1; near = [ix[a] for a in TR.query_ball_point(B.xyz(np.array([num(r["ra_model"])]), np.array([num(r["dec_model"])]))[0], 2 * math.sin(math.radians(60 / 3600) / 2))]; cz = num(r["vsys_model"]); near = [a for a in near if not (L[a]["z"] > 0 and abs(L[a]["z"] * 299792.458 - cz) > 500)]
    if len(near) != 1 or LI.key(rows[near[0]]["galaxy"] or "-") in sp: continue
    a = L[near[0]]; n_["atlas"] += 1; s = src[n]; dist = num(s["dist_h"]); mh = num(s.get("log_m_hi_corr") or ""); mh = mh if np.isfinite(mh) else num(s["log_m_hi"])
    if not (a["fr"] > 0 and -0.3 < a["gr"] < 1.6 and dist > 0 and np.isfinite(mh)): continue
    n_["light"] += 1; ms = math.log10(0.5 * a["fr"] * dist ** 2) + JL["c0"] + JL["c1"] * (a["gr"] - 0.6); mg = mh + A.HE; mb = math.log10(10 ** ms + 10 ** mg)
    if mb < 8.5: continue
    n_["mass"] += 1; G.append(dict(n=n, V=v[-1], eV=ev[-1], r=rad[-1] * dist * 1e3 * math.pi / 648000, W=299792.458 * num(s["w50"]) / num(r["freq"]), inc=i, ms=ms, mg=mg, mb=mb, D=dist, ba=a["ba"]))
S("WALLABY: " + ", ".join(f"{a} {b}" for a, b in n_.items())); c = {a: np.array([g_[a] for g_ in G]) for a in G[0]}; dp = c["mg"] - c["ms"] - mid(np.clip(c["mb"], 8.5, 11.5)); y = L10(c["V"] / 150); x = L10(c["W"] / 2 / np.sin(np.radians(c["inc"])) / 150); e = np.sqrt((np.maximum(c["eV"], 3.3) / c["V"] / LN) ** 2 + (5.0 / c["W"] / LN) ** 2); S(f"      ordinary mass {np.percentile(c['mb'], 16):.2f} to {np.percentile(c['mb'], 84):.2f}, gas share away from the usual {np.mean(dp):+.2f} +- {np.std(dp):.2f}, rings {np.median([len(lst(best[a]['rad'])) for a in c['n']]):.0f}")
w, ew = lean("W: WALLABY, own speeds and widths, one tilt for both", y, x, dp, e); il = B2.tilt(c["ba"].astype(float)); k = np.isfinite(il) & (abs(il - c["inc"]) < 10) & (il >= 42) & (il <= 82)
if k.sum() > 14: lean("W, only where atlas and curve tilts agree, atlas tilt for the width", y[k], L10(c["W"] / 2 / np.sin(np.radians(np.clip(il, 40, 90))) / 150)[k], dp[k], np.hypot(e, np.radians(4) / np.tan(np.radians(np.clip(il, 40, 88))) / LN)[k])
l0, e0 = A.J["lean"], A.J["elean"]; gap = (w - l0) / math.hypot(ew, e0); word = "DOES NOT REPEAT" if abs(gap) > 2 else "REPEATS" if w < 0 else "CANNOT TELL"; ln = (l0 / e0 ** 2 + w / ew ** 2) / (1 / e0 ** 2 + 1 / ew ** 2); el = (1 / e0 ** 2 + 1 / ew ** 2) ** -0.5; S(f"WALLABY's lean against the frozen {l0:+.3f} +- {e0:.3f}: {gap:+.1f} joint errors: {word}. Together {ln:+.3f} +- {el:.3f}"); R["word"] = word; R["together"] = dict(lean=ln, err=el)
J1 = json.load(open(os.path.join(HERE, "gsh1.json")))
for ft in P.A0:
    m = J1[ft]["models"]["law"]; b = m["beta"] + ln - l0; er = math.sqrt(m["err"] ** 2 - e0 ** 2 + el ** 2); z = b / er; S(f"  [{ft:9s}] the law's beta with the two leans together {b:+.3f} +- {er:.3f} (z {z:+.1f}): {'HOLDS' if abs(z) <= 2 else 'STRAINED' if abs(z) <= 3 else 'BREAKS'}"); R["beta|" + ft] = dict(beta=b, err=er, z=z)
# resolved speeds with WALLABY
Q = D.rungs(); k = np.isin(Q["rung"], ("S", "P")); Q = {a: b[k] for a, b in Q.items()}; k = c["mb"] >= 9; Ms, Mg = 10 ** c["ms"][k], 10 ** c["mg"][k]; F = dict(r=np.r_[Q["r"], c["r"][k]], V=np.r_[Q["V"], c["V"][k]], Ms=np.r_[Q["Ms"], Ms], Mg=np.r_[Q["Mg"], Mg], st=np.r_[Q["st"], 1.12 * P.G * Ms / c["r"][k]], gs=np.r_[Q["gs"], 1.28 * P.G * Mg / c["r"][k]]); rung = np.r_[Q["rung"], np.full(k.sum(), "W")]; ms, mg = L10(F["Ms"]), L10(F["Mg"]); mb = L10(F["Ms"] + F["Mg"]); x = mg - ms - mid(np.clip(mb, 8.5, 11.5)); v = L10(F["V"]); sh = np.zeros(len(v))
for q_ in (rung != "W", rung == "W"): p = np.polyfit(mg[q_], ms[q_], 2); d = ms[q_] - np.polyval(p, mg[q_]); sh[q_] = -0.12 ** 2 / np.var(d) * d
rng = np.random.default_rng(3302)
for lab, q_ in (("WALLABY alone", rung == "W"), ("SPARC and Apertif (as frozen)", rung != "W"), ("all three", rung != "")):
    for m, ft in [("law", f) for f in P.A0] + [(m, "canonical") for m in ("count", "moster", "behroozi", "lensing")]:
        def ff(e2=1.0, s=0.0, g=0.0): u = 10 ** (sh * e2 + s); return D.fore(dict(F, Ms=F["Ms"] * u, st=F["st"] * u, Mg=F["Mg"] * 10 ** g, gs=F["gs"] * 10 ** g), m, P.A0[ft])
        h = lambda y, w=None: A.beta(y[q_], x[q_], np.maximum(mb[q_], 7.0), w, 0.5, 5); y = v - ff(); b = h(y); n = int(q_.sum()); st = np.std([h(y, np.bincount(rng.integers(0, n, n), minlength=n).astype(float)) for _ in range(300)]); sy = [h(v - ff(s=0.10)) - b, h(v - ff(g=0.04)) - b, 0.5 * (h(v - ff(1.78)) - h(v - ff(0.44)))]; er = float(np.sqrt(st ** 2 + sum(a * a for a in sy))); R[f"resolved|{lab}|{m}|{ft}"] = dict(n=n, beta=b, err=er, z=b / er); S(f"  resolved speeds, {lab:30s} n {n:3d} {m + (' ' + ft if m == 'law' else ''):14s} beta {b:+.3f} +- {er:.3f} (z {b / er:+.1f})" + ("" if m == "law" else "   [not in the addendum's rules, printed for comparison]"))
json.dump(R, open(os.path.join(HERE, "gsh1_lean.json"), "w"), indent=1, default=float); open(os.path.join(HERE, "gsh1_lean.out"), "w").write("\n".join(S.L) + "\nAdopts nothing. kappa = 1/2 FITTED; not theory closed.\n")
