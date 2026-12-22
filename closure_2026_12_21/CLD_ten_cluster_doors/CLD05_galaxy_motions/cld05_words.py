#!/usr/bin/env python3
"""CLD05 step 7: mock correction, errors, words and checks from runs/*.json and e2e/*.json (PLAN.md sections 5 to 7).   python3 -I cld05_words.py  -> cld05_words.out, cld05.json"""
import glob, json, math, os
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); LOG = []; OUT = {}; BV0 = math.log10(0.98) / 0.3361; EBV = math.log10(1.05) / 0.3361
def P(*a): s = " ".join(str(x) for x in a); print(s, flush=True); LOG.append(s)
def J(d, n): f = os.path.join(HERE, d, n + ".json"); return json.load(open(f)) if os.path.exists(f) else None
def mock(n):
    o = J("e2e", n); R = np.array(o["R"]); k = len(R); return dict(lev=R[:, 0].mean(), elev=R[:, 0].std(ddof=1) / math.sqrt(k), b=R[:, 1].mean(), eb=R[:, 1].std(ddof=1) / math.sqrt(k), one=(R[:, 0].std(ddof=1), R[:, 1].std(ddof=1)), bins=np.nanmean(R[:, 4:9], 0), r2=R[:, 9:11].mean(0), e2=R[:, 9:11].std(0, ddof=1) / math.sqrt(k), n=k, planted=o["planted"])
N0 = {"formb": mock("Lp0.00_bp0.00_s1"), "lcdm": mock("Lp0.00_bp0.00_s5_celllcdm_0.672"), "rap": mock("Lp0.00_bp0.00_s4_rap0.6"), "cut": mock("Lp0.00_bp0.00_s7_cut0.07"), "pt": mock("Lp0.00_bp0.00_s6_setX-COPpLoCuSSpCCCP")}
_r = np.array(J("e2e", "Lp0.00_bp0.00_s6_setX-COPpLoCuSSpCCCP")["R"])[:, 8]; N0["pt"].update(lev=float(np.nanmean(_r)), elev=float(np.nanstd(_r, ddof=1) / math.sqrt(len(_r))), b=0.0, eb=0.0)          # pointed set: level without a slope, as in cld05_main.py
for k, m in N0.items(): P(f"mock, nothing planted, {k:5s}: returns level {m['lev']:+.3f} +- {m['elev']:.3f}, slope {m['b']:+.3f} +- {m['eb']:.3f} (one run {m['one'][0]:.3f}, {m['one'][1]:.3f}); second route {m['r2'][0]:+.3f} {m['r2'][1]:+.3f}")
for n in ("Lp0.14_bp0.00_s2", "Lp0.14_b-0.25_s3"): m = mock(n); z = N0["formb"]; P(f"mock, planted level {m['planted'][0]:+.2f} and slope {m['planted'][1]:+.2f}: recovered {m['lev'] - z['lev']:+.3f} +- {math.hypot(m['elev'], z['elev']):.3f} and {m['b'] - z['b']:+.3f} +- {math.hypot(m['eb'], z['eb']):.3f}")
def corr(o, m, bv=True):
    l = o["lev"] - m["lev"] + BV0; b = o["b"] - m["b"]; el = math.sqrt(o["e_lev"] ** 2 + m["elev"] ** 2 + (0.3 * m["lev"]) ** 2 + (EBV ** 2 if bv else 0)); eb = math.sqrt(o["e_b"] ** 2 + m["eb"] ** 2 + (0.3 * m["b"]) ** 2); return l, el, b, eb
def wl(l, e): return "SIDES WITH HSC" if l >= .10 and l > 2 * e else "SIDES WITH KIDS AND POINTED" if abs(l) <= .07 and .14 - l > 2 * e else "UNDECIDED"
def wt(b, e): return "LIGHT CLUSTERS HEAVIER THAN FORM B" if b <= -.10 and b < -3 * e else "NO TREND" if abs(b) < .10 and e <= .04 else "UNDECIDED"
for cell, m, nm in (("canonical_0.672", "formb", "form B canonical, h 0.672"), ("canonical_0.686", "formb", "form B canonical, h 0.686"), ("alt_0.672", "formb", "form B alt, h 0.672"), ("alt_0.686", "formb", "form B alt, h 0.686"), ("lcdm_0.672", "lcdm", "standard cosmology, h 0.672"), ("lcdm_0.686", "lcdm", "standard cosmology, h 0.686")):
    o = J("runs", cell)
    if o is None: P(nm, "NOT RUN"); continue
    l, el, b, eb = corr(o, N0[m]); OUT[cell] = dict(level=l, e_level=el, e_level_stat=o["e_lev"], trend=b, e_trend=eb, e_trend_stat=o["e_b"], word_level=wl(l, el), word_trend=wt(b, eb), used=o["used"], galaxies=o["galaxies"], rho=o["rho"])
    P(f"{nm}: level at 13.7 {l:+.3f} +- {el:.3f} (statistics {o['e_lev']:.3f}): {wl(l, el)}; trend {b:+.3f} +- {eb:.3f} per dex (statistics {o['e_b']:.3f}): {wt(b, eb)}   [{o['used']} clusters, {o['galaxies']} galaxies]")
    P("    bins, mock-corrected (lg M_b, clusters, level, statistical error): " + "; ".join(f"{q[0]:.2f} {q[1]} {q[3] - z + BV0:+.3f} {q[4]:.3f}" for q, z in zip(o["bins"], N0[m]["bins"])))
    r, e = o["route2"], o["e_route2"]; z = N0[m]["r2"]; P(f"    second route (clipped gapper, {r[2]} clusters): level {r[0] - z[0] + BV0:+.3f} +- {e[0]:.3f}, trend {r[1] - z[1]:+.3f} +- {e[1]:.3f} (statistics)")
o = J("runs", "canonical_0.672"); L0 = OUT["canonical_0.672"]
for n, m, t in (("canonical_0.672_rap0.6", "rap", "aperture 0.1 to 0.6"), ("canonical_0.672_cut0.07", "cut", "gas errors below 0.07 dex"), ("canonical_0.672_orderL500", "formb", "ordered by L500 (mock slope of the gas-ordered run without noise, -0.09)")):
    q = J("runs", n)
    if q is None: P("check", t, "NOT RUN"); continue
    mm = dict(N0[m]); mm["b"] = -0.088 if "order" in n else mm["b"]; l, el, b, eb = corr(q, mm); OUT[n] = dict(level=l, e_level=el, trend=b, e_trend=eb); P(f"check, {t}: level {l:+.3f} +- {q['e_lev']:.3f}, trend {b:+.3f} +- {q['e_b']:.3f} (statistics)")
q = J("runs", "canonical_0.672_plant0.14")
if q: P(f"planted 0.14 dex in the data: level moves by {q['lev'] - o['lev']:+.3f} (should be +0.14 +- 0.03): {'PASS' if abs(q['lev'] - o['lev'] - .14) <= .03 else 'FAIL'}; trend moves by {q['b'] - o['b']:+.3f}")
q = J("runs", "canonical_0.672_shift3")
if q: P(f"clusters moved 3 deg on the sky: {q['used']} of {q['clusters']} with galaxies, {q['galaxies']} galaxies against background {q['background']:.0f}; ln evidence per cluster {q['evid']:.2f} against {o['evid']:.2f} on the real positions: {'PASS' if q['evid'] < 0.05 * o['evid'] else 'FAIL'}")
a, c = J("runs", "canonical_0.672_setX-COP+LoCuSS+CCCP_massref"), J("runs", "canonical_0.672_setX-COP+LoCuSS+CCCP"); z = N0["pt"]
if a and c:
    f = lambda q: (q["lev"] - z["lev"] + BV0, math.sqrt(q["e_lev"] ** 2 + z["elev"] ** 2)); l, e = f(a); tot = math.sqrt(e ** 2 + EBV ** 2 + (.3 * z["lev"]) ** 2); P(f"known answer, {a['used']} pointed clusters ({a['galaxies']} galaxies) against their hydrostatic or lensing masses: {l:+.3f} +- {e:.3f} (statistics), {tot:.3f} in all: {'PASS' if abs(l) < 2 * tot else 'FAIL'}")
    l2, e2 = f(c); P(f"the same clusters against form B from pointed gas: {l2:+.3f} +- {e2:.3f}"); dl = L0["level"] - l2; ed = math.sqrt(L0["e_level_stat"] ** 2 + e2 ** 2 + N0["formb"]["elev"] ** 2 + (.3 * (N0["formb"]["lev"] - z["lev"])) ** 2); P(f"eRASS1 at 13.7 minus pointed, form B (velocity bias drops out): {dl:+.3f} +- {ed:.3f}"); OUT["known"] = [l, e, tot]; OUT["pointed_formb"] = [l2, e2]; OUT["erass_minus_pointed"] = [dl, ed]
P("level on the simulation's own velocity scale (bias 0.98 instead of 1.00): add", round(-BV0, 3)); json.dump(OUT, open(os.path.join(HERE, "cld05.json"), "w"), indent=1); open(os.path.join(HERE, "cld05_words.out"), "w").write("\n".join(LOG) + "\n")
