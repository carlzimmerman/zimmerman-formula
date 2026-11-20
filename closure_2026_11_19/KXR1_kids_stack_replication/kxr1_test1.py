"""KXR1 test 1 grading (FROZEN_CRITERIA.md + AMENDMENTS A2, A3): the eRASS1 team's own KiDS-1000 stacked g_t profile
(Kleinebreil et al. 2025, read by kxr1_k24_extract.py) against the record's stack slope and form B's slope; and the
record's own pipeline on the SAME clusters (all 326, z 0.1-0.3 / 0.3-0.5) at the same two radii.
Usage: python -I kxr1_test1.py [--mutate]   (--mutate: team points' radii reversed; the slope sign must flip)"""
import os, sys, json, math, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.dirname(os.path.dirname(HERE)); RB = os.path.join(REPO, "rebuild_2026_10_22")
MUT = "--mutate" in sys.argv; TAG = "_MUTATE" if MUT else ""; OUT = []
def P(s=""): print(s, flush=True); OUT.append(str(s))
K = json.load(open(os.path.join(HERE, "k24_extracted.json"))); IR = json.load(open(os.path.join(HERE, "kxr1_internal_results.json")))
S_D = IR["KA1"]["base"]["s_d"]; SIG_D = IR["C1"]["h0672"]["s_hon"]; S_B = {f: IR["KA1"]["formB"]["h0672"][f]["s_B"] for f in ("0.034", "0.0615")}
RBIN = [0.875 + 0.25 * k for k in range(7)]; IA, IB = 3, 6   # A3: R 1.625 and 2.375 Mpc
RES = {"mutate": MUT}
def common_slope(pairs):
    """pairs: list of (t1, g1, s1, t2, g2, s2); model g = A_i (t / t1)^s per pair, common s, free A_i; profile chi^2 on a grid."""
    sg = np.linspace(-6, 6, 4801); chi = np.zeros_like(sg)
    for t1, g1, s1, t2, g2, s2 in pairs:
        r = (t2 / t1) ** sg; w1, w2 = 1 / s1 ** 2, 1 / s2 ** 2
        A = (w1 * g1 + w2 * g2 * r) / (w1 + w2 * r ** 2); chi += w1 * (g1 - A) ** 2 + w2 * (g2 - A * r) ** 2
    i = int(np.argmin(chi)); ok = chi <= chi[i] + 1; lo, hi = sg[ok].min(), sg[ok].max()
    return float(sg[i]), float(lo), float(hi), float(chi[i]), (hi - lo) / 2, bool(lo > sg[0] and hi < sg[-1])
def word(s, e):
    z_d = (s - S_D) / math.hypot(e, SIG_D); z_b = (s - S_B["0.034"]) / e
    if abs(z_d) <= 1.5 and abs(z_b) > 2: return "AGREES", z_d, z_b
    if abs(z_b) <= 1.5 and abs(z_d) > 2: return "DISAGREES", z_d, z_b
    return "NO VERDICT", z_d, z_b
P("KXR1 test 1: Kleinebreil et al. 2025 stacked KiDS-1000 g_t of eRASS1 clusters (all clusters, not M3); kappa = 1/2 FITTED; not theory closed")
P(f"record M3: s_d {S_D:+.3f} +- {SIG_D:.3f}; form B s_B {S_B['0.034']:+.3f} / {S_B['0.0615']:+.3f} (f* 0.034 / 0.0615; canonical = alt)")
PAN = {}
for key, pts in K["gt"].items():
    tb, zb = key.split("|"); th = np.array([p["theta_arcmin"] for p in pts]); g = np.array([p["gt"] for p in pts]); s = np.array([p["sig"] for p in pts])
    rat = th / np.array(RBIN); PAN[key] = (th, g, s); RES.setdefault("theta_over_R_spread", {})[key] = float(rat.max() / rat.min() - 1)
    if MUT: th = th[::-1]
    a, b = IA, IB; sl = math.log(g[b] / g[a]) / math.log(th[b] / th[a]) if g[a] > 0 and g[b] > 0 else float("nan")
    cs = common_slope([(th[a], g[a], s[a], th[b], g[b], s[b])])
    RES.setdefault("panels", {})[key] = dict(g=[g[a], g[b]], sig=[s[a], s[b]], theta=[th[a], th[b]], slope_points=sl, slope_fit=cs[0], ci68=[cs[1], cs[2]])
    P(f"  {key:16s}: theta/R spread {rat.max()/rat.min()-1:.3%}; g(1.625) {g[a]:.4f} +- {s[a]:.4f}, g(2.375) {g[b]:.4f} +- {s[b]:.4f}; slope {cs[0]:+.2f} [{cs[1]:+.2f}, {cs[2]:+.2f}]")
P("\nGraded (A3): common slope over tomographic bins 3-5, per z bin and joint z 0.1-0.5")
for lab, keys in (("z 0.1-0.3", [k for k in PAN if k.endswith("0.1-0.3")]), ("z 0.3-0.5", [k for k in PAN if k.endswith("0.3-0.5")]),
                  ("z 0.1-0.5 joint", [k for k in PAN if not k.endswith("0.5-0.8")]), ("z 0.5-0.8 (reported)", [k for k in PAN if k.endswith("0.5-0.8")])):
    pr = []
    for k in keys:
        th, g, s = PAN[k]; th = th[::-1] if MUT else th; pr.append((th[IA], g[IA], s[IA], th[IB], g[IB], s[IB]))
    sl, lo, hi, c2, e, bounded = common_slope(pr); w, zd, zb = word(sl, e)
    RES.setdefault("graded", {})[lab] = dict(slope=sl, ci68=[lo, hi], sig=e, chi2=c2, n_pairs=len(pr), bounded=bounded, word=w, Z_vs_record=zd, Z_vs_formB=zb)
    P(f"  {lab:22s}: slope {sl:+.2f} [{lo:+.2f}, {hi:+.2f}] (sigma {e:.2f}); Z vs record M3 {zd:+.2f}, vs form B {zb:+.2f} -> {w}")
# ---------------------------------------------------------------- reported: power-law fit beyond 1.4 Mpc; A2 literal bracket
P("\nReported: power-law over all team points beyond 1.4 Mpc (R 1.625-2.375, 4 points per panel), common slope, joint z 0.1-0.5")
sg = np.linspace(-6, 6, 4801); chi = np.zeros_like(sg)
for k, (th, g, s) in PAN.items():
    if k.endswith("0.5-0.8"): continue
    t = th[3:]; gg = g[3:]; ss = s[3:]; w = 1 / ss ** 2
    for j, x in enumerate(sg):
        m = (t / t[0]) ** x; A = (w * gg * m).sum() / (w * m * m).sum(); chi[j] += (w * (gg - A * m) ** 2).sum()
i = int(np.argmin(chi)); ok = chi <= chi[i] + 1; RES["powerlaw_beyond_1.4"] = dict(slope=float(sg[i]), ci68=[float(sg[ok].min()), float(sg[ok].max())], chi2=float(chi[i]))
P(f"  slope {sg[i]:+.2f} [{sg[ok].min():+.2f}, {sg[ok].max():+.2f}], chi2 {chi[i]:.1f} for {6*4 - 6 - 1} dof")
from scipy.interpolate import PchipInterpolator
_zb = [0.510, 0.706, 0.934, 1.321, 1.484, 2.330]; _DMr = [13.588, 17.351, 21.576, 27.601, 30.512, 38.988]
_DHb = 21.863 + (21.863 - 19.455) / (0.706 - 0.510) * (0.510 - 0.295); _DMb = np.sqrt(7.942 ** 3 / (0.295 * _DHb)); _PCH = PchipInterpolator(np.r_[0, 0.295, _zb], np.r_[0, _DMb, _DMr])
def MPA(z): return float(_PCH(z)) * 101.54 / 0.672 / (1 + z) * math.pi / 10800   # Mpc per arcmin (F1's DM table)
P(f"  Mpc per arcmin at z 0.20 / 0.40: {MPA(0.2):.4f} / {MPA(0.4):.4f}")
pr = []
for k, (th, g, s) in PAN.items():
    if k.endswith("0.5-0.8"): continue
    zz = 0.20 if k.endswith("0.1-0.3") else 0.40
    Rlit = th * MPA(zz)   # A2 literal: arcmin -> Mpc at fixed z (F1 distances, h 0.672)
    a = int(np.argmin(abs(Rlit - 1.7))); b = int(np.argmin(abs(Rlit - 2.5))); pr.append((th[a], g[a], s[a], th[b], g[b], s[b]))
sl, lo, hi, c2, e, _ = common_slope(pr); RES["A2_literal"] = dict(slope=sl, ci68=[lo, hi], word=word(sl, e)[0])
P(f"  A2 literal radii bracket: slope {sl:+.2f} [{lo:+.2f}, {hi:+.2f}] -> {word(sl, e)[0]}")
# ---------------------------------------------------------------- the record's own pipeline on the same clusters
P("\nLike for like: the record's stack (X7 npz, boost-applied, h 0.672) of ALL its clusters in the team's z bins, bins 6-7 (1.71 / 2.49 Mpc)")
X = np.load(os.path.join(RB, "X7_cluster_core_significance", "x7_measure_percluster.npz")); i = 1
E = X["E"][:, i]; W = np.where(E < 1e8, 1 / E ** 2, 0.0); B = X["den"][:, i].sum(0) / X["den_r"][:, i].sum(0); n = W * B * (X["D"][:, i] - X["leakP"][:, 0, 0])
LR = math.log(math.sqrt(2.06 * 3.0) / math.sqrt(1.42 * 2.06)); EDG = np.logspace(np.log10(0.15), np.log10(3.0), 9); LR = math.log(math.sqrt(EDG[8] * EDG[7]) / math.sqrt(EDG[7] * EDG[6]))
def sl_(sel): d = n[sel].sum(0) / W[sel].sum(0); return math.log(d[7] / d[6]) / LR if d[6] > 0 and d[7] > 0 else float("nan")
z = np.asarray(X["z"], float); rg = np.random.default_rng(20261119)
for lab, sel, team in (("z 0.1-0.3", np.where((z >= 0.1) & (z < 0.3))[0], "z 0.1-0.3"), ("z 0.3-0.5", np.where((z >= 0.3) & (z <= 0.5))[0], "z 0.3-0.5"),
                       ("z 0.1-0.5", np.where((z >= 0.1) & (z <= 0.5))[0], "z 0.1-0.5 joint"), ("all 326", np.arange(len(z)), "z 0.1-0.5 joint")):
    s0 = sl_(sel); bs = np.array([sl_(sel[rg.integers(0, len(sel), len(sel))]) for _ in range(1000)]); e0 = float(np.nanstd(bs, ddof=1))
    T = RES["graded"][team]; zd = (T["slope"] - s0) / math.hypot(T["sig"], e0)
    w = "AGREES" if abs(zd) <= 1.5 else ("DISAGREES" if abs(zd) > 2 else "NO VERDICT")
    RES.setdefault("like_for_like", {})[lab] = dict(N=int(len(sel)), record_slope=s0, record_sig=e0, team_slope=T["slope"], team_sig=T["sig"], Z=zd, word=w)
    P(f"  {lab:10s} (N {len(sel)}): record slope {s0:+.2f} +- {e0:.2f}; team {T['slope']:+.2f} +- {T['sig']:.2f}; Z {zd:+.2f} -> {w}")
# ---------------------------------------------------------------- reported: survey differences on common clusters
P("\nReported: (survey - KiDS) / survey on the SAME clusters, mean over R >= 1.6 Mpc/h and tomographic bins (legend glyph dropped)")
for sv in ("HSC", "DES"):
    v = []; [v.extend(x for x in pts if x["R_Mpc_h"] >= 1.6 and x["sig"] > 0.1) for pts in K[f"diff_{sv}"].values()]
    rel = np.array([x["rel"] for x in v]); sg_ = np.array([x["sig"] for x in v]); w = 1 / sg_ ** 2; m = (w * rel).sum() / w.sum(); e = 1 / math.sqrt(w.sum())
    va = []; [va.extend(x for x in pts if x["sig"] > 0.1) for pts in K[f"diff_{sv}"].values()]; ra_ = np.array([x["rel"] for x in va]); wa = 1 / np.array([x["sig"] for x in va]) ** 2
    RES[f"diff_{sv}"] = dict(outer_mean=m, outer_sig=e, n=len(v), all_mean=float((wa * ra_).sum() / wa.sum()), all_sig=float(1 / math.sqrt(wa.sum())))
    P(f"  {sv}: outer mean {m:+.3f} +- {e:.3f} ({len(v)} points); all radii {RES[f'diff_{sv}']['all_mean']:+.3f} +- {RES[f'diff_{sv}']['all_sig']:.3f} (the paper's own global: DES -0.117 +- 0.066, HSC +0.212 +- 0.082)")
json.dump(RES, open(os.path.join(HERE, f"kxr1_test1_results{TAG}.json"), "w"), indent=1, default=float)
open(os.path.join(HERE, f"kxr1_test1{TAG}.out"), "w").write("\n".join(OUT) + "\n")
