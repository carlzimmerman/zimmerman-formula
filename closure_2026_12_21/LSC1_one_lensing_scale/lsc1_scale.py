#!/usr/bin/env python3
"""LSC1 parts A and B (FROZEN_CRITERIA.md, commit a272e0bb4e): HSC against KiDS on eRASS1 clusters, and pointed against survey lensing on heavy clusters.
    python3 -I lsc1_scale.py  -> lsc1_scale.out, lsc1_scale.json     No theory of gravity enters except the halo template used as a relay.
kappa = 1/2, 5.41 and L* FITTED; adopts nothing."""
import json, math, os, sys
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[v] = "1"
sys.dont_write_bytecode = True
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.dirname(os.path.dirname(HERE)); UP = os.path.join(REPO, "closure_2026_11_19"); OUT = []; RES = {}
def P(s=""): print(s, flush=True); OUT.append(s)
def ro(path, cut, name):
    src = open(path).read(); src = src[:src.index(cut)]; a = sys.argv; sys.argv = [path]; ns = {"__file__": path, "__name__": name}; exec(compile(src, name, "exec"), ns); sys.argv = a; return ns
E = ro(os.path.join(UP, "ESH1_erass1_independent_shear_outer", "esh1_grade.py"), "RES = dict(tag=TAG", "esh1_ro"); cosmo, conc, NFW = E["cosmo"], E["concentration"], E["profile_nfw"].NFWProfile; H7 = cosmo.h
CAL = json.load(open(os.path.join(HERE, "lsc1_calib.json"))); RB = os.path.join(REPO, "rebuild_2026_10_22"); ED = np.logspace(np.log10(0.15), np.log10(3.0), 9); BANDS = {"IN": (0.46, 1.42, [3, 4, 5]), "OUT": (1.42, 3.05, [6, 7]), "ALL": (0.46, 3.05, [3, 4, 5, 6, 7])}
def c500(M, z, cm="diemer19"): return conc.concentration(M * H7, "500c", z, model=cm)
def Mr(M, c, z, mdef, r): return NFW(M=M * H7, c=c, z=z, mdef=mdef).enclosedMass(np.asarray(r) * 1e3 * H7) / H7
SUBR = [np.linspace(ED[b], ED[b + 1], 9) for b in range(8)]; RALL = np.concatenate(SUBR)
def binned(M, c, z, mdef, twoh=True):
    v = E["nfw_model"](M, c, z, mdef, RALL, True, E["lens_w"](z)["Lz"], twoh).reshape(8, 9); r = RALL.reshape(8, 9); return (v * r).sum(1) / r.sum(1)
class KiDS:
    def __init__(s, path, f, boost=True, corr=False):
        X = np.load(path, allow_pickle=True); s.name = [str(x).replace("1eRASS ", "").strip() for x in X["name"]]; s.z = np.asarray(X["z"], float); s.M = np.asarray(X["M500"], float) * 1e13; s.mg = np.asarray(X["Mgas500"], float); f = np.ones(len(s.z)) if f is None else np.interp(s.z, CAL["zl"], f)
        W = np.where(X["E"][:, 0] < 1e8, 1 / X["E"][:, 0] ** 2, 0); B = X["den"][:, 0].sum(0) / X["den_r"][:, 0].sum(0) if boost else np.ones(8); s.WB = W * B; leak = X["leakP"][:, 1, 0] * 0.70 / 0.686; s.nv = s.WB * (X["D"][:, 0] - leak) * f[:, None]; s.nx = s.WB * X["Dx"][:, 0] * f[:, None]; s.E = X["E"][:, 0]; s.B = B; s.WB = W if corr else s.WB       # corr: boost multiplies the data only, as in the gate's grader
LEGP = os.path.join(REPO, "closure_2026_12_09", "KLC1_kids_legacy_cluster_outer_shear_g13a", "set_LEGACY", "x7_measure_percluster.npz"); K1P = os.path.join(RB, "X7_cluster_core_significance", "x7_measure_percluster.npz")
KD = {"Legacy, calibrated": KiDS(LEGP, CAL["LEGACY"]["bin"]), "Legacy, n(z) carried": KiDS(LEGP, CAL["LEGACY"]["carried"]), "Legacy, mean shift only (R = 1)": KiDS(LEGP, CAL["LEGACY"]["shift"]), "Legacy, as in the record": KiDS(LEGP, None), "Legacy, calibrated, no boost": KiDS(LEGP, CAL["LEGACY"]["bin"], False), "Legacy, calibrated, boost on data": KiDS(LEGP, CAL["LEGACY"]["bin"], corr=True), "KiDS-1000, calibrated": KiDS(K1P, CAL["K1000"]["bin"]), "KiDS-1000, calib., boost on data": KiDS(K1P, CAL["K1000"]["bin"], corr=True), "KiDS-1000, as in the record": KiDS(K1P, None)}
k0 = KD["Legacy, calibrated"]; TM = np.array([binned(M, c500(M, z), z, "500c") for M, z in zip(k0.M, k0.z)])
rng = np.random.default_rng(20261221); NB = 3000; P("LSC1 parts A and B: one lensing scale? kappa = 1/2, 5.41 and L* FITTED; adopts nothing; no theory of gravity is graded here")
# ---------------- HSC side
A63 = [c for c in E["A63"]]; HB = {b: E["ZB"][b] for b in ("H_z1", "H_z2")}; use = [c for b in HB for c in HB[b] if c["M500cat"] > 0]
def hsc_level(fn, lo, hi, bins=("H_z1", "H_z2"), rdiv=1.0):
    L, s = [], []
    for b in bins:
        R, d, e = E["dset"](b); R = R / rdiv; o = E["stat"](R, d, e, E["stack"]([c for c in E["ZB"][b] if c["M500cat"] > 0], R, fn), lo, hi); L.append(o["L"]); s.append(o["sL"])
    w = 1 / np.array(s) ** 2; return float((w * np.array(L)).sum() / w.sum()), float(1 / math.sqrt(w.sum()))
def hsc_scatter(lo, hi):
    r = np.exp(np.linspace(np.log(lo), np.log(hi), 12)); a = np.array([c["W"] * E["model_lcdm_wl"](c, r).mean() for c in use]); b = np.array([c["W"] * E["model_lcdm_cat"](c, r).mean() for c in use]); i = rng.integers(0, len(use), (NB, len(use))); return float(np.std(np.log10(a[i].sum(1) / b[i].sum(1)))), b
st = json.load(open(os.path.join(UP, "ESH1_erass1_independent_shear_outer", "esh1_results.json")))["sets"]; ka1 = 0.0
for b in ("H_z1", "H_z2", "H_z3"):
    R, d, e = E["dset"](b); g = E["grade"](R, d, e, E["stack"](E["ZB"][b], R, E["model_lcdm_cat"])); q = st[b]["lcdm"]["cat_M500"]; ka1 = max(ka1, abs(g["out"]["L"] - q["out"]["L"]), abs(g["anc"]["L"] - q["anc"]["L"]))
P(f"KA1 ESH1's catalogue-mass readings on HSC reproduced: max |d| {ka1:.5f} dex: {'PASS' if ka1 <= .001 else 'FAIL'}")
rt = json.load(open(os.path.join(UP, "RT20_red_team_outer_cluster_shear", "rt20_results.json")))["tab"]; X = np.load(K1P, allow_pickle=True); W = np.where(X["E"][:, 1] < 1e8, 1 / X["E"][:, 1] ** 2, 0); WB = W * (X["den"][:, 1].sum(0) / X["den_r"][:, 1].sum(0)); n = WB * (X["D"][:, 1] - X["leakP"][:, 0, 0]); T3 = np.digitize(k0.mg, np.quantile(k0.mg, [1 / 3, 2 / 3])) == 2; v = n[T3][:, 6:8].sum() / WB[T3][:, 6:8].sum(); q = rt["h0672|centre: duffy08, sum|M3|OUTER 1.42-3"]["data"]; P(f"KA2 RT20's KiDS-1000 heavy-tercile outer stack: {v:.4f} against {q:.4f}: {'PASS' if abs(v / q - 1) <= 1e-6 else 'FAIL'}")
# ---------------- part A, relay
Mh = np.array([c["M500cat"] * 1e13 for c in use]); lo, hi = Mh.min(), Mh.max()
def relay(k, band, bstrap=NB, nv=None, HL=None):
    a, b, bins = BANDS[band]; nv = k.nv if nv is None else nv; sH, bH = HS[band]; o = np.argsort(Mh); cum = np.cumsum(bH[o]) / bH.sum(); ed = [Mh[o][np.searchsorted(cum, q)] for q in (1 / 3, 2 / 3)]; hb = np.digitize(Mh, ed); share = np.array([bH[hb == j].sum() for j in range(3)]) / bH.sum()
    I = np.where((k.z > .1) & (k.z <= .4) & (k.M >= lo) & (k.M <= hi))[0]; kb = np.digitize(k.M[I], ed); N_, T_ = nv[I][:, bins].sum(1), (k.WB * TM)[I][:, bins].sum(1)
    def r(ix): B = kb[ix]; t = np.array([T_[ix][B == j].sum() for j in range(3)]); m = np.array([N_[ix][B == j].sum() for j in range(3)]); return (share * m / t).sum()
    c = r(np.arange(len(I))); s = np.std([r(rng.integers(0, len(I), len(I))) for _ in range(bstrap)]) / c / math.log(10) if bstrap else 0; L, sL = HA[band] if HL is None else HL; return L - math.log10(c), math.sqrt(sL ** 2 + sH ** 2 + s ** 2), math.log10(c), s, len(I)
HA = {b: hsc_level(E["model_lcdm_cat"], *BANDS[b][:2]) for b in BANDS}; HS = {b: hsc_scatter(*BANDS[b][:2]) for b in BANDS}
P(f"\nA. Relay: HSC ({len(use)} clusters, 0.1 < z <= 0.4) and KiDS over the same catalogue-mass template, in dex; delta = HSC - KiDS; published +0.0835 +- 0.029"); P(f"{'KiDS stack':34s} " + "   ".join(f"{b:>3s}: HSC    KiDS   delta" for b in BANDS)); A = {}
for lab, k in KD.items(): A[lab] = {b: relay(k, b) for b in BANDS}; P(f"{lab:34s} " + "   ".join(f"{HA[b][0]:+.3f} {A[lab][b][2]:+.3f} {A[lab][b][0]:+.3f}+-{A[lab][b][1]:.3f}" for b in BANDS) + (f"   n {A[lab]['ALL'][4]}" if lab == "Legacy, calibrated" else ""))
def wA(d, s): return "OFFSET CONFIRMED" if d >= .04 and d / s >= 2 else "NO OFFSET" if d <= .04 and (0.0835 - d) / math.hypot(s, .029) >= 2 else "NO VERDICT"
WA = {l: wA(*A[l]["ALL"][:2]) for l in A}; P("words: " + "; ".join(f"{l}: {w}" for l, w in WA.items())); P(f"WORD A: {WA['Legacy, calibrated']}{' [FRAGILE]' if len(set(WA.values())) > 1 else ''}")
P("boost factor per radial bin: Legacy " + " ".join(f"{x:.3f}" for x in KD["Legacy, calibrated"].B) + "; KiDS-1000 " + " ".join(f"{x:.3f}" for x in KD["KiDS-1000, calibrated"].B))
def paired(a, b, band):
    J = np.where((k0.z > .1) & (k0.z <= .4) & (k0.M >= lo) & (k0.M <= hi))[0]; bins = BANDS[band][2]; q = [(k.nv[J][:, bins].sum(1), (k.WB * TM)[J][:, bins].sum(1)) for k in (KD[a], KD[b])]; ix = rng.integers(0, len(J), (NB, len(J))); f = lambda i: np.log10((q[0][0][i].sum(-1) / q[0][1][i].sum(-1)) / (q[1][0][i].sum(-1) / q[1][1][i].sum(-1))); return float(f(np.arange(len(J)))), float(np.std(f(ix)))
RES["paired"] = {}; P("same clusters, KiDS-1000 over Legacy, dex (paired bootstrap, not in the frozen list):")
for a, b in (("KiDS-1000, as in the record", "Legacy, as in the record"), ("KiDS-1000, calibrated", "Legacy, calibrated"), ("KiDS-1000, calib., boost on data", "Legacy, calibrated, boost on data")): v = {x: paired(a, b, x) for x in BANDS}; RES["paired"][a] = v; P(f"  {a:34s} " + "  ".join(f"{x} {v[x][0]:+.3f} +- {v[x][1]:.3f}" for x in BANDS))
nm = {c["name"]: c for c in A63 if c["M200WL"]}; I = [i for i, x in enumerate(k0.name) if x in nm]; TW = np.zeros_like(TM)
for i in I: c = nm[k0.name[i]]; TW[i] = binned(c["M200WL"] * 1e14, c["c200WL"], c["z"], "200c", False)
P(f"\nA. Direct, {len(I)} clusters in both lists: KiDS stack over HSC's own halo fits"); I = np.array(I); RES["direct"] = {}
one = lambda c, r: E["nfw_model"](c["M200WL"] * 1e14, c["c200WL"], c["z"], "200c", r, True, c["Lz"], False)
for b in BANDS:
    a = hsc_level(one, *BANDS[b][:2], bins=("H_z1", "H_z2", "H_z3")); t = []
    for lab in ("Legacy, calibrated", "KiDS-1000, calibrated", "Legacy, as in the record"):
        k = KD[lab]; N_, T_ = k.nv[I][:, BANDS[b][2]].sum(1), (k.WB * TW)[I][:, BANDS[b][2]].sum(1); ix = rng.integers(0, len(I), (NB, len(I))); c = N_.sum() / T_.sum(); s = np.std(N_[ix].sum(1) / T_[ix].sum(1)) / c / math.log(10); d = a[0] - math.log10(c); RES["direct"][f"{lab}|{b}"] = [d, math.hypot(s, a[1])]; t.append(f"{lab} {d:+.3f} +- {math.hypot(s, a[1]):.3f}")
    P(f"  {b:3s} HSC - KiDS: " + "; ".join(t) + f"   (HSC stack over its fits {a[0]:+.3f})")
# ---------------- checks for part A
qe = A["Legacy, calibrated"]["ALL"][3]; I0 = (k0.WB > 0)
def mocks(n, seed, scat=0.0):
    g = np.random.default_rng(seed); o = []
    for m in range(n): amp = 10 ** (g.normal(0, scat, len(k0.z)) - .5 * math.log(10) * scat ** 2)[:, None] if scat else 1.0; noise = np.where(I0, k0.WB * g.normal(0, np.where(k0.E < 1e8, k0.E, 0)), 0); o.append(relay(k0, "ALL", 0, k0.WB * TM * 10 ** -.10 * amp + noise, (0.0, HA["ALL"][1]))[0])
    return float(np.mean(o)), float(np.std(o))
m1, m2, m3 = mocks(200, 200), mocks(4000, 4000), mocks(4000, 4001, .15); okm = lambda m: abs(m[0] - .10) <= .015 and abs(m[1] / qe - 1) <= .30
P(f"\nKP plant -0.10 dex, quoted KiDS error {qe:.4f}: 200 mocks (as frozen) {m1[0]:+.3f} +- {m1[1]:.4f}, scatter off by {abs(m1[1] / qe - 1):.2f} (limit 0.30): {'PASS' if okm(m1) else 'FAIL'}; 4000 mocks {m2[0]:+.3f} +- {m2[1]:.4f}, off by {abs(m2[1] / qe - 1):.3f}: {'PASS' if okm(m2) else 'FAIL'}")
P(f"   the mocks carry shape noise only; with 0.15 dex of real cluster-to-cluster scatter added {m3[0]:+.3f} +- {m3[1]:.4f}, off by {abs(m3[1] / qe - 1):.3f}: {'PASS' if okm(m3) else 'FAIL'} (explanation, not the frozen check)"); RES["KP"] = dict(quoted=qe, m200=m1, m4000=m2, scatter015=m3, word="PASS" if okm(m2) else "FAIL")
J = (k0.z > .1) & (k0.z <= .4); a = k0.nx[J][:, 3:8].sum(1); t = (k0.WB * TM)[J][:, 3:8].sum(1); ix = rng.integers(0, len(a), (NB, len(a))); c, s = a.sum() / t.sum(), np.std(a[ix].sum(1) / t[ix].sum(1)); P(f"NULL cross shear over template {c:+.3f} +- {s:.3f}: {'PASS' if abs(c / s) <= 3 else 'FAIL'}")
mu = hsc_level(E["model_lcdm_cat"], 0.46, 3.05, rdiv=0.7)[0]; P(f"MUTATE HSC radii / 0.7: HSC level {HA['ALL'][0]:+.3f} -> {mu:+.3f}: {'BITES' if abs(mu - HA['ALL'][0]) > .05 else 'DOES NOT BITE'}")
# ---------------- part B
D1 = json.load(open(os.path.join(UP, "CAG2_per_cluster_lensing_amplitude", "cag2_d1.json")))["D1"]; ROW = {k: D1[k]["rows"] for k in ("S1", "S2")}
def pointed(cm="diemer19", ap="lens", only=None, boot=NB):
    q = {}
    for k in ("S1", "S2"):
        a, b, n_ = [], [], []
        for r in ROW[k]:
            Mc = r["M500_cat"] * 1e14; cc = c500(Mc, r["z"], cm); rr = r["r500WL"] if ap == "lens" else r["R500_cat"]; ml = r["M_lens"] * 1e14; a.append(ml if ap == "lens" else float(Mr(ml, c500(ml, r["z"], cm), r["z"], "500c", rr))); b.append(float(Mr(Mc, cc, r["z"], "500c", rr))); n_.append(r["erass"])
        q[k] = (np.array(a), np.array(b), n_)
    ks = [only] if only else ["S1", "S2"]; U = sorted({x for k in ks for x in q[k][2]}); v = lambda k, w: math.log10((w * q[k][0]).sum() / (w * q[k][1]).sum()); c = np.mean([v(k, np.ones(len(q[k][0]))) for k in ks]); bs = []
    for _ in range(boot): cnt = dict(zip(*np.unique(rng.integers(0, len(U), len(U)), return_counts=True))); w = {k: np.array([cnt.get(U.index(x), 0) for x in q[k][2]], float) for k in ks}; bs.append(np.mean([v(k, w[k]) for k in ks if w[k].sum() > 0]))
    return float(c), float(np.std(bs)), len(U), q
def survey(floor=5e14, which=("H", "K"), k=k0, cm="diemer19"):
    v, s, n_ = [], [], []
    if "H" in which:
        C_ = [c for c in A63 if c["M500cat"] * 1e13 >= floor and c["M500WL"]]; a = np.array([c["M500WL"] * 1e14 for c in C_]); r = np.array([E["DA"](0) * 0 + (3 * m / (4 * math.pi * 500 * cosmo.rho_c(c["z"]) * H7 ** 2 * 1e9)) ** (1 / 3) for m, c in zip(a, C_)]); b = np.array([float(Mr(c["M500cat"] * 1e13, c500(c["M500cat"] * 1e13, c["cat_z"], cm), c["cat_z"], "500c", x)) for c, x in zip(C_, r)]); ix = rng.integers(0, len(a), (NB, len(a))); v.append(math.log10(a.sum() / b.sum())); s.append(float(np.std(np.log10(a[ix].sum(1) / b[ix].sum(1))))); n_.append(len(a))
    if "K" in which: I = np.where(k.M >= floor)[0]; a, b = k.nv[I][:, 3:8].sum(1), (k.WB * TM)[I][:, 3:8].sum(1); ix = rng.integers(0, len(I), (NB, len(I))); c = a.sum() / b.sum(); v.append(math.log10(c)); s.append(float(np.std(a[ix].sum(1) / b[ix].sum(1)) / c / math.log(10))); n_.append(len(I))
    w = 1 / np.array(s) ** 2; return float((w * np.array(v)).sum() / w.sum()), float(1 / math.sqrt(w.sum())), v, s, n_
def wB(p, sp_, s, ss): d, e = p - s, math.hypot(sp_, ss); return ("POINTED BELOW SURVEY" if d <= -.05 and d / e <= -3 else "SAME SCALE" if abs(d) <= .04 and e <= .03 else "NO VERDICT"), d, e
p, sp1, nu, Q = pointed(); s_, ss, hv, hs, hn = survey(); w0 = wB(p, sp1, s_, ss); P(f"\nB. Heavy clusters, mass over the eRASS1 catalogue mass at the same radius, dex"); P(f"  pointed lensing: LoCuSS {math.log10(Q['S1'][0].sum() / Q['S1'][1].sum()):+.3f} (n {len(Q['S1'][0])}), CCCP {math.log10(Q['S2'][0].sum() / Q['S2'][1].sum()):+.3f} (n {len(Q['S2'][0])}); together {p:+.3f} +- {sp1:.3f} ({nu} clusters)")
P(f"  survey shear at catalogue M500 >= 5e14: HSC {hv[0]:+.3f} +- {hs[0]:.3f} (n {hn[0]}), KiDS-Legacy {hv[1]:+.3f} +- {hs[1]:.3f} (n {hn[1]}); together {s_:+.3f} +- {ss:.3f}"); P(f"  pointed - survey {w0[1]:+.3f} +- {w0[2]:.3f} ({w0[1] / w0[2]:+.1f} sigma)")
SW = {"Duffy08": (pointed("duffy08"), survey(cm="duffy08")), "floor 4e14": (None, survey(4e14)), "floor 6e14": (None, survey(6e14)), "aperture R500cat": (pointed(ap="cat"), None), "LoCuSS only": (pointed(only="S1"), None), "CCCP only": (pointed(only="S2"), None), "HSC only": (None, survey(which=("H",))), "KiDS only": (None, survey(which=("K",))), "KiDS-1000": (None, survey(k=KD["KiDS-1000, calibrated"])), "KiDS as in the record": (None, survey(k=KD["Legacy, as in the record"]))}; ws = {w0[0]}
for l, (a, b) in SW.items(): a, b = a or (p, sp1), b or (s_, ss); w = wB(a[0], a[1], b[0], b[1]); ws.add(w[0]); P(f"    {l:22s} pointed {a[0]:+.3f} survey {b[0]:+.3f} difference {w[1]:+.3f} +- {w[2]:.3f}: {w[0]}"); RES.setdefault("B_sweeps", {})[l] = [w[1], w[2], w[0]]
P(f"WORD B: {w0[0]}{' [FRAGILE]' if len(ws) > 1 else ''}"); a = np.concatenate([Q[k][0] for k in Q]); b = np.concatenate([Q[k][1] for k in Q]); mc = np.concatenate([[r["M500_cat"] for r in ROW[k]] for k in ("S1", "S2")]); x = np.log10(mc / 9); y = np.log10(a / b); cf, cv = np.polyfit(x, y, 1, cov=True); P(f"  trend of the pointed ratio with catalogue mass: {cf[0]:+.2f} +- {cv[0, 0] ** .5:.2f} per dex; at 5e14 {np.polyval(cf, math.log10(5 / 9)):+.3f}, median ratio {np.median(y):+.3f}")
RES.update(A={l: {b: list(v) for b, v in A[l].items()} for l in A}, wordsA=WA, HSC={b: HA[b] for b in HA}, B=dict(p=p, sp=sp1, s=s_, ss=ss, hv=hv, hs=hs, hn=hn, diff=w0[1], err=w0[2], word=w0[0], fragile=len(ws) > 1)); json.dump(RES, open(os.path.join(HERE, "lsc1_scale.json"), "w"), indent=1, default=float); open(os.path.join(HERE, "lsc1_scale.out"), "w").write("\n".join(OUT) + "\n")
