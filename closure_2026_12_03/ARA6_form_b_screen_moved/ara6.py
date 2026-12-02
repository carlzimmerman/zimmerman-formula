"""ARA6: move the registered screen length, nothing else (criteria FROZEN_CRITERIA.md, 491272356b).

Two registered screens, each continued in its one length with the record's own code imported read-only:
  S2 the derivation chain's heat-filter xi (Amendment 14; XR22's phys path + sepbins; exact linear kernel below the floor)
  S1 form B's v3s Lstar (CQ2's Route F monopole, copied verbatim, through the same phys path + sepbins)
The DR4 r_b (7 bins) are fitted with W5's no-offset chi2. Gates read from the record (FP7 A4 table, C6, D10).
Env ARA6_TWIN = T1 (lin_boost source filter only) or T2 (Route F prefactor L instead of L^2): a check must FAIL.
kappa = 1/2 FITTED. Footings never pooled. Information only; adopts nothing.
"""
import sys, os, math, json, time, re
sys.dont_write_bytecode = True
import numpy as np
from scipy.integrate import quad

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
XR = os.path.join(ROOT, "real_research/cross_thread_review_2026_09_26")
sys.path.insert(0, XR)
import XR22_common as C  # noqa: E402

TWIN = os.environ.get("ARA6_TWIN", "")
SUF = f"_TWIN_{TWIN}" if TWIN else ""
OUT, RES, FAILS = [], {"twin": TWIN, "checks": {}}, []


def P(s=""):
    print(s, flush=True); OUT.append(str(s))


def check(name, ok, msg):
    ok = bool(ok); P(f"{name} {'PASS' if ok else 'FAIL'}: {msg}"); RES["checks"][name] = dict(ok=ok, msg=msg)
    if not ok: FAILS.append(name)


T0 = time.time()
FOOT = ("canonical", "alt")
SEPBINS = [2.0, 3.0, 5.0, 7.0, 10.0, 15.0, 20.0, 30.0]
POPSEED = 20261216
G_PRI = 1.9 * 9.36e-11                      # the pre-registration's primary field (XR22 GEXT prereg_primary)
# DR4 registered r_b (wb_score_dr4.out lines 146-152, DP8's registered code)
RB = np.array([0.0310, 0.0291, 0.0810, 0.0627, 0.0726, 0.0494, 0.1035])
SB = np.array([0.0164, 0.0155, 0.0254, 0.0280, 0.0401, 0.0643, 0.0839])
txt = open(os.path.join(ROOT, "closure_2026_12_02/DR4HIS1_every_prediction_tested/wb_score_dr4.out")).read()
rows = re.findall(r"s_proj\s+(\d+)-\s*(\d+) kAU n\s+(\d+): r_b ([+-]\d\.\d+) \+- (\d\.\d+)", txt)
rb_f = np.array([float(r[3]) for r in rows[:7]]); sb_f = np.array([float(r[4]) for r in rows[:7]])
check("K0", np.allclose(rb_f, RB) and np.allclose(sb_f, SB), f"DR4 r_b read from wb_score_dr4.out equal the brief's: {rb_f.tolist()}")
P(f"DR4 r_b {RB.tolist()} +- {SB.tolist()}; r_b = 0 chi2 {float(np.sum((RB / SB) ** 2)):.2f}")

CI = C.chain_inputs(); A0 = CI["a0"]; FLOOR = CI["xi_floor_pc"]
LAW = C.load_json(os.path.join(XR, "XR22_force_law_results.json"))
TAB, LIN, ST = LAW["tables"], LAW["lin_tables"], LAW["numbers"]["stiffness"]
SXR = C.load_json(os.path.join(XR, "XR22_prereg_statistic_results.json"))["numbers"]["sepbins"]
fk = f"canonical|prereg_primary|{FLOOR['canonical']:.6g}"
S_EXT = sorted({float(k.split("|")[1]) for k in TAB[fk]}); M_EXT = sorted({float(k.split("|")[0]) for k in TAB[fk]})
TH_FINE = sorted({float(k.split("|")[1]) for k in LIN["canonical|prereg_primary|0"]}); TH3 = [0.0, 45.0, 90.0]
P(f"chain a0 {A0}; xi floor {FLOOR}; S_EXT {S_EXT}; M_EXT {M_EXT}")
PL = C.load_pipeline(); A0P = {"canonical": PL["A0_CAN"], "alt": PL["A0_ALT"]}
EST = {f: C.RegisteredEstimator(PL, A0P[f]) for f in FOOT}
popF = C.make_population_full(PL, 1_500_000, np.random.default_rng(POPSEED), rng_orient=np.random.default_rng(POPSEED + 22))
ident = all(np.array_equal(popF[k], EST["canonical"].pop[k]) for k in EST["canonical"].pop)
check("K1p", ident, "population mirror bit-identical to the frozen make_population (XR22 S3)")
SYS = dict(Mt=popF["Mt"], s=popF["r3d"] / PL["KAU"], th=np.minimum(popF["psi"], np.pi - popF["psi"]))


def key(M, s, th):
    return f"{float(M)}|{float(s)}|{float(th)}"


def lin_grid(foot, xi_pc, filt_var=2.0):
    st = ST[f"{foot}|prereg_primary"]; rM = math.sqrt(C.GM_SUN / A0[foot])
    return {f"{sk}|{th}": C.lin_boost(sk * C.KAU_M / rM, math.radians(th), xi_pc * C.PC_M / rM, st["muT"], st["muL"], filt_var=filt_var)[0]
            for sk in S_EXT for th in TH_FINE}


def fine_grid(foot, xi_pc, lin=None, use3d=True):
    """XR22 fine_grid: 3-D tables with angular interpolation where they exist, else the exact linear kernel"""
    tk = f"{foot}|prereg_primary|{xi_pc:.6g}"
    if lin is None: lin = LIN[tk]
    if not (use3d and tk in TAB):
        return np.array([[lin[f"{s_}|{t_}"] for t_ in TH_FINE] for s_ in S_EXT])[None, :, :].repeat(len(M_EXT), 0)
    thf = np.radians(np.array(TH_FINE)); tg = TAB[tk]; Bf = np.zeros((len(M_EXT), len(S_EXT), len(TH_FINE)))
    for i, M_ in enumerate(M_EXT):
        for j, s_ in enumerate(S_EXT):
            B3 = np.array([tg[key(M_, s_, t_)]["B"] for t_ in TH3]); L3 = np.array([tg[key(M_, s_, t_)]["B_lin_free"] for t_ in TH3])
            linf = np.array([lin[f"{s_}|{t_}"] for t_ in TH_FINE])
            Bf[i, j] = C.angular_interp(thf, B3[None, :].repeat(len(thf), 0), L3[None, :].repeat(len(thf), 0), linf)
    return Bf


def phys_from_grid(Bf):
    ls = np.log(np.array(S_EXT)); thf = np.radians(np.array(TH_FINE)); Mg = np.array(M_EXT)
    x_m = np.clip(SYS["Mt"], Mg[0], Mg[-1]); x_s = np.clip(np.log(np.maximum(SYS["s"], 1e-9)), ls[0], ls[-1]); x_t = SYS["th"]
    im = np.clip(np.searchsorted(Mg, x_m) - 1, 0, len(Mg) - 2); is_ = np.clip(np.searchsorted(ls, x_s) - 1, 0, len(ls) - 2)
    it = np.clip(np.searchsorted(thf, x_t) - 1, 0, len(thf) - 2)
    fm = (x_m - Mg[im]) / (Mg[im + 1] - Mg[im]); fs = (x_s - ls[is_]) / (ls[is_ + 1] - ls[is_]); ft = (x_t - thf[it]) / (thf[it + 1] - thf[it])
    out = np.zeros_like(x_m)
    for dm, wm in ((0, 1 - fm), (1, fm)):
        for ds, ws in ((0, 1 - fs), (1, fs)):
            for dt, wt in ((0, 1 - ft), (1, ft)):
                out += wm * ws * wt * Bf[im + dm, is_ + ds, it + dt]
    return out


def sepbins(B, foot, boot=100, seed=5):
    pop = EST[foot].pop; rr = np.random.default_rng(seed); sk = pop["s_obs"] / PL["KAU"]
    vt1 = np.hypot(pop["pmx"] + pop["npmx"], pop["pmy"] + pop["npmy"]) * 4.74e3 * (pop["d_obs"] / 1000.) / pop["vc_obs"]
    g_ = np.sqrt(np.maximum(B, 1e-6))
    vtg = np.hypot(g_ * pop["pmx"] + pop["npmx"], g_ * pop["pmy"] + pop["npmy"]) * 4.74e3 * (pop["d_obs"] / 1000.) / pop["vc_obs"]
    rows = []
    for lo_, hi_ in zip(SEPBINS[:-1], SEPBINS[1:]):
        m_ = (sk >= lo_) & (sk < hi_) & (vtg < PL["VTCAP"]) & (vt1 < PL["VTCAP"])
        v0, v1 = vt1[m_], vtg[m_]
        idx = rr.integers(0, m_.sum(), (boot, m_.sum())); sbb = np.median(v1[idx], axis=1)
        rows.append(dict(lo=lo_, hi=hi_, n=int(m_.sum()), ratio=float(np.median(v1) / np.median(v0) - 1),
                         sig_med=float(sbb.std(ddof=1) / np.median(v0)), frac=float(m_.sum() / len(sk))))
    return rows


def chi2(T):
    return float(np.sum(((RB - T) / SB) ** 2))


# ===================================================================== checks on the chain path
P("\n== chain path checks")
e1 = 0.0
for f in FOOT:
    lg = lin_grid(f, 0.05, filt_var=1.0 if TWIN == "T1" else 2.0); ref = LIN[f"{f}|prereg_primary|0.05"]
    e1 = max(e1, max(abs(lg[k] - ref[k]) for k in ref))
check("K1", e1 <= 1e-9, f"linear-kernel table recomputed at xi 0.05 pc equals XR22's lin_tables, max |d| {e1:.2e} (line 1e-9)")
e2 = 0.0
for f in FOOT:
    t = [r["ratio"] for r in sepbins(phys_from_grid(fine_grid(f, 0.3)), f)]; e2 = max(e2, max(abs(a - b["ratio"]) for a, b in zip(t, SXR[f"{f}|0.3"])))
check("K2", e2 <= 1e-9, f"sepbins at xi 0.3 pc (linear-only) equals XR22's committed sepbins, max |d| {e2:.2e}")
e3, FLOORT = 0.0, {}
for f in FOOT:
    t3 = [r["ratio"] for r in sepbins(phys_from_grid(fine_grid(f, FLOOR[f])), f)]
    tl = [r["ratio"] for r in sepbins(phys_from_grid(fine_grid(f, FLOOR[f], use3d=False)), f)]
    e3 = max(e3, max(abs(a - b["ratio"]) for a, b in zip(t3, SXR[f"{f}|{FLOOR[f]:.6g}"])))
    FLOORT[f] = dict(nonlinear_3d=t3, linear=tl, chi2_3d=chi2(np.array(t3)), chi2_lin=chi2(np.array(tl)))
    P(f"  [{f}] floor template 3-D {np.round(t3, 4).tolist()} chi2 {chi2(np.array(t3)):.2f}; LINEAR {np.round(tl, 4).tolist()} chi2 {chi2(np.array(tl)):.2f}")
check("K3", e3 <= 1e-9, f"floor template from the 3-D tables equals the committed T_S(floor), max |d| {e3:.2e}")
RES["floor_templates"] = FLOORT

# ===================================================================== S2: the chain continued below the floor
P("\n== S2: the derivation chain's xi continued below the floor (linear kernel below the floor; 3-D at the floor)")
XIG = np.exp(np.linspace(np.log(0.002), np.log(0.1), 40))
S2 = {}
for f in FOOT:
    xs = sorted(set([float(x) for x in XIG] + [FLOOR[f]]))
    T, c = [], []
    for x in xs:
        Bf = fine_grid(f, x, lin=lin_grid(f, x)) if f"{f}|prereg_primary|{x:.6g}" not in LIN else fine_grid(f, x, use3d=False)
        t = np.array([r["ratio"] for r in sepbins(phys_from_grid(Bf), f, boot=4)]); T.append(t); c.append(chi2(t))
    c = np.array(c); k = int(np.argmin(c)); xs = np.array(xs)
    b1 = xs[c <= c[k] + 1]; b4 = xs[c <= c[k] + 4]
    Bh = phys_from_grid(fine_grid(f, xs[k], lin=lin_grid(f, xs[k])))
    fit = EST[f].fit(np.sqrt(np.maximum(Bh, 1e-6)))
    S2[f] = dict(xi=xs.tolist(), chi2=c.tolist(), templates=[t.tolist() for t in T], xi_hat=float(xs[k]), chi2_min=float(c[k]),
                 band1=[float(b1.min()), float(b1.max())], band4=[float(b4.min()), float(b4.max())], at_grid_edge=k in (0, len(xs) - 1),
                 gamma_hat_at_xi_hat=float(fit["gamma"]), kappa_at_xi_hat=float(fit["kappa"]), template_at_xi_hat=T[k].tolist())
    P(f"  [{f}] xi-hat {xs[k]:.5f} pc ({xs[k] * 206265:.0f} AU), chi2 {c[k]:.2f} / 7 bins; Delta chi2 <= 1: {b1.min():.5f}-{b1.max():.5f} pc; "
      f"<= 4: {b4.min():.5f}-{b4.max():.5f} pc{'; ON THE GRID EDGE' if k in (0, len(xs) - 1) else ''}; gamma-hat (frozen estimator, "
      f"PHYS) {fit['gamma']:.4f} (kappa {fit['kappa']:.4f}); template {np.round(T[k], 4).tolist()}")
    for x, cc in zip(xs[::4], c[::4]):
        P(f"      xi {x:.5f} pc chi2 {cc:.2f}")
RES["S2"] = S2

# ===================================================================== S1: form B's v3s Lstar (Route F, copied from cq2.py lines 35-52)
P("\n== S1: form B's v3s Lstar continued below the globular floor (Route F monopole, linear response)")


def chi_c6(kap, c, xe):
    m = (1 - c * c) / (1 + xe) + c * c / (1 + xe) ** 2
    return m / (1 - m + kap ** 2 * m / 2)


def routeF_radial(GM, L, xe, r, nc=48, kmul=400.0, nk=200000):
    rho = r / L
    cg, cw = np.polynomial.legendre.leggauss(nc)
    K = kmul / rho
    lk = np.linspace(np.log(1e-6), np.log(K), nk); k = np.exp(lk)
    c0 = np.concatenate([0.5 * (chi_c6(kk[:, None], cg[None, :], xe) * cw).sum(1) for kk in np.array_split(k, 20)])
    z = k * rho
    j1 = np.where(z < 1e-3, z / 3 - z ** 3 / 30, np.sin(z) / z ** 2 - np.cos(z) / z)
    head = np.trapz(k * k * j1 * c0, lk)
    a = K * rho
    t1 = quad(lambda zz: 1 / zz ** 3, a, np.inf, weight="sin", wvar=1.0)[0]
    t2 = quad(lambda zz: 1 / zz ** 2, a, np.inf, weight="cos", wvar=1.0)[0]
    return 2 * GM / (np.pi * (L if TWIN == "T2" else L ** 2)) * (head + 2 * (t1 - t2))


A0V = {"canonical": 9.3603e-11, "alt": 1.1312e-10}; LFL = {"canonical": 21.682, "alt": 22.849}
G, MS, AU, PC = 6.6743e-11, 1.98892e30, 1.495978707e11, 3.0857e16
cq2 = json.load(open(os.path.join(ROOT, "cq_lanes_2026_11_04/CQ2_v3s_dr4_seal/cq2.json")))
ref = cq2["gamma_r"]["canonical|1.9e-10|M1.0"]["gamma_r_minus_1"]
S_KAU = [1, 2, 3, 5, 7, 10, 15, 20, 30]
mine = [routeF_radial(G * MS, LFL["canonical"] * PC, 1.9e-10 / A0V["canonical"], s * 1e3 * AU) / (G * MS / (s * 1e3 * AU) ** 2) for s in S_KAU]
e4 = max(abs(a / b - 1) for a, b in zip(mine, ref))
check("K4", e4 <= 1e-6, f"Route F copy reproduces CQ2's gamma_r - 1 (canonical, 1 Msun, 1.9e-10, Lstar floor), max rel {e4:.2e}")
S1 = {}
LG = {f: np.exp(np.linspace(np.log(0.002), np.log(LFL[f]), 50)) for f in FOOT}
for f in FOOT:
    xe = G_PRI / A0V[f]
    cg_, cw_ = np.polynomial.legendre.leggauss(64); m_ = (1 - cg_ ** 2) / (1 + xe) + cg_ ** 2 / (1 + xe) ** 2
    c0lin = float(0.5 * np.sum(m_ / (1 - m_) * cw_))
    rho = np.exp(np.linspace(np.log(1e-4), np.log(400.0), 90))
    g = np.array([routeF_radial(1.0, 1.0, xe, r) * r * r for r in rho])          # gamma_r - 1 = rho^2 F
    i50 = int(np.argmin(abs(rho - 50))); e5 = abs(g[i50] / c0lin - 1)
    check(f"K5[{f}]", e5 <= 0.01, f"rho^2 F at rho {rho[i50]:.1f} = {g[i50]:.5f} vs unscreened c0lin {c0lin:.5f} (rel {e5:.2e}, line 1 %)")
    lr = np.log(rho)

    def Bpair(L_pc):
        rr = SYS["s"] * PL["KAU"] / (L_pc * PC)
        return 1 + np.interp(np.log(np.clip(rr, 1e-4, 400.0)), lr, g)

    T, c = [], []
    for L in LG[f]:
        t = np.array([r["ratio"] for r in sepbins(Bpair(L), f, boot=4)]); T.append(t); c.append(chi2(t))
    c = np.array(c); k = int(np.argmin(c)); Ls = LG[f]
    b1 = Ls[c <= c[k] + 1]; b4 = Ls[c <= c[k] + 4]
    fit = EST[f].fit(np.sqrt(np.maximum(Bpair(Ls[k]), 1e-6)))
    eps = lambda L, M=2.5: (G * M * MS / (L * PC) ** 2) / (A0V[f] * xe / (1 + xe))
    S1[f] = dict(L=Ls.tolist(), chi2=c.tolist(), templates=[t.tolist() for t in T], L_hat=float(Ls[k]), chi2_min=float(c[k]),
                 band1=[float(b1.min()), float(b1.max())], band4=[float(b4.min()), float(b4.max())], at_grid_edge=k in (0, len(Ls) - 1),
                 gamma_hat_at_L_hat=float(fit["gamma"]), kappa_at_L_hat=float(fit["kappa"]), template_at_L_hat=T[k].tolist(),
                 c0lin=c0lin, eps_at_L_hat=eps(Ls[k]), chi2_at_floor=float(c[-1]), template_at_floor=T[-1].tolist())
    P(f"  [{f}] x_e {xe:.4f}; unscreened far value c0lin {c0lin:.4f}; Lstar-hat {Ls[k]:.5f} pc ({Ls[k] * 206265:.0f} AU), chi2 {c[k]:.2f}; "
      f"Delta chi2 <= 1: {b1.min():.5f}-{b1.max():.5f} pc; <= 4: {b4.min():.5f}-{b4.max():.5f} pc{'; ON THE GRID EDGE' if k in (0, len(Ls) - 1) else ''}; "
      f"gamma-hat {fit['gamma']:.4f} (kappa {fit['kappa']:.4f}); epsilon (2.5 Msun) at Lstar-hat {eps(Ls[k]):.2e}"
      f"{' -> LINEAR-RESPONSE OUTSIDE VALIDITY' if eps(Ls[k]) > 0.1 else ''}; chi2 at the globular floor {c[-1]:.2f}")
    P(f"      template at Lstar-hat {np.round(T[k], 4).tolist()}")
    for L, cc in zip(Ls[::5], c[::5]):
        P(f"      Lstar {L:.5f} pc chi2 {cc:.2f}")
RES["S1"] = S1

# ===================================================================== gates
P("\n== gates")
fp7 = open(os.path.join(ROOT, "real_research/derivation_chain_2026/FP7_aqual_type_repair.out")).read().splitlines()
XIF = [0.010, 0.015, 0.020, 0.025, 0.030, 0.035, 0.040, 0.050, 0.100, 0.300, 1.000]
SS = {}
for ln in fp7[99:108]:
    m = re.match(r"\s+(canonical|alt)\s+(.*?)\s+(Q2/ceil|M\(<Sat\)/bnd|g_r/sunward)$", ln)
    if m:
        vals = [float(v) for v in re.findall(r"([\d.]+)\(\s*[\d.]+\)", m.group(2))]
        SS[(m.group(1), m.group(3))] = vals


def ss_at(f, gate, x):
    v = np.array(SS[(f, gate)][:9]); xx = np.array(XIF[:9])
    if x < xx[0]:   # log-log extrapolation from the two smallest xi (stated)
        s_ = math.log(v[1] / v[0]) / math.log(xx[1] / xx[0]); return float(v[0] * (x / xx[0]) ** s_)
    return float(np.exp(np.interp(math.log(x), np.log(xx), np.log(v))))


GATES = {}
for f in FOOT:
    xh = S2[f]["xi_hat"]; lo4 = S2[f]["band4"]
    g2 = {gt: ss_at(f, gt, xh) for gt in ("Q2/ceil", "M(<Sat)/bnd", "g_r/sunward")}
    g2hi = {gt: ss_at(f, gt, lo4[1]) for gt in ("Q2/ceil", "M(<Sat)/bnd", "g_r/sunward")}
    Lh = S1[f]["L_hat"]; L4 = S1[f]["band4"]
    pl = {p: r * (24.0 / Lh) ** 2 for p, r in (("Mars", 0.173), ("Saturn", 0.035), ("Earth", 0.028))}
    plhi = {p: r * (24.0 / L4[1]) ** 2 for p, r in (("Mars", 0.173), ("Saturn", 0.035), ("Earth", 0.028))}
    GATES[f] = dict(S2_SS_at_xi_hat=g2, S2_SS_at_band4_top=g2hi, S2_SS_pass=xh >= FLOOR[f],
                    S1_planets_at_L_hat=pl, S1_planets_at_band4_top=plhi, S1_cassini="NOT COMPUTED below 0.069/0.063 pc" if Lh < (0.069 if f == "canonical" else 0.063) else "pass (C6)",
                    S1_GC_floor=LFL[f], S1_GC_loosest=(2.93 if f == "canonical" else 4.40), mars_floor_pc=24.0 * math.sqrt(0.173))
    P(f"  [{f}] S2 at xi-hat {xh:.5f}: FP7 ratios (g_ext 2.32e-10; >1 fails) " + ", ".join(f"{k} {v:.2f}" for k, v in g2.items())
      + f"; at the Delta chi2<=4 band top {lo4[1]:.5f}: " + ", ".join(f"{k} {v:.2f}" for k, v in g2hi.items()))
    P(f"  [{f}] S1 at Lstar-hat {Lh:.5f}: planets (hedgehog / bound) " + ", ".join(f"{k} {v:.3g}" for k, v in pl.items())
      + f"; at band top {L4[1]:.5f}: " + ", ".join(f"{k} {v:.3g}" for k, v in plhi.items())
      + f"; planets need Lstar >= {24.0 * math.sqrt(0.173):.2f} pc (Mars); GC floor {LFL[f]} pc (loosest {GATES[f]['S1_GC_loosest']} pc); "
      f"Cassini: {GATES[f]['S1_cassini']}")
d10 = json.load(open(os.path.join(ROOT, "doors_push_2026_10_22/D10_native_Lstar/d10_native_lstar_results.json")))
for f in FOOT:
    cc = d10[f"chi2_curve|{f}|central"]; aq, nw = cc["chi2"][0], cc["chi2"][-1]
    GATES[f]["GC_AQUAL_row"] = dict(chi2_L0=aq, chi2_newton=nw, dchi2=aq - nw, per_cluster_L0={k: v[0] for k, v in cc["per_cluster"].items()})
    P(f"  [{f}] D10 central chi2 at Lstar = 0 (the row that applies when the screen << cluster radii): {aq:.2f} vs Newton {nw:.2f} "
      f"(Delta {aq - nw:.2f}); per cluster at Lstar = 0: " + ", ".join(f"{k} {v[0]:.2f}" for k, v in cc["per_cluster"].items()))
RES["gates"] = GATES
RES["runtime_s"] = time.time() - T0
P(f"\n{len(RES['checks']) - len(FAILS)}/{len(RES['checks'])} checks pass; fails: {FAILS}; {time.time() - T0:.0f} s")
json.dump(RES, open(os.path.join(HERE, f"ara6_results{SUF}.json"), "w"), indent=1, default=float)
open(os.path.join(HERE, f"ara6{SUF}.out"), "w").write("\n".join(OUT) + "\n")
sys.exit(1 if FAILS else 0)
