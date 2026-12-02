"""AST1: Astra's ideas against the Gaia DR4 wide-binary result. POST HOC, information only.
Frozen criteria: FROZEN_CRITERIA.md (committed alone first). kappa = 1/2 FITTED; footings never pooled; adopts nothing.
Usage: python3 ast1_run.py [--mutate E1|E2|E3] ; writes ast1_results[_MUT].json beside this file.
"""
import sys, os, json, math, csv, importlib.util, hashlib, socket
import numpy as np


def _no_net(*a, **k):
    raise RuntimeError("network disabled in AST1")


socket.socket = _no_net
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
MUT = sys.argv[sys.argv.index("--mutate") + 1] if "--mutate" in sys.argv else None
CAT = os.path.join(ROOT, "dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/wide_binaries_dr4.csv")
DP8 = os.path.join(ROOT, "dr4_push_2026_11_05/DP8_release_path_wiring/dp8_sepbins.py")
HIS = os.path.join(ROOT, "closure_2026_12_02/DR4HIS1_every_prediction_tested/wb_score_dr4.out")
A076 = os.path.join(ROOT, "sol61_push/cold_final_mile_2026_10_13/run_076/results.json")
DW = os.path.join(ROOT, "real_research/data/dsph/lvd_dwarf_mw.csv")
GCJ = os.path.join(ROOT, "campaign_fresh_gravity/CFG332_globulars_three_routes/cfg332_globulars_results.json")
G, MS, PC, KPC, AU = 6.674e-11, 1.989e30, 3.0857e16, 3.0857e19, 1.496e11
FOOT = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
EDGES = [2.0, 3.0, 5.0, 7.0, 10.0, 15.0, 20.0, 30.0]
OUT = {"mutation": MUT, "checks": {}}
LOG = []


def P(s=""):
    print(s)
    LOG.append(s)


def sha(p):
    return hashlib.sha256(open(p, "rb").read()).hexdigest()


def check(name, ok, info=""):
    OUT["checks"][name] = dict(passed=bool(ok), info=info)
    P(f"  CHECK {name}: {'PASS' if ok else 'FAIL'} {info}")


spec = importlib.util.spec_from_file_location("dp8_ro", DP8)
dp8 = importlib.util.module_from_spec(spec)
spec.loader.exec_module(dp8)
wbp = dp8.wbp
OUT["inputs"] = {os.path.relpath(p, ROOT): sha(p)[:16] for p in (CAT, DP8, HIS, A076, DW, GCJ)}

# ---------------------------------------------------------------- data and model population (DP8, unchanged)
rows = list(csv.DictReader(open(CAT)))
s_d = np.array([float(r["sep_kAU"]) for r in rows])
M_d = np.array([float(r["M1_msun"]) + float(r["M2_msun"]) for r in rows])
M1_d = np.array([float(r["M1_msun"]) for r in rows])
_, vt_d, _ = wbp.ingest_csv(CAT)
pop, s_m, vt_m = dp8.model_population()
M_m = pop["M_obs"]
Mstar = float(np.median(M_d))
P(f"AST1 run (mutation={MUT}); catalogue pairs {len(s_d)}; median M_tot M* = {Mstar:.4f} Msun; model population {len(s_m)}")

# K1: DP8 path reproduces DR4HIS1's W5 rows
full = dp8.sepbins_data(s_d, vt_d, s_m, vt_m)
import re
reg = [(float(m.group(1)), float(m.group(2))) for m in
       (re.match(r"\s+s_proj\s+[\d.]+-\s*[\d.]+ kAU n\s+\d+: r_b ([+-][\d.]+) \+- ([\d.]+)", l) for l in open(HIS)) if m]
k1 = len(reg) == 7 and all(abs(r["ratio"] - a) < 6e-5 and abs(r["sig_med"] - b) < 6e-5 for r, (a, b) in zip(full, reg))
check("K1 DP8 r_b equals DR4HIS1 W5 rows (4 decimals)", k1, str([(round(r["ratio"], 4), round(r["sig_med"], 4)) for r in full]))
OUT["registered_rb"] = [dict(lo=r["lo"], hi=r["hi"], n=r["n"], rb=r["ratio"], sig=r["sig_med"]) for r in full]


# ---------------------------------------------------------------- T1 mass split
def rM_pc(M, a0):
    return np.sqrt(G * M * MS / a0) / PC


def split_rows(s_dat, vt_dat, M_dat, s_mod, vt_mod, M_mod, mode, edges_s=EDGES):
    a0 = FOOT["canonical"]  # x-binning is a0-independent by construction (x edges scale with r_M(M*))
    if mode == "s":
        u_d, u_m, edges = s_dat, s_mod, edges_s
    else:
        rs = rM_pc(Mstar, a0) * PC / (AU * 1e3)  # r_M(M*) in kAU
        u_d = s_dat / (rM_pc(M_dat, a0) * PC / (AU * 1e3))
        u_m = s_mod / (rM_pc(M_mod, a0) * PC / (AU * 1e3))
        edges = [e / rs for e in edges_s]
    out = {}
    for h, (md, mm) in {"lo": (M_dat < Mstar, M_mod < Mstar), "hi": (M_dat >= Mstar, M_mod >= Mstar)}.items():
        out[h] = dp8.sepbins_data(u_d[md], vt_dat[md], u_m[mm], vt_mod[mm], edges=edges)
    return out


def Dstat(sp):
    D, dof, per = 0.0, 0, []
    for a, b in zip(sp["lo"], sp["hi"]):
        if a["n"] < 30 or b["n"] < 30:
            per.append(None)
            continue
        z2 = (b["ratio"] - a["ratio"]) ** 2 / (a["sig_med"] ** 2 + b["sig_med"] ** 2)
        D += z2
        dof += 1
        per.append(dict(lo=a["lo"], hi=a["hi"], n_lo=a["n"], n_hi=b["n"], rb_lo=a["ratio"], sig_lo=a["sig_med"],
                        rb_hi=b["ratio"], sig_hi=b["sig_med"], z2=z2))
    return D, dof, per


def T1(s_dat, vt_dat, M_dat, s_mod, vt_mod, M_mod, tag):
    Ds, ns, ps = Dstat(split_rows(s_dat, vt_dat, M_dat, s_mod, vt_mod, M_mod, "s"))
    Dx, nx, px = Dstat(split_rows(s_dat, vt_dat, M_dat, s_mod, vt_mod, M_mod, "x"))
    delta = Ds - Dx
    if MUT == "E2":
        delta = Dx - Ds
    return dict(tag=tag, D_s=Ds, dof_s=ns, D_x=Dx, dof_x=nx, delta=delta, per_s=ps, per_x=px)


P("\nT1 (mass split; footing-independent by construction)")
# K4: x-binning with every mass = M* reproduces s-binning
Ms_d, Ms_m = np.full_like(M_d, Mstar), np.full_like(M_m, Mstar)
r_s = dp8.sepbins_data(s_d, vt_d, s_m, vt_m)
rs_k = rM_pc(Mstar, FOOT["canonical"]) * PC / (AU * 1e3)
r_x = dp8.sepbins_data(s_d / rs_k, vt_d, s_m / rs_k, vt_m, edges=[e / rs_k for e in EDGES])
check("K4 x-binning at M = M* reproduces s-binning", all(a["n"] == b["n"] and abs(a["ratio"] - b["ratio"]) < 1e-12 for a, b in zip(r_s, r_x)))
rng = np.random.default_rng(20261203)
mvalid = vt_m < wbp.VTCAP
idx_all = np.arange(len(s_m))
tw = rng.choice(idx_all, len(s_d), replace=False)
rest = np.setdiff1d(idx_all, tw)
tw_res = {}
rsM = rM_pc(Mstar, FOOT["canonical"]) * PC / (AU * 1e3)
for name in ("P1", "P2"):
    vt_tw = vt_m[tw].copy()
    if name == "P1":
        boost = s_m[tw] >= 7.0
    else:
        boost = (s_m[tw] / (rM_pc(M_m[tw], FOOT["canonical"]) * PC / (AU * 1e3))) >= 7.0 / rsM
    vt_tw[boost] *= 1.06
    tw_res[name] = T1(s_m[tw], vt_tw, M_m[tw], s_m[rest], vt_m[rest], M_m[rest], name)
    P(f"  power twin {name}: D_s {tw_res[name]['D_s']:.2f} ({tw_res[name]['dof_s']} bins), D_x {tw_res[name]['D_x']:.2f} "
      f"({tw_res[name]['dof_x']} bins), Delta {tw_res[name]['delta']:+.2f}")
p1ok = tw_res["P1"]["delta"] <= -4
p2ok = tw_res["P2"]["delta"] >= 4
check("P1 fixed-length planted signal read as fixed length (Delta <= -4)", p1ok)
check("P2 self-similar planted signal read as self-similar (Delta >= +4)", p2ok)
real = T1(s_d, vt_d, M_d, s_m, vt_m, M_m, "DR4")
if not (p1ok and p2ok):
    word = "NOT DIAGNOSTIC (NO POWER: a power twin missed its line)"
elif real["delta"] >= 4:
    word = "halves line up better in s/r_M than in s (acceleration-keyed shape reads better than a fixed length), post hoc"
elif real["delta"] <= -4:
    word = "halves line up better in s than in s/r_M (a fixed-length screen reads better), post hoc"
else:
    word = "NOT DIAGNOSTIC (|Delta| < 4)"
real["word"] = word
P(f"  DR4: D_s {real['D_s']:.2f} ({real['dof_s']} bins), D_x {real['D_x']:.2f} ({real['dof_x']} bins), Delta {real['delta']:+.2f} -> {word}")
for lab, per in (("s", real["per_s"]), ("x", real["per_x"])):
    for q in per:
        if q:
            P(f"    [{lab}] {q['lo']:.3g}-{q['hi']:.3g}: lo-mass r_b {q['rb_lo']:+.4f}+-{q['sig_lo']:.4f} (n {q['n_lo']}), "
              f"hi-mass r_b {q['rb_hi']:+.4f}+-{q['sig_hi']:.4f} (n {q['n_hi']}), z^2 {q['z2']:.2f}")
OUT["T1"] = dict(Mstar=Mstar, rM_Mstar_kAU={f: float(rM_pc(Mstar, a) * PC / (AU * 1e3)) for f, a in FOOT.items()},
                 twins=tw_res, real=real)

# ---------------------------------------------------------------- T2 coherence-length table
SEP = [2, 4, 6, 10, 21, 31]
TAB = {"0 (framework law)": [1.004, 1.06, 1.15, 1.21, 1.21, 1.21], "0.04 pc": [1.001, 1.007, 1.022, 1.073, 1.19, 1.21],
       "0.05 pc": [1.000, 1.004, 1.012, 1.044, 1.16, 1.20], "0.07 pc": [1.000, 1.001, 1.005, 1.019, 1.095, 1.17],
       ">= 0.3 pc": [1.000, 1.000, 1.000, 1.000, 1.002, 1.007]}
if MUT == "E1":
    TAB = {k: v[1:] + v[-1:] for k, v in TAB.items()}


def interp(row, s):
    s = min(max(s, SEP[0]), SEP[-1])
    return float(np.interp(math.log(s), [math.log(x) for x in SEP], row))


k2 = all(abs(interp(TAB[k], x) - v) < 1e-12 for k, row in TAB.items() for x, v in zip(SEP, [1.004, 1.06, 1.15, 1.21, 1.21, 1.21] if k.startswith("0 ") else row))
k2 = k2 and abs(interp(TAB["0.05 pc"], 21) - 1.16) < 1e-12
check("K2 T2 interpolation returns the table's own values", k2)
P("\nT2 (2026-09-04 coherence-length table vs 1 + r_b; S7 convention; history, no verdict word)")
med_s = []
for lo, hi in zip(EDGES[:-1], EDGES[1:]):
    m = (s_d >= lo) & (s_d < hi) & (vt_d < wbp.VTCAP)
    med_s.append(float(np.median(s_d[m])))
T2 = {}
for k, row in TAB.items():
    pulls = [((1 + r["ratio"]) - interp(row, sm)) / r["sig_med"] for r, sm in zip(full, med_s)]
    T2[k] = dict(chi2=float(sum(p * p for p in pulls)), pulls=pulls, pred=[interp(row, sm) for sm in med_s])
    P(f"  xi {k:>18}: chi2 {T2[k]['chi2']:6.2f} (7 bins); pulls " + " ".join(f"{p:+.2f}" for p in pulls))
cN = float(sum((r["ratio"] / r["sig_med"]) ** 2 for r in full))
P(f"  Newton r_b = 0: chi2 {cN:.2f}; bin median s_proj " + " ".join(f"{x:.2f}" for x in med_s))
OUT["T2"] = dict(rows=T2, newton_chi2=cN, median_s=med_s)

# ---------------------------------------------------------------- T3 Astra's CE-FM-076 proxy, re-implemented
xs = [.01, .1, .3, 1, 3, 10, 100, 1000]
ss = [.005, .048, .134, .358, .663, .894, .990, .998999]
if MUT == "E3":
    ss = ss[1:] + [.999999]


def screen(x):
    if x <= xs[0]:
        return x / 2
    if x >= xs[-1]:
        return 1 - 1 / x
    for i in range(7):
        if xs[i] <= x <= xs[i + 1]:
            return ss[i] + (ss[i + 1] - ss[i]) * math.log(x / xs[i]) / math.log(xs[i + 1] / xs[i])


def val(x):
    try:
        return float(x)
    except (ValueError, TypeError):
        return None


dw = []
for r in csv.DictReader(open(DW)):
    mv, obs = val(r.get("M_V")), val(r.get("vlos_sigma"))
    rad = val(r.get("rhalf_sph_physical")) or val(r.get("rhalf_physical"))
    if mv is None or obs is None or rad is None or mv > -7.7 or r["name"] in ["LMC", "SMC", "Sagittarius"]:
        continue
    dw.append(dict(name=r["name"], LV=10 ** (.4 * (4.83 - mv)), so=obs, eso=val(r.get("vlos_sigma_em")) or .1 * obs, rhl=rad,
                   RGC=val(r.get("distance_gc")) or 100))
gc = [g for g in json.load(open(GCJ))["clusters"] if g["name"] != "Pal 3"]


def pred(g, a, L, ups, efe):
    M = ups * g["LV"]
    r = 4 / 3 * g["rhl"] * PC
    n = math.sqrt(G * M * MS / (6 * r)) / 1000
    if L is None:
        return n
    y = G * M * MS / (2 * r * r * a)
    if efe:
        y += G * 6e10 * MS / (g["RGC"] * KPC) ** 2 / a
    boost = 1 / (-math.expm1(-math.sqrt(max(y, 1e-12))))
    S = 1 if L == 0 else screen((r / PC) * 2 * math.sqrt(G * M * MS / a) / PC / L ** 2)
    return n * math.sqrt(1 + S * (boost - 1))


def chi(popl, a, L, ups, efe):
    return sum(math.log(g["so"] / pred(g, a, L, ups, efe)) ** 2 / ((g["eso"] / g["so"]) ** 2 + (math.log(10) * .15 / 2) ** 2) for g in popl)


A = json.load(open(A076))["results"]
fine = [math.exp(math.log(.01) + j * math.log(1e7) / 1999) for j in range(2000)]
P("\nT3 (Astra's CE-FM-076 proxy; one length for binaries and outer globulars / dwarfs)")
T3 = {}
k3 = True
for foot, a in FOOT.items():
    rM_star = math.sqrt(G * Mstar * MS / a) / PC

    def S_bin(L, s_kAU):
        r = s_kAU * 1e3 * AU / PC
        return screen(r * 2 * rM_star / L ** 2)

    # L_WB: S(10 kAU) = 0.5 (screen monotone in x = r 2 r_M / L^2, so in L): bisection in ln L
    lo, hi = 1e-5, 1e3
    for _ in range(200):
        mid = math.sqrt(lo * hi)
        if S_bin(mid, 10.0) > 0.5:
            lo = mid
        else:
            hi = mid
    LWB = math.sqrt(lo * hi)
    gg = [chi(gc, a, L, 1.6, True) for L in fine]
    for efe in (False, True):
        lab = ("law+EFE" if efe else "isolated law") + "|" + foot
        gd = [chi(dw, a, L, 2, efe) for L in fine]
        pair = [x + y for x, y in zip(gd, gg)]
        j = min(range(len(pair)), key=pair.__getitem__)
        ref = A[lab]
        ok = (abs(fine[j] - ref["shared_L_grid_best_pc"]) <= 1e-8 * ref["shared_L_grid_best_pc"] and
              abs(pair[j] - ref["joint_chi2"]) <= 1e-8 * ref["joint_chi2"] and
              abs(gd[j] - ref["dwarf_chi2_at_shared_best"]) <= 1e-8 * max(1, ref["dwarf_chi2_at_shared_best"]) and
              abs(gg[j] - ref["globular_chi2_at_shared_best"]) <= 1e-8 * max(1, ref["globular_chi2_at_shared_best"]))
        k3 &= ok
        T3[lab] = dict(L_WB_pc=LWB, S_at_LWB={s: S_bin(LWB, s) for s in (5.0, 10.0, 20.0)},
                       chi2_gc_at_LWB=chi(gc, a, LWB, 1.6, True), chi2_gc_min=min(gg), L_gc_best=fine[int(np.argmin(gg))],
                       chi2_dw_at_LWB=chi(dw, a, LWB, 2, efe), chi2_dw_min=min(gd), L_dw_best=fine[int(np.argmin(gd))],
                       S_binary_at_Lgc={s: S_bin(fine[int(np.argmin(gg))], s) for s in (5.0, 10.0, 30.0)}, replay_ok=ok)
        t = T3[lab]
        t["dchi2_gc"] = t["chi2_gc_at_LWB"] - t["chi2_gc_min"]
        t["word"] = ("a single proxy screen length short enough to leave the 5-30 kAU binaries unscreened costs the outer globulars "
                     ">= 9 in chi2 (proxy, post hoc)") if t["dchi2_gc"] >= 9 else "no such cost in this proxy"
        P(f"  [{lab}] L_WB {LWB:.4g} pc (S at 5/10/20 kAU {t['S_at_LWB'][5.0]:.3f}/{t['S_at_LWB'][10.0]:.3f}/{t['S_at_LWB'][20.0]:.3f}); "
          f"GC chi2 at L_WB {t['chi2_gc_at_LWB']:.2f} vs min {t['chi2_gc_min']:.2f} at {t['L_gc_best']:.3g} pc -> Delta {t['dchi2_gc']:+.2f}; "
          f"dwarf chi2 at L_WB {t['chi2_dw_at_LWB']:.2f} vs min {t['chi2_dw_min']:.2f} at {t['L_dw_best']:.3g} pc; "
          f"binary S at the GC-best L (5/10/30 kAU) {t['S_binary_at_Lgc'][5.0]:.2e}/{t['S_binary_at_Lgc'][10.0]:.2e}/{t['S_binary_at_Lgc'][30.0]:.2e} -> {t['word']}")
check("K3 Astra run_076 shared-L replay to 1e-8 (both footings, both branches)", k3)
OUT["T3"] = T3

# ---------------------------------------------------------------- T4 kappa-tied filter length per pair
P("\nT4 (xi_i = (1/2) r_M(M_tot,i) per pair; a number, no label)")
T4 = {}
for foot, a in FOOT.items():
    xi = 0.5 * rM_pc(M_d, a)
    floor = {"canonical": 0.0243, "alt": 0.0268}[foot]
    T4[foot] = dict(median=float(np.median(xi)), p16=float(np.percentile(xi, 16)), p84=float(np.percentile(xi, 84)),
                    frac_below_floor=float(np.mean(xi < floor)), floor=floor)
    P(f"  [{foot}] median {T4[foot]['median']:.4f} pc (16-84 % {T4[foot]['p16']:.4f}-{T4[foot]['p84']:.4f}); "
      f"fraction below the A14 floor {floor} pc: {T4[foot]['frac_below_floor']:.3f}; xi_Sun = {0.5 * rM_pc(1.0, a):.4f} pc")
OUT["T4"] = T4

ok_all = all(c["passed"] for c in OUT["checks"].values())
P(f"\nall checks pass: {ok_all}")
P("kappa = 1/2 FITTED; footings never pooled; POST HOC, information only; adopts nothing.")
fn = "ast1_results.json" if MUT is None else f"ast1_results_MUT_{MUT}.json"
json.dump(OUT, open(os.path.join(HERE, fn), "w"), indent=1, default=float)
open(os.path.join(HERE, fn.replace(".json", ".out")), "w").write("\n".join(LOG) + "\n")
sys.exit(0 if ok_all else 1)
