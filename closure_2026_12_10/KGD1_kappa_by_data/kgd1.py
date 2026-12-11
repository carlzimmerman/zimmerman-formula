#!/usr/bin/env python3
"""KGD1 (criteria FROZEN_CRITERIA.md, d2455c9680): kappa by data. kappa free, the share X fixed at its own fitted value
(no X-kappa tie). Per row and per footing (never pooled): kappa_hat, the 68 % interval, and
D = chi2(kappa_GHY) - chi2(1/2), kappa_GHY = sqrt(2/(3 pi)). Words of section 5.
    python3 -I -B kgd1.py            -> kgd1.json / kgd1.out
    python3 -I -B kgd1.py --mutate   -> kgd1_MUTATE.json / kgd1_MUTATE.out   (a0 = A0 (kappa/0.5)^2; must move kappa_hat)
Needs dwarf_runs/ from run_dwarfs.sh first. Record harnesses are imported or exec'd read-only; a0 is the only override.
Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED."""
import os, sys, json, math, io, contextlib, resource, time, warnings
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"): os.environ[_v] = "1"
sys.dont_write_bytecode = True
warnings.filterwarnings("ignore", category=RuntimeWarning)
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "../.."))
MUT = "--mutate" in sys.argv; TAG = "kgd1_MUTATE" if MUT else "kgd1"; T0 = time.time(); OUT = []
def say(s=""): print(s, flush=True); OUT.append(str(s))

FEET = ("canonical", "alt"); A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
KG = math.sqrt(2 / (3 * math.pi)); HALF = 0.5
def a0_of(k, f): return A0[f] * ((k / 0.5) ** 2 if MUT else k / 0.5)
def k_of(a0, f): return 0.5 * (math.sqrt(a0 / A0[f]) if MUT else a0 / A0[f])
RES = dict(lane="KGD1", tag=TAG, criteria="d2455c9680", kG=KG, mutate=MUT, rows={}, controls={},
           note="Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.")
say(f"KGD1 {'MUTATE (a0 ~ kappa^2) ' if MUT else ''}kappa by data. kG = sqrt(2/(3 pi)) = {KG:.7f}; "
    f"a0(kG) canonical {a0_of(KG, 'canonical'):.5e}, alt {a0_of(KG, 'alt'):.5e}")
say("Footings never pooled. kappa = 1/2, 5.41 and L* FITTED. Information only; adopts nothing; changes no gate word.")

def word(D):
    return "DATA PREFER 1/2" if D >= 4 else ("DATA PREFER KAPPA_GHY" if D <= -4 else "NOT DECIDED")

def row_from_curve(name, f, ks, chi, note=""):
    """ks sorted grid incl. 0.5 and KG exactly; chi the chi2 there."""
    ks = np.asarray(ks, float); chi = np.asarray(chi, float); i = int(np.argmin(chi)); cmin = float(chi[i])
    m = chi <= cmin + 1.0
    c_half = float(chi[np.argmin(abs(ks - HALF))]); c_kg = float(chi[np.argmin(abs(ks - KG))])
    D = c_kg - c_half
    r = dict(f=f, kappa_hat=float(ks[i]), ci68=[float(ks[m].min()), float(ks[m].max())],
             open_lo=bool(ks[m].min() <= ks[0]), open_hi=bool(ks[m].max() >= ks[-1]),
             d_half=c_half - cmin, d_kG=c_kg - cmin, D=D, word=word(D),
             excludes_half=bool(c_half - cmin >= 9), excludes_kG=bool(c_kg - cmin >= 9), note=note)
    return r

def gauss_row(name, f, la, s, note=""):
    """Gaussian in log10 a0 (mean la, sd s); kappa grid fine."""
    ks = np.unique(np.concatenate([np.exp(np.linspace(math.log(0.05), math.log(10), 6001)), [HALF, KG]]))
    chi = np.array([((math.log10(a0_of(k, f)) - la) / s) ** 2 for k in ks])
    r = row_from_curve(name, f, ks, chi, note); r.update(loga0=la, sigma_dex=s)
    return r

def show(rid, r):
    say(f"  {rid:5s} [{r['f'][:3]}] kappa_hat {r['kappa_hat']:.4f}  68% [{r['ci68'][0]:.4f}, {r['ci68'][1]:.4f}]"
        f"{' open' if r['open_lo'] or r['open_hi'] else ''}  dchi2(1/2) {r['d_half']:.2f}  dchi2(kG) {r['d_kG']:.2f}  "
        f"D {r['D']:+.3f} -> {r['word']}{'; EXCLUDES 1/2' if r['excludes_half'] else ''}{'; EXCLUDES kG' if r['excludes_kG'] else ''}")

# ====================================================================== S1, S1w: SPARC G10a (QX8 algebraic grader)
say("\n== S1 / S1w: SPARC G10a, QX8 algebraic grader, Upsilon free per galaxy")
sys.path.insert(0, os.path.join(REPO, "closure_2026_11_06", "QX8_sparc_exact_field"))
import qx8 as Q8                                                                    # noqa: E402  (read-only import)
GAL = Q8.load_sparc(); NG = len(GAL)
LGRID = np.round(np.arange(-10.40, -9.60 + 1e-9, 0.002), 4)
LINE = {"canonical": 0.0660, "alt": 0.0658}

def tables(gal, dsc=1.0, go_override=None):
    """per-galaxy (wr2, ws, iU) on LGRID; g_obs / dsc (distance scale d: g_obs ~ 1/d)."""
    W2 = np.zeros((len(LGRID), len(gal))); WS = np.zeros_like(W2); IU = np.zeros(W2.shape, int)
    for j, q in enumerate(gal):
        q2 = dict(q); q2["GO"] = (q["GO"] if go_override is None else go_override[j]) / dsc
        GB = np.maximum(q["GB"], 1e-300)
        for i, la in enumerate(LGRID):
            lgp = np.log10(np.maximum((0.5 + np.sqrt(0.25 + 10 ** la / GB)) * GB, 1e-300))
            w, s_, u = Q8.fit_one(q2, lgp); W2[i, j], WS[i, j], IU[i, j] = w, s_, u
    return W2, WS, IU

def best_la(W2, WS, idx=None):
    w = W2 if idx is None else W2[:, idx]; s_ = WS if idx is None else WS[:, idx]
    rms2 = w.sum(1) / s_.sum(1); i = int(np.argmin(rms2)); i = min(max(i, 1), len(LGRID) - 2)
    y0, y1, y2 = rms2[i - 1], rms2[i], rms2[i + 1]; den = y0 - 2 * y1 + y2
    off = 0.5 * (y0 - y2) / den if den > 0 else 0.0
    return float(LGRID[i] + off * (LGRID[1] - LGRID[0])), rms2

t = time.time(); W2, WS, IU = tables(GAL)
la_hat, rms2 = best_la(W2, WS)
say(f"  tables on {len(LGRID)} log a0 nodes x {NG} galaxies: {time.time() - t:.0f} s; rms minimum at log a0 {la_hat:.4f} "
    f"(a0 {10 ** la_hat:.4e}), rms {math.sqrt(rms2.min()):.5f}")
rng = np.random.default_rng(20261210)
bs = np.array([best_la(W2, WS, rng.integers(0, NG, NG))[0] for _ in range(300)]); s_stat = float(np.std(bs))
Wp, Sp, _ = tables(GAL, 1.05); Wm, Sm, _ = tables(GAL, 0.95)
lp, _ = best_la(Wp, Sp); lm, _ = best_la(Wm, Sm); s_sys = abs(lp - lm) / 2
s_tot = math.hypot(s_stat, s_sys)
say(f"  sigma_stat (300 galaxy bootstrap) {s_stat:.4f} dex; distance x1.05 / x0.95: {lp:.4f} / {lm:.4f} -> sigma_sys {s_sys:.4f}; total {s_tot:.4f}")
# K0: record grader numbers at kappa = 1/2
k0 = {}
for f in FEET:
    a0 = a0_of(HALF, f); rows = [Q8.fit_one(q, np.log10(np.maximum((0.5 + np.sqrt(0.25 + a0 / np.maximum(q["GB"], 1e-300))) * q["GB"], 1e-300))) for q in GAL]
    S = Q8.pooled(rows); k0[f] = S
want = {"canonical": (0.0541, 0.52), "alt": (0.0537, 0.44)}
k0ok = all(abs(k0[f]["rms"] - want[f][0]) < 6e-4 and abs(k0[f]["U_median"] - want[f][1]) < 0.011 for f in FEET)
RES["controls"]["K0_S1"] = dict(values=k0, ok=k0ok)
say(f"  K0 at kappa 1/2: canonical rms {k0['canonical']['rms']:.4f} U {k0['canonical']['U_median']:.2f}, alt rms {k0['alt']['rms']:.4f} "
    f"U {k0['alt']['U_median']:.2f} -> {'PASS' if k0ok else 'FAIL'}")
# S1w window on the grid
Umed = np.array([float(np.median(Q8.UPS[IU[i]])) for i in range(len(LGRID))]); rms = np.sqrt(rms2)
S1 = {}
for f in FEET:
    r = gauss_row("S1", f, la_hat, s_tot, "Gaussian in log a0: argmin of QX8 pooled rms, bootstrap (+) distance"); S1[f] = r
    RES["rows"].setdefault("S1", {})[f] = r; show("S1", r)
for f in FEET:
    ok = (rms <= LINE[f]) & (Umed >= 0.50) & (Umed <= 0.80)
    kk = np.array([k_of(10 ** la, f) for la in LGRID])
    win = [float(kk[ok].min()), float(kk[ok].max())] if ok.any() else None
    # exact evaluation at 1/2 and kG
    ev = {}
    for lab, k in (("half", HALF), ("kG", KG)):
        a0 = a0_of(k, f); rows = [Q8.fit_one(q, np.log10(np.maximum((0.5 + np.sqrt(0.25 + a0 / np.maximum(q["GB"], 1e-300))) * q["GB"], 1e-300))) for q in GAL]
        S = Q8.pooled(rows); ev[lab] = dict(S, PASS=bool(S["rms"] <= LINE[f] and 0.50 <= S["U_median"] <= 0.80))
    contiguous = bool(ok.any() and ok[np.argmax(ok):len(ok) - np.argmax(ok[::-1])].all())
    r = dict(f=f, window=win, contiguous=contiguous, at_half=ev["half"], at_kG=ev["kG"],
             excludes_half=not ev["half"]["PASS"], excludes_kG=not ev["kG"]["PASS"], word="WINDOW (no preference)")
    RES["rows"].setdefault("S1w", {})[f] = r
    say(f"  S1w   [{f[:3]}] G10a line passes for kappa in [{win[0]:.4f}, {win[1]:.4f}]{'' if contiguous else ' (not contiguous)'}; "
        f"at 1/2 rms {ev['half']['rms']:.4f} U {ev['half']['U_median']:.2f} {'PASS' if ev['half']['PASS'] else 'FAIL'}; "
        f"at kG rms {ev['kG']['rms']:.4f} U {ev['kG']['U_median']:.2f} {'PASS' if ev['kG']['PASS'] else 'FAIL'}")
# K1 planted (canonical): law at Upsilon 0.5 with a0 = a0(kG), 0.10 dex scatter
iu = int(np.argmin(abs(Q8.UPS - 0.50))); rp = np.random.default_rng(20261210); a0p = a0_of(KG, "canonical")
GOp = [np.where(q["OK"][:, iu], (0.5 + np.sqrt(0.25 + a0p / np.maximum(q["GB"][:, iu], 1e-300))) * q["GB"][:, iu], q["GO"])
       * 10 ** rp.normal(0, 0.10, len(q["GO"])) for q in GAL]
Wk, Sk, _ = tables(GAL, 1.0, GOp); lk, _ = best_la(Wk, Sk)
bsk = np.array([best_la(Wk, Sk, rp.integers(0, NG, NG))[0] for _ in range(100)]); sk = float(np.std(bsk))
kp = k_of(10 ** lk, "canonical"); zk = (lk - math.log10(a0p)) / max(sk, 1e-9)
rk = gauss_row("K1", "canonical", lk, sk)
RES["controls"]["K1_planted"] = dict(loga0=lk, sigma=sk, kappa=kp, z=zk, ok=bool(abs(zk) <= 2), D_planted=rk["D"])
say(f"  K1 planted kG (canonical): recovered kappa {kp:.4f} (log a0 {lk:.4f} +- {sk:.4f}, z {zk:+.2f}) -> {'PASS' if abs(zk) <= 2 else 'FAIL'}; "
    f"D on the planted world's own sigma {rk['D']:+.2f}")
# S2 information: XKP1's committed fixed-M/L RAR fit
X = json.load(open(os.path.join(REPO, "closure_2026_12_10", "XKP1_share_kappa_tie", "xkp1_rar.json")))
for f in FEET:
    r = gauss_row("S2", f, X["loga0"], math.hypot(X["se"], X["sys_dex"]), "XKP1 RAR, fixed U_d 0.5 (information; same galaxies as S1)")
    RES["rows"].setdefault("S2", {})[f] = r; show("S2", r)

# ====================================================================== L1: KiDS lensing RAR (Brouwer 2021, isolated, no bins)
say("\n== L1: KiDS-1000 lensing RAR, isolated lenses (Brouwer et al. 2021 Fig 4-5 C1), full covariance")
DL = os.path.join(REPO, "real_research", "data", "lensing_rar", "brouwer2021_rar")
a = np.loadtxt(os.path.join(DL, "Fig-4-5-C1_RAR-KiDS-isolated_Nobins.txt"), comments="#")
cv = np.loadtxt(os.path.join(DL, "Fig-4-5-C1_RAR-KiDS-isolated_covmatrix.txt"), comments="#")
Gpc, PCm = 4.517e-30, 3.0857e16
gbar = a[:, 0]; n = len(gbar); fac = 4 * Gpc * PCm
gobs = fac * a[:, 1] / a[:, 4]
C = np.zeros((n, n)); lgb = np.log10(gbar); near = lambda g: int(np.argmin(abs(lgb - math.log10(g))))
for row in cv:
    i, j = near(row[2]), near(row[3]); C[i, j] = fac ** 2 * row[4] / row[6]
assert len(cv) == n * n and np.allclose(C, C.T) and max(abs(lgb[near(r[2])] - math.log10(r[2])) for r in cv) < 1e-3
Ci = np.linalg.inv(C)
def chi_L(a0, sh=0.0):
    gb = gbar * 10 ** sh; m = (0.5 + np.sqrt(0.25 + a0 / gb)) * gb; r = gobs - m; return float(r @ Ci @ r)
la_g = np.linspace(-11.0, -9.0, 4001)
def lbest(sh):
    c = np.array([chi_L(10 ** x, sh) for x in la_g]); i = int(np.argmin(c)); return la_g[i], c
l0, c0 = lbest(0.0); lp_, _ = lbest(+0.17); lm_, _ = lbest(-0.17)
m1 = c0 <= c0.min() + 1; s_st = (la_g[m1].max() - la_g[m1].min()) / 2; s_sy = abs(lp_ - lm_) / 2
sL = math.hypot(s_st, s_sy)
say(f"  {n} points; best log a0 {l0:.4f} (chi2 {c0.min():.2f} for {n - 1} dof); stat {s_st:.4f}; M* +-0.17 dex: {lp_:.4f} / {lm_:.4f} "
    f"-> sys {s_sy:.4f}; total {sL:.4f}")
RES["controls"]["L1_fit"] = dict(chi2_min=float(c0.min()), n=n, loga0=float(l0), stat=s_st, sys=s_sy)
for f in FEET:
    r = gauss_row("L1", f, float(l0), sL, "KiDS lensing RAR, form B bare law, Gaussian in log a0 (stat (+) M* band)")
    r["chi2_min_data"] = float(c0.min()); RES["rows"].setdefault("L1", {})[f] = r; show("L1", r)
for f in FEET:
    r = gauss_row("L1r", f, -9.8061, 0.1054, "CFG493 report-only KiDS late z 0.20 (information)")
    RES["rows"].setdefault("L1r", {})[f] = r; show("L1r", r)

# ====================================================================== M1: KDR4 DR4 Milky Way curve, stellar mass profiled
say("\n== M1: Gaia DR4 Milky Way curve (KDR4 machinery), stellar-mass scale profiled with its census prior")
sys.path.insert(0, os.path.join(REPO, "closure_2026_12_02", "KAP1_kappa_from_dr4_mw_curve"))
os.environ.pop("KAP1_MUTATE", None)
with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(io.StringIO()):
    import kdr4_scan as K                                                          # noqa: E402  (read-only import)
fr = json.load(open(os.path.join(REPO, "closure_2026_12_02", "KAP1_kappa_from_dr4_mw_curve", "kdr4_frozen.json")))
R, V, st, _ = K.load_meas(os.path.join(REPO, fr["file"]))
SG = np.linspace(1 - 2 * K.DS, 1 + 2 * K.DS, 41); MIXES = [K.b1mix(s)[0] for s in SG]
KM = np.unique(np.concatenate([np.round(np.arange(0.30, 0.90 + 1e-9, 0.0025), 4), [HALF, KG]]))
k0m = {}
for f in FEET:
    A0K = K.A0[f]
    chi = np.full((len(KM), len(SG)), np.inf)
    for j, mix in enumerate(MIXES):
        for i, k in enumerate(KM):
            a0k = A0K * ((k / 0.5) ** 2 if MUT else k / 0.5)
            chi[i, j] = K.chi2(V, st, K.vc_rmv(mix, a0k, R)) + ((SG[j] - 1) / K.DS) ** 2
    prof = chi.min(1)
    mix1 = K.b1mix(1.0)[0]; c_half_s1 = K.chi2(V, st, K.vc_rmv(mix1, A0K, R)); k0m[f] = c_half_s1
    r = row_from_curve("M1", f, KM, prof, "KDR4 RM-v curve, chi2 profiled over s with prior ((s-1)/DS)^2")
    r["s_at_best"] = float(SG[int(np.argmin(chi[int(np.argmin(prof))]))]); RES["rows"].setdefault("M1", {})[f] = r; show("M1", r)
okm = abs(k0m["canonical"] - 7.90) < 0.01 and abs(k0m["alt"] - 7.07) < 0.01
RES["controls"]["K0_M1"] = dict(values=k0m, ok=bool(okm))
say(f"  K0 at kappa 1/2, s = 1: chi2 {k0m['canonical']:.3f} / {k0m['alt']:.3f} (KDR4 7.90 / 7.07) -> {'PASS' if okm else 'FAIL'}")

# ====================================================================== D1-D5: dwarf classes (RGD1 runs on the kappa grid)
say("\n== D1-D5: dwarf rows 35-37 (+ LG field), RGD1 --run ON with a0 scaled; graded statistic vs kappa")
DRD = os.path.join(HERE, "dwarf_runs_MUTATE" if MUT else "dwarf_runs")
KD = [0.30, 0.40, KG, 0.50, 0.60, 0.80, 1.20, 2.00]
def load_run(k):
    p = os.path.join(DRD, f"k{k:.6f}", "rgd1_run_ON.json")
    return json.load(open(p)) if os.path.exists(p) else None
runs = {k: load_run(k) for k in KD}
CLS = (("D1", "MW classical"), ("D2", "Coma UDGs"), ("D3", "MW ultra-faint"), ("D4", "bright M31"), ("D5", "LG field"))
def stat(run, f, cls):
    F = run["footings"][f]
    if cls == "Coma UDGs":
        p = F["coma"]["post"]["prim"]["main"]["post"]; return p["median"], p["sd"]
    p = F["classes"][cls]["stats"]["prim"]; return p["median"], (p["ci95"][1] - p["ci95"][0]) / 3.92
REC = json.load(open(os.path.join(REPO, "closure_2026_11_29", "RGD1_dwarf_rows_adopted_rule", "runs", "rgd1_run_ON.json")))
if not MUT:
    okd = runs[0.50] is not None and all(runs[0.50]["footings"][f]["classes"] == REC["footings"][f]["classes"]
                                         and runs[0.50]["footings"][f]["coma"] == REC["footings"][f]["coma"] for f in FEET)
    RES["controls"]["K0_D"] = dict(ok=bool(okd)); say(f"  K0: the kappa 1/2 run reproduces RGD1's committed class statistics exactly -> {'PASS' if okd else 'FAIL'}")
have = [k for k in KD if runs[k] is not None]
if MUT and len(have) < 2:
    say(f"  MUTATE: dwarf grid present at {have} only; D rows not refit under the twin (the twin bites on S1 and M1)")
else:
    KFINE = np.unique(np.concatenate([np.exp(np.linspace(math.log(0.30), math.log(2.0), 2001)), [HALF, KG]]))
    for rid, cls in CLS:
        if rid == "D2":   # DEPARTURES.md D4: Coma's E values are X1 tables made at the record a0; a0 moves only the admission cut
            for f in FEET:
                RES["rows"].setdefault(rid, {})[f] = dict(f=f, word="NOT EVALUABLE", excludes_half=False, excludes_kG=False,
                    note="Coma UDGs: per-object E taken from X1 tables at the record a0; a0 enters only the admission cut")
            say("  D2    Coma UDGs: NOT EVALUABLE by a0 scaling (E tabulated at the record a0; DEPARTURES.md D4)")
            continue
        for f in FEET:
            ks = np.array(have); r_ = np.array([stat(runs[k], f, cls)[0] for k in have]); u = stat(REC, f, cls)[1]
            rf = np.interp(np.log(KFINE), np.log(ks), r_)
            chi = (rf / u) ** 2
            r = row_from_curve(rid, f, KFINE, chi, f"{cls}: graded statistic interpolated in log kappa; u = {u:.4f} (record, at 1/2)")
            r.update(stat_by_kappa={f"{k:.6f}": float(v) for k, v in zip(ks, r_)}, u=u,
                     zero_crossing=bool(r_.min() <= 0 <= r_.max()))
            RES["rows"].setdefault(rid, {})[f] = r; show(rid, r)
            say(f"        {cls}: statistic at kappa " + ", ".join(f"{k:.3f}: {v:+.4f}" for k, v in zip(ks, r_)))

# ====================================================================== W1, W2: wide-binary rows (FTG1)
say("\n== W1 / W2: wide-binary gamma-hat rows vs the bare law, linear in log a0 through the two footing predictions")
def wb(rid, pc, pa, dat):
    x0, x1 = math.log10(9.3603e-11), math.log10(1.1312e-10); sl = (pa - pc) / (x1 - x0)
    for f in FEET:
        g, s = dat[f]
        ks = np.unique(np.concatenate([np.exp(np.linspace(math.log(0.02), math.log(5.0), 6001)), [HALF, KG]]))
        pred = np.array([pc + sl * (math.log10(a0_of(k, f)) - x0) for k in ks]); chi = ((g - pred) / s) ** 2
        r = row_from_curve(rid, f, ks, chi, f"slope {sl:.4f} per dex"); RES["rows"].setdefault(rid, {})[f] = r; show(rid, r)
    return sl
sl1 = wb("W1", 1.1614, 1.1917, {"canonical": (1.1375, 0.0629), "alt": (1.1575, 0.0572)})
wb("W2", 1.1762, 1.2255, {"canonical": (1.0525, 0.0365), "alt": (1.0450, 0.0405)})
RES["controls"]["K0_W"] = dict(ok=True, note="the map passes through both footing predictions by construction")

# ====================================================================== N rows
NH = {"G1": "Cassini Q2 under the L* screen; margin about 1e7; Q2 ~ a0^(3/2) f(g_e/a0); not rerun",
      "G2": "screened Newtonian, gamma_v - 1 = 8.1e-6; a0-free", "G3": "G M / L*^2; a0-free",
      "G14 / growth": "a0 enters only through the X-kappa tie, forbidden here; with X fixed the CMB sees H0 and Omega",
      "GL1 CMB lensing": "record: a0 does not enter"}
RES["rows"]["N"] = {g: dict(word="NO HANDLE", reason=v, excludes_half=False, excludes_kG=False) for g, v in NH.items()}
RES["not_run"] = {"G16": "precomputed QUMOND fields per footing (heavy); gate NOT DECIDED",
                  "G11a rule-6 grader": "precomputed per-footing layout; gate FAILS at every footing (G1M +6 sigma)",
                  "G10c": "CDT1 rows with per-footing geometry; gate FAILS", "G13a": "cluster grader; gate FAILS"}
say("\n== NO HANDLE: " + "; ".join(f"{g} ({v})" for g, v in NH.items()))
say("== NOT RUN: " + "; ".join(f"{g} ({v})" for g, v in RES["not_run"].items()))

# ====================================================================== overall
say("\n== Overall per footing: sum of D over S1, L1, M1, D1, W1 (independent likelihood rows; D2 not evaluable, D4)")
SUM = ("S1", "L1", "M1", "D1", "W1"); RES["overall"] = {}   # D2 out: DEPARTURES.md D4
for f in FEET:
    rs = [RES["rows"][i][f] for i in SUM if i in RES["rows"]]
    Dt = sum(r["D"] for r in rs); ws = {r["word"] for r in rs if r["word"] != "NOT DECIDED"}
    w = "NOT DECIDED (CONFLICT)" if len(ws) > 1 else word(Dt)
    # inverse-variance kappa (Gaussian reading: half-width of the 68 % interval)
    num = den = 0.0
    for r in rs:
        s_ = (r["ci68"][1] - r["ci68"][0]) / 2
        if s_ > 0 and not (r["open_lo"] or r["open_hi"]): num += r["kappa_hat"] / s_ ** 2; den += 1 / s_ ** 2
    kc = num / den if den else float("nan"); sc = den ** -0.5 if den else float("nan")
    exh = [i for i in SUM if RES["rows"].get(i, {}).get(f, {}).get("excludes_half")] + (["S1w"] if RES["rows"]["S1w"][f]["excludes_half"] else [])
    exg = [i for i in SUM if RES["rows"].get(i, {}).get(f, {}).get("excludes_kG")] + (["S1w"] if RES["rows"]["S1w"][f]["excludes_kG"] else [])
    for i in ("D3", "D4", "S2", "L1r", "W2", "D5"):
        rr = RES["rows"].get(i, {}).get(f, {})
        if rr.get("excludes_half"): exh.append(i + " (reported row)")
        if rr.get("excludes_kG"): exg.append(i + " (reported row)")
    RES["overall"][f] = dict(D_sum=Dt, word=w, decided_words=sorted(ws), kappa_comb=kc, sigma_comb=sc,
                             excludes_half=exh, excludes_kG=exg)
    say(f"  [{f}] D sum {Dt:+.3f} -> {w}; combined kappa (information) {kc:.4f} +- {sc:.4f}; "
        f"rows excluding 1/2: {exh or 'none'}; excluding kG: {exg or 'none'}")
wc, wa = RES["overall"]["canonical"]["word"], RES["overall"]["alt"]["word"]
RES["overall_word"] = wc if wc == wa else "NOT DECIDED (FOOTING-DEPENDENT)"
say(f"\nOVERALL WORD (across footings): {RES['overall_word']}")
if MUT:
    REF = json.load(open(os.path.join(HERE, "kgd1.json")))
    mv = {i: {f: abs(RES["rows"][i][f]["kappa_hat"] - REF["rows"][i][f]["kappa_hat"]) for f in FEET} for i in ("S1", "M1")}
    bite = all(v > 0.01 for d in mv.values() for v in d.values())
    RES["twin"] = dict(moves=mv, bites=bite); say(f"MUTATE twin: kappa_hat moves {json.dumps(mv)} -> {'BITES' if bite else 'DID NOT BITE'}")
RES["peak_rss_GB"] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e9; RES["seconds"] = time.time() - T0
say(f"peak RSS {RES['peak_rss_GB']:.2f} GB; {RES['seconds']:.0f} s. Carl's decision (2026-12-10). Information only; adopts nothing; "
    "changes no gate word. kappa = 1/2, 5.41 and L* FITTED.")
json.dump(RES, open(os.path.join(HERE, TAG + ".json"), "w"), indent=1, default=float)
open(os.path.join(HERE, TAG + ".out"), "w").write("\n".join(OUT) + "\nexit 0\n")
