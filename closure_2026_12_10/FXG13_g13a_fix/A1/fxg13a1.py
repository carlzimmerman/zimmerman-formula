#!/usr/bin/env python3
"""FXG13 A1 (A1/FROZEN_CRITERIA.md, committed alone first): does action (A)'s held-charge constraint (SHELL1: H = rho Phi +
K rho^2 / (2m) constant on a held zone; static root at m_L absent iff u = m_L |Phi| / (K rho) lies in
(1 - sqrt(1 - r), 1 + sqrt(1 - r)), r = m_L / m_E) force hot systems into a concentrated layout while groups keep theirs?
Bracket C (collapse): unheld charge inside r_ta goes to the centre, Mc(r_ta) kept.  Graded on ZN4's own chain (OTA1's
driver with a new wrapper), X-COP from the same run, and G11a (G11R1's harness).
  nice -n 15 python3 -I -B fxg13a1.py            -> fxg13a1.json / .out
  nice -n 15 python3 -I -B fxg13a1.py MUTATE     -> window inverted (M1), fxg13a1_MUTATE.*
Information only: adopts nothing, changes no gate word.  kappa = 1/2, 5.41 and L* FITTED.  Footings never pooled."""
import hashlib, json, math, os, sys, time, resource
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"): os.environ[_v] = "1"
import numpy as np

HERE_A1 = os.path.dirname(os.path.abspath(__file__)); REPO_A1 = os.path.abspath(os.path.join(HERE_A1, "..", "..", ".."))
MUTA = len(sys.argv) > 1 and sys.argv[1] == "MUTATE"; TAGA = "_MUTATE" if MUTA else ""
T0A = time.time(); LOGA = []
RESA = dict(lane="FXG13 A1", mutate_run=MUTA, checks={}, window={}, hosts={}, chain={}, g11={}, cmb={}, words={})
def PA(*a):
    s = " ".join(str(x) for x in a); LOGA.append(s); print(s, flush=True)
def jdA(o):
    if hasattr(o, "tolist"): return o.tolist()
    if isinstance(o, (np.floating, np.integer)): return o.item()
    if isinstance(o, np.bool_): return bool(o)
    return str(o)
def saveA():
    RESA["seconds"] = round(time.time() - T0A, 1); RESA["peak_rss_gb"] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e9
    json.dump(RESA, open(os.path.join(HERE_A1, f"fxg13a1{TAGA}.json"), "w"), indent=1, default=jdA)
    open(os.path.join(HERE_A1, f"fxg13a1{TAGA}.out"), "w").write("\n".join(LOGA) + "\n")
def chkA(name, ok, **kw):
    RESA["checks"][name] = dict(pass_=bool(ok), **kw); PA(f"CHECK {name}: {'PASS' if ok else 'FAIL'} {json.dumps(kw, default=jdA)}")
def shaA(p): return hashlib.sha256(open(p, "rb").read()).hexdigest()

MU_E = 17.02; MU_L = {"canonical": 0.912, "alt": 0.759}; MU_L_HI = {"canonical": 1.000, "alt": 0.765}
def window(muL, muE=MU_E):
    r = (muL / muE) ** 2; s = math.sqrt(1 - r); return 1 - s, 1 + s
PA("FXG13 A1: held-charge constraint and hot-system layouts.  Adopts nothing; changes no gate word.")
for f in MU_L:
    lo, hi = window(MU_L[f]); RESA["window"][f] = dict(mu_L=MU_L[f], r=(MU_L[f] / MU_E) ** 2, u_lo=lo, u_hi=hi)
    PA(f"  [{f}] mu_L {MU_L[f]} / mu_E {MU_E}: no static root iff u in ({lo:.6f}, {hi:.6f})")

# ---------------------------------------------------------------- K0: SHELL1's bin-1 no-root charge from the window
S1J = json.load(open(os.path.join(REPO_A1, "deepseek_push", "AGENTS_2026_12_10", "SHELL1", "shell1_model.json")))
def _find_rows(o):
    if isinstance(o, dict):
        if "eps_ratio" in o and "no_root_Mb" in o: yield o
        for v in o.values(): yield from _find_rows(v)
    elif isinstance(o, list):
        for v in o: yield from _find_rows(v)
rows1 = [q for q in _find_rows(S1J) if q.get("foot") == "canonical" and abs(q.get("mu_L", 0) - 0.912) < 1e-9 and q.get("bin", 1) == 1]
q = rows1[0]; lo, hi = window(0.912)
u = np.array([np.nan if v is None else v for v in q["eps_ratio"]], float) * (0.912 / MU_E) ** 2 / 2.0
shell_mb = np.diff(np.r_[0.0, np.array(q["C_form"] if "C_form" in q else q["N0"], float)]) if ("C_form" in q or "N0" in q) else None
if shell_mb is None:
    shell_mb = np.array([6.8011, 2.6131, 3.8087, 4.5424, 5.1630, 5.7065, 6.1618, 6.5331, 6.8287, 7.0591, 4.2688, 0, 0, 0, 0])
nr = np.isfinite(u) & (u > lo) & (u < hi)
mine = float(shell_mb[nr].sum())
chkA("K0_SHELL1_no_root_charge", abs(mine - q["no_root_Mb"]) <= 1e-3, mine=mine, shell1=q["no_root_Mb"], shells_no_root=(np.nonzero(nr)[0] + 1).tolist())

# ---------------------------------------------------------------- the transform (shared by both harnesses)
def shell_transform(r, Mc, Mb, Gc, muL, rta, invert=False):
    """r grid (increasing), Mc cold enclosed, Mb baryon enclosed, Gc gravitational constant in the same units, muL in
    1/[r].  Returns (Mc_new, stats).  Unheld = rho_c > 0, r <= rta, u in the window (or its complement if invert)."""
    M = Mc + Mb; dM = np.diff(np.r_[0.0, M])
    # Phi(r) = -G M(r)/r - G * sum_{r' > r} dM / r'
    outer = np.r_[np.cumsum((dM / r)[::-1])[::-1][1:], 0.0]
    Phi = -Gc * M / r - Gc * outer
    dMc = np.diff(np.r_[0.0, Mc]); vol = 4.0 / 3.0 * math.pi * np.diff(np.r_[0.0, r ** 3]); rho = dMc / vol
    K = 4 * math.pi * Gc
    return Phi, rho, dMc, K
CORE = {"frac": 0.01}   # D2: moved charge as a uniform core of radius CORE*r_ta
def unheld_layout(r, Mc, Mb, Gc, mu_per_len, muL_perMpc, rta, invert=False):
    Phi, rho, dMc, K = shell_transform(r, Mc, Mb, Gc, mu_per_len, rta)
    lo, hi = window(muL_perMpc)
    with np.errstate(divide="ignore", invalid="ignore"):
        u = mu_per_len ** 2 * np.abs(Phi) / (K * rho)
    inwin = (u > lo) & (u < hi)
    if invert: inwin = ~inwin
    un = (rho > 0) & (r <= rta * (1 + 1e-12)) & inwin
    moved = float(dMc[un].sum()); held = np.where(un, 0.0, dMc)
    Mnew = np.cumsum(held) + moved * np.clip((r / (CORE["frac"] * rta)) ** 3, 0.0, 1.0)
    tot = float(np.interp(rta, r, Mc)); frac = moved / tot if tot > 0 else float("nan")
    rstar = float(r[un].max()) if un.any() else 0.0
    return Mnew, dict(unheld_frac=frac, r_star=rstar, r_star_over_rta=rstar / rta if rta > 0 else float("nan"),
                      u_at_rta_half=float(np.interp(0.5 * rta, r, u)), u_at_rta_tenth=float(np.interp(0.1 * rta, r, u)))

# K1: planted SIS: u = mu^2 r^2 (1 + ln(r_t / r)) with sigma = 300 / 1000 km/s (Mpc, Msun, km/s units)
G_MPC = 4.30091e-9
for sig in (300.0, 1000.0):
    rt = 2.0; rg = np.geomspace(1e-3, rt, 16000); Mc = 2 * sig ** 2 * rg / G_MPC  # D3: 16000 points
    Phi, rho, dMc, K = shell_transform(rg, Mc, np.zeros_like(rg), G_MPC, 1.0, rt)
    with np.errstate(divide="ignore", invalid="ignore"): uu = np.abs(Phi) / (K * rho)
    rr = np.sqrt(rg * np.r_[rg[0] / (rg[1] / rg[0]), rg[:-1]]); pick = (rg > 0.05) & (rg < 1.5)
    ana = rg ** 2 * (1 + np.log(rt / rg))
    err = float(np.median(np.abs(uu[pick] / ana[pick] - 1)))
    chkA(f"K1_SIS_u_closed_form|sigma{int(sig)}", err <= 1e-3, median_rel=err, note="shell-averaged density vs point formula; T2 says sigma cancels")
saveA()

# ---------------------------------------------------------------- the G11a groups (G11R1's harness) and the u statistics
PA("\n===== G11a groups: G11R1's harness, hook on M3_formB")
GRP = os.path.join(REPO_A1, "closure_2026_12_09", "G11R1_g11a_grader_reconciliation", "g11r1.py")
GS = open(GRP).read(); GCUT = GS[:GS.index("# ======================================================================== 1. THE WALK")]
GNS = {"__file__": GRP, "__name__": "g11r1_lib"}
_a = sys.argv; sys.argv = [GRP]; exec(compile(GCUT, GRP, "exec"), GNS); sys.argv = _a
NSG, node, model_full, g_krr, lin, gsum, gline = GNS["NS"], GNS["node"], GNS["model_full"], GNS["g_krr"], GNS["lin"], GNS["gsum"], GNS["gline"]
M3_G11R1 = NSG["M3_formB"]
ISOJ = json.load(open(os.path.join(REPO_A1, "closure_2026_12_03", "ISO1_g11a_isolation_selection", "iso1_g11a.json")))
REFW = {f: ISOJ["regrade"][f"R6cX|{f}"]["CENTRAL"]["chi2"] for f in ("canonical", "alt")}
HOOK = dict(on=False, stats=[], foot=None)
RG_GRP = np.geomspace(1e-4, 40.0, 3000)
def M3_hook(f, Mb, z, k, sup="S1", mult=1.0, t1=False):
    base = M3_G11R1(f, Mb, z, k, sup, mult, t1)
    if not HOOK["on"] or not str(sup).startswith("R6"): return base
    p = node(f, "c", math.log10(Mb)); rM = NSG["rM_Mpc"](Mb, NSG["A0"][f]); rta = float(p["xta"]) * rM
    Mt = np.asarray(base(RG_GRP), float); Mc = Mt - Mb; Mbv = np.full_like(RG_GRP, Mb)
    Mnew, st = unheld_layout(RG_GRP, Mc, Mbv, G_MPC, MU_L[f], MU_L[f], rta, invert=MUTA)
    st.update(lgMb=math.log10(Mb), rta_mpc=rta); HOOK["stats"].append(st)
    tot = Mb + Mnew
    return lambda r, tot=tot: np.interp(np.asarray(r, float), RG_GRP, tot, left=Mb)
NSG["M3_formB"] = M3_hook
for f in ("canonical", "alt"):
    g0 = g_krr(lin(model_full(f, "W1"))); chkA(f"K0_G11a_base_W1|{f}", abs(g0["chi2"] / REFW[f] - 1) <= 1e-6, chi2=g0["chi2"], ref=REFW[f])
    RESA["g11"][f"base|W1|{f}"] = gsum(g0)
    HOOK.update(on=True, stats=[])
    try:
        for ch in ("W1", "W0"):
            g = g_krr(lin(model_full(f, ch))); RESA["g11"][f"C|{ch}|{f}"] = gsum(g); PA(f"  [C|{ch}|{f}] {gline(g)}")
        st0 = list(HOOK["stats"])
        CORE["frac"] = 0.05
        g = g_krr(lin(model_full(f, "W1"))); RESA["g11"][f"C05|W1|{f}"] = gsum(g); PA(f"  [C05 (r_c 0.05 r_ta)|W1|{f}] {gline(g)}")
        HOOK["stats"] = st0
    finally:
        HOOK["on"] = False; CORE["frac"] = 0.01
    st = HOOK["stats"]; uf = np.array([s["unheld_frac"] for s in st]); lg = np.array([s["lgMb"] for s in st])
    RESA["hosts"][f"groups|{f}"] = dict(n=len(st), unheld_frac_median=float(np.nanmedian(uf)), unheld_frac_16_84=np.nanquantile(uf, [0.16, 0.84]).tolist(),
                                        lgMb_range=[float(lg.min()), float(lg.max())], r_star_over_rta_median=float(np.median([s["r_star_over_rta"] for s in st])),
                                        rta_median=float(np.median([s["rta_mpc"] for s in st])))
    PA(f"  [{f}] groups: {len(st)} layout calls; unheld fraction median {np.nanmedian(uf):.3f} (16-84 {np.nanquantile(uf, 0.16):.3f}-{np.nanquantile(uf, 0.84):.3f}); "
       f"r_*/r_ta median {RESA['hosts'][f'groups|{f}']['r_star_over_rta_median']:.3f}; r_ta median {RESA['hosts'][f'groups|{f}']['rta_median']:.2f} Mpc")
    saveA()

# ---------------------------------------------------------------- ZN4's own chain through OTA1's driver
PA("\n===== ZN4's own chain (OTA1's driver, wrapper mode 'shell')")
OTP = os.path.join(REPO_A1, "closure_2026_11_14", "OTA1_outer_share_to_turnaround", "ota1_grade.py")
OT = open(OTP).read(); OT = OT[:OT.rindex('if __name__ == "__main__":')]
ONS = {"__file__": OTP, "__name__": "ota1_lib"}
exec(compile(OT, OTP, "exec"), ONS)
PA(f"  OTA1 driver sha256 {shaA(OTP)[:16]} (its job() and cache are not used)")
SHELL_CODE = r'''
OTA_STAT = []; OTA_CUR = {"i": -1, "hk": ""}
_SH_ORIG = zn1_fn
def _sh_window(muL, muE=17.02):
    r_ = (muL / muE) ** 2; s_ = math.sqrt(1 - r_); return 1 - s_, 1 + s_
def zn1_fn(foot, tag, pp, z):
    f = _SH_ORIG(foot, tag, pp, z)
    if ZN1_MODE != "fs" or SH_CFG["mode"] == "off": return f
    xc = "R500" not in pp; rta = float(pp["rta"]); muL = SH_CFG["muL"][foot]; mu = muL / MPCE
    rg = np.geomspace(rta * 1e-4, max(rta * 4.0, float(RM[-1])), 3000)
    Mc = np.asarray(f(rg), float); mbarr = np.asarray(pp["Mb"], float)
    ok = mbarr.shape == RM.shape
    Mb = np.interp(rg, RM, mbarr) if ok else np.zeros_like(rg)
    M = Mc + Mb; dM = np.diff(np.r_[0.0, M]); outer = np.r_[np.cumsum((dM / rg)[::-1])[::-1][1:], 0.0]
    Phi = -GE * M / rg - GE * outer
    dMc = np.diff(np.r_[0.0, Mc]); vol = 4.0 / 3.0 * math.pi * np.diff(np.r_[0.0, rg ** 3]); rho = dMc / vol
    lo, hi = _sh_window(muL)
    with np.errstate(divide="ignore", invalid="ignore"):
        u = mu ** 2 * np.abs(Phi) / (4 * math.pi * GE * rho)
    inwin = (u > lo) & (u < hi)
    if SH_CFG["invert"]: inwin = ~inwin
    un = (rho > 0) & (rg <= rta * (1 + 1e-12)) & inwin
    moved = float(dMc[un].sum()); Mnew = np.cumsum(np.where(un, 0.0, dMc)) + moved * np.clip((rg / (SH_CFG.get("core", 0.01) * rta)) ** 3, 0.0, 1.0)
    tot = float(np.interp(rta, rg, Mc))
    OTA_STAT.append(dict(i=(-1 if xc else OTA_CUR["i"]), hk=("xcop" if xc else OTA_CUR["hk"]), foot=foot, xcop=xc, mb_on_RM=bool(ok),
                         unheld_frac=(moved / tot if tot > 0 else None), r_star_over_rta=(float(rg[un].max()) / rta if un.any() else 0.0),
                         rta_mpc=rta / MPCE, cons=float(np.interp(rta, rg, Mnew) / tot - 1) if tot > 0 else 0.0,
                         u_half=float(np.interp(0.5 * rta, rg, u)), u_tenth=float(np.interp(0.1 * rta, rg, u))))
    def g(r):
        r = np.asarray(r, float); return np.where(r <= rta, np.interp(r, rg, Mnew, left=0.0), f(r))
    return g
'''
def xfile_shell(cfg):
    code = f"SH_CFG = {cfg!r}\n" + SHELL_CODE
    x = "sub('def grade_clusters(foot, rule=True, tag=\"A_c2b_refit\"):', " + repr(code) + " + 'def grade_clusters(foot, rule=True, tag=\"A_c2b_refit\"):')\n"
    x += "sub('pp = prep(int(i), foot, hk); Mtot = (pp[\"Mfair\"]', 'OTA_CUR[\"i\"] = int(i); OTA_CUR[\"hk\"] = hk; pp = prep(int(i), foot, hk); Mtot = (pp[\"Mfair\"]')\n"
    return ONS["G5"] + x
def chain(name, fs, cfg):
    t = time.time(); R = ONS["run"](fs, "fs", xfile_shell(cfg), ONS["SH"])
    O = dict(cfg=cfg, fs=fs, cells={ft: ONS["cellsf"](R, ft) for ft in ("canonical", "alt")},
             xcop={ft: {k: R["footings"][ft][k] for k in ("mean", "rms")} for ft in ("canonical", "alt")}, stat=R.get("ota1", []))
    PA(f"  [{name} f* {fs}] done in {time.time() - t:.0f} s")
    for ft in ("canonical", "alt"):
        c = O["cells"][ft]; bad = sorted({k for h in c for k, v in c[h].items() if abs(v["Z"]) > 2})
        PA(f"    {ft}: " + " | ".join(f"{h} M3 {c[h]['G-OUT-M3']['Z']:+.3f} Mall {c[h]['G-OUT-Mall']['Z']:+.3f} IN-Mall {c[h]['G-IN-Mall']['Z']:+.2f} MID-T3 {c[h]['G-MID-T3']['Z']:+.2f}" for h in c)
           + f" | over 2: {bad} | X-COP mean {O['xcop'][ft]['mean']:+.4f} rms {O['xcop'][ft]['rms']:.4f}")
    return O
CFG_OFF = dict(mode="off", muL=MU_L, invert=False); CFG_C = dict(mode="shell", muL=MU_L, invert=MUTA)
CFG_C05 = dict(CFG_C, core=0.05)
JOBS = [("C", "0.034", CFG_C)] if MUTA else [("BASE", "0.034", CFG_OFF), ("C", "0.034", CFG_C), ("C", "0.0615", CFG_C), ("C05", "0.034", CFG_C05)]
for name, fs, cfg in JOBS:
    O = chain(name, fs, cfg); RESA["chain"][f"{name}|{fs}"] = {k: v for k, v in O.items() if k != "stat"}
    st = [s for s in O["stat"] if s.get("unheld_frac") is not None]
    if name == "BASE":
        for ft in ("canonical", "alt"):
            for h, ref in (("h0672", 4.408134), ("h0686", 4.073681)):
                zz = O["cells"][ft][h]["G-OUT-M3"]["Z"]
                if ft == "canonical": chkA(f"K0_chain_base|{ft}|{h}", abs(zz - ref) <= 1e-6, Z=zz, ref=ref)
                else: RESA.setdefault("info", {})[f"chain_base_alt|{h}"] = dict(Z=zz, note="D3: no separate alt chain record on disk")
            chkA(f"K0_chain_xcop|{ft}", abs(O["xcop"][ft]["mean"] - 0.0129) <= 2e-3 and abs(O["xcop"][ft]["rms"] - 0.0750) <= 2e-3, **O["xcop"][ft])
    else:
        cons = max(abs(s["cons"]) for s in st); chkA(f"K1_counted_once|{fs}", cons <= 1e-9, max_rel=cons)
        for grp, sel in (("KiDS", lambda s: not s["xcop"]), ("X-COP", lambda s: s["xcop"])):
            for ft in ("canonical", "alt"):
                v = [s for s in st if sel(s) and s["foot"] == ft]
                if not v: continue
                uf = np.array([s["unheld_frac"] for s in v]); rs = np.array([s["r_star_over_rta"] for s in v]); ta = np.array([s["rta_mpc"] for s in v])
                RESA["hosts"][f"{grp}|{ft}|{fs}"] = dict(n=len(v), unheld_frac_median=float(np.median(uf)), unheld_frac_16_84=np.quantile(uf, [0.16, 0.84]).tolist(),
                                                         r_star_over_rta_median=float(np.median(rs)), rta_median=float(np.median(ta)),
                                                         mb_on_RM_all=bool(all(s["mb_on_RM"] for s in v)))
                PA(f"    hosts {grp} [{ft}] n {len(v)}: unheld fraction median {np.median(uf):.3f} (16-84 {np.quantile(uf, 0.16):.3f}-{np.quantile(uf, 0.84):.3f}); "
                   f"r_*/r_ta median {np.median(rs):.3f}; r_ta median {np.median(ta):.2f} Mpc; baryons on RM {RESA['hosts'][f'{grp}|{ft}|{fs}']['mb_on_RM_all']}")
    saveA()

# ---------------------------------------------------------------- words
PA("\n===== words")
W = {}
for ft, hk in (("canonical", "h0672"), ("alt", "h0686")):
    g13 = {}
    for fs in ("0.034", "0.0615"):
        k = f"C|{fs}"
        if k in RESA["chain"]:
            c = RESA["chain"][k]["cells"][ft]; g13[fs] = all(abs(c[h]["G-OUT-M3"]["Z"]) <= 2 for h in c)
    g13pass = any(g13.values())
    g11 = RESA["g11"].get(f"C|W1|{ft}", {}).get("chi2"); g11ok = g11 is not None and g11 <= RESA["g11"][f"base|W1|{ft}"]["chi2"]
    xc = RESA["chain"].get("C|0.034", {}).get("xcop", {}).get(ft); xok = xc is not None and abs(xc["mean"]) <= 0.05 and xc["rms"] <= 0.10
    kid = RESA["hosts"].get(f"KiDS|{ft}|0.034", {}).get("unheld_frac_median"); grp = RESA["hosts"].get(f"groups|{ft}", {}).get("unheld_frac_median")
    sep = kid is not None and grp is not None and kid > grp
    if g13pass and g11ok and xok and sep: w = "DERIVED THRESHOLD PLAYS v*"
    else: w = "NO DERIVED v*"
    W[ft] = dict(word=w, G13a_pass=g13pass, G13a_by_fs=g13, G11a_chi2=g11, G11a_not_worse=g11ok, xcop_pass=xok, xcop=xc,
                 clusters_unheld=kid, groups_unheld=grp, separates_in_needed_direction=sep)
    PA(f"  [{ft}] {w}: {W[ft]}")
RESA["words"] = W
nf = sum(1 for c in RESA["checks"].values() if not c["pass_"])
PA(f"\nchecks: {len(RESA['checks']) - nf} pass, {nf} fail.  done [{time.time() - T0A:.0f} s], peak RSS {resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e9:.2f} GB.")
PA("Information only; adopts nothing; changes no gate word.  kappa = 1/2, 5.41 and L* FITTED.")
saveA()
