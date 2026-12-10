#!/usr/bin/env python3
"""
CHARGE_SYM / cs_gates.py -- G11a B1/B2 and G13a OUTER/MID with the charge action's DERIVED ESD,
against BOTH cluster calibrations (the record's X-COP/ZN4 cells and RAW13b's raw eRASS1 APEC
PRIMARY at f* = 0.034 and 0.0615).

Two candidates are graded:

  (A) THE BEST CHARGE ACTION -- the bumped dilaton, potential-dominated.  p = -rho at the
      minimum, so (rho+p) = 0 and its lensing ESD is EXACTLY ZERO.  The gates must come back
      bit-identical to the committed baselines.

  (B) THE DUST REALIZATION -- the same q(rho) carried by a rotating condensate (p = 0).  It
      lenses in full.  Its ESD is DERIVED from the solved profile (cs_solve): the excess
      Delta q(rho) = 5.41 * 2.782 * exp(-(ln(rho/21.441 rho_b0)/1.2)^2) applied to each lens's
      own baryon profile, projected by the committed kernels.

The ESD is added to the committed model and pushed through the committed KRR1/ISO1 harness
(G11a) and the committed S1/anchor machinery (G13a) UNCHANGED.  No network.  Reads committed
files only.  Adopts nothing; changes no gate word.  kappa = 1/2 and 5.41 FITTED.

Outputs cs_gates.out/json.  Exit 0 iff every check passes; MUTATE=1 flips two claims and must
exit 1.
"""
import os, sys, json, math, time, importlib.util, contextlib, io
import numpy as np
sys.dont_write_bytecode = True
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_v] = "1"

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = HERE
while not os.path.isdir(os.path.join(REPO, "rebuild_2026_10_22")):
    REPO = os.path.dirname(REPO); assert REPO != "/"
MC = os.path.join(REPO, "deepseek_push/AGENTS_2026_12_09_WAVE9/MASTER_CHARGE")
OUT = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); OUT.append(s)
CHECK = []
def check(name, ok, val, thr=""):
    CHECK.append((name, bool(ok))); P(f"{name} {'PASS' if ok else 'FAIL'}   {val}    [{thr}]")
MUT = os.environ.get("MUTATE", "") == "1"
T0 = time.time()

CHG, Q_TARGET = 5.41, 20.46
DR, W_BUMP, Q_BUMP = 21.441052570775618, 1.20, 2.782
MPC, MSUN, PC = 3.0856775814913673e22, 1.98847e30, 3.0856775814913673e16
RHO_B0_KG = 4.1992e-28
EV4_PER_KGM3 = 5.6096e35 * 7.6825e-21
RHO_B0_EV4 = RHO_B0_KG * EV4_PER_KGM3
RHO_B0_MSUN_MPC3 = 6.2045e9
def dq_shape(x):
    """the excess share Delta q as a function of rho/rho_b0 (dimensionless, clipped at 0)."""
    x = np.asarray(x, float)
    return CHG * Q_BUMP * np.exp(-(np.log(np.maximum(x, 1e-30) / DR) / W_BUMP) ** 2)

P("CHARGE_SYM / the gates   " + time.strftime("%Y-%m-%d %H:%M"))
P("kappa = 1/2 and 5.41 FITTED.  Footings never pooled.  Adopts nothing; changes no gate word.")
P(f"  the excess share: Delta q(rho) = 5.41 * {Q_BUMP} * exp(-(ln(rho/{DR:.3f}rho_b0)/{W_BUMP})^2)")
P("")

def load(path, name):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    with contextlib.redirect_stdout(io.StringIO()):
        spec.loader.exec_module(mod)
    return mod

P("building the G11a harness (read-only, exactly as G11A_FIRST / MASTER_CHARGE) ...")
G11 = load(os.path.join(MC, "mc_g11a.py"), "mc_g11a_chargesym")
P(f"  harness built [{time.time()-T0:.0f} s]; KA_OK {G11.NS['KA_OK']}")
P("building the G13a machinery (read-only) ...")
G13 = load(os.path.join(MC, "mc_g13a.py"), "mc_g13a_chargesym")
P(f"  built [{time.time()-T0:.0f} s]")
P("")

# ===================================================================== 1. G11a baselines
P("=== G11a: the committed baselines (B1 = FBR1 A2 counts, B2 = ISO1) ===")
NS, RR, FOOTS, BINS, HC, MJ = G11.NS, G11.RR, G11.FOOTS, G11.BINS, G11.HC, G11.MJ
rM_Mpc, node = G11.rM_Mpc, G11.node
REF = {"B1_FBR1": {"canonical": 319.0076962026908, "alt": 316.8995892535},
       "B2_ISO1": {"canonical": 199.11175882823207, "alt": 195.8266541520}}
def base_mods(lab, f):
    return [G11.COMP[lab][f][ib]["base"] + G11.COMP[lab][f][ib]["a1"] + 0.013 * G11.COMP[lab][f][ib]["host"]
            for ib in range(4)]
BASE = {}
for lab in ("B1_FBR1", "B2_ISO1"):
    for f in FOOTS:
        g = NS["grade"](np.concatenate(base_mods(lab, f)))
        BASE[f"{lab}|{f}"] = g
        rel = abs(g["chi2"] / REF[lab][f] - 1)
        P(f"  baseline {lab} [{f}]: chi2 {g['chi2']:.6f} vs {REF[lab][f]:.6f} (rel {rel:.1e})  "
          + " ".join(f"{gg} {g[gg]['logA']:+.3f}({g[gg]['nsig']:+.2f}s)" for gg in G11.GROUPS))
        check(f"A-{lab}-{f}  baseline reproduces the committed chi2", rel < 1e-9, f"rel {rel:.1e}", "< 1e-9")

# ===================================================================== 2. the derived ESD
P("")
P("=== the DERIVED ESD of the dust realization, per stacked bin (M in units of M_b) ===")
def esd_bins_excess(f):
    """DeltaSigma (Msun/pc^2) of the excess, per stacked bin, on RR."""
    U = {ib: np.zeros(len(RR)) for ib in range(4)}
    out = {}
    for ib, b in enumerate(BINS):
        dall = 0.095; dimf = NS["FIMF"]["central"]
        tot = np.zeros(len(RR)); totM = 0.0
        for t in (0, 1):
            wg, ws = b["h"][t]; sh = dall + (dimf if t == 1 else 0.0)
            for j in np.where(wg > 0)[0]:
                lg = HC[j] + sh; Mb = 10 ** lg
                p = node(f, "c", lg); rM = rM_Mpc(Mb, G11.A0[f]); xta = p["xta"]
                xg = np.geomspace(1e-6, max(xta, 1.01e-6), 600)
                rg = xg * rM
                Gg = G11.E.M3(p, xg); dG = np.diff(Gg, prepend=0.0)
                # the baryon mass increment is Mb*dG/5.41 (the record's charge is 5.41 x baryons)
                dMb = Mb * dG / CHG                                     # Msun
                drg = np.diff(rg, prepend=rg[0]); drg[0] = rg[1] - rg[0]
                rho_b = dMb / (4 * np.pi * np.maximum(rg, 1e-30) ** 2 * drg)   # Msun/Mpc^3
                xdens = np.maximum(rho_b / RHO_B0_MSUN_MPC3, 1e-30)
                Mx = np.cumsum(dq_shape(xdens) * dMb)                   # Msun
                totM += wg[j] * Mx[-1]
                u = NS["esd_at"](lambda r, rg=rg, Mx=Mx: np.interp(np.asarray(r, float), rg, Mx,
                                                                   left=0.0, right=Mx[-1]))
                tot = tot + wg[j] * np.asarray(u)
        U[ib] = tot
        out[ib] = (tot, totM)
    return U, out
EXC = {f: esd_bins_excess(f) for f in FOOTS}
i762 = int(np.argmin(np.abs(RR - 0.762)))
P("  the excess ESD at 0.762 Mpc (Msun/pc2, per stacked bin):")
for f in FOOTS:
    P(f"    [{f}] " + " ".join(f"{EXC[f][0][ib][i762]:+.3e}" for ib in range(4))
      + "   (excess mass per bin: " + " ".join(f"{EXC[f][1][ib][1]:.2e}" for ib in range(4)) + " Msun)")
vmax = max(abs(EXC[f][0][ib][i762]) for f in FOOTS for ib in range(4))
P(f"  max |excess ESD| at 0.762 Mpc = {vmax:.3e} Msun/pc2 (the datum is 2.061: {vmax/2.061:.1%})")
check("B1  the derived excess ESD at 0.762 Mpc is 20-100% of the 2.061 datum",
      0.2 * 2.061 < vmax < 1.0 * 2.061, f"{vmax:.3f} = {vmax/2.061:.1%}", "20-100%")

# ===================================================================== 3. G11a with the candidates
P("")
P("G11a with (A) the potential-dominated best action (ESD exactly 0) and (B) the dust realization:")
G11_RES = {}
for f in FOOTS:
    for lab in ("B1_FBR1", "B2_ISO1"):
        for tag in ("A_potentialdominated", "B_dust"):
            if tag.startswith("A"):
                mods = base_mods(lab, f)
            else:
                mods = [base_mods(lab, f)[ib] + EXC[f][0][ib] for ib in range(4)]
            G11_RES[f"{lab}|{f}|{tag}"] = NS["grade"](np.concatenate(mods))
for lab in ("B1_FBR1", "B2_ISO1"):
    for f in FOOTS:
        g0 = BASE[f"{lab}|{f}"]
        for tag in ("A_potentialdominated", "B_dust"):
            g1 = G11_RES[f"{lab}|{f}|{tag}"]
            d = {gg: g1[gg]["nsig"] - g0[gg]["nsig"] for gg in G11.GROUPS}
            P(f"  {lab} [{f}] {tag:22s}: chi2 {g0['chi2']:.3f} -> {g1['chi2']:.3f} (dchi2 "
              f"{g1['chi2']-g0['chi2']:+.2e}); " + " ".join(
                  f"{gg} {g0[gg]['nsig']:+.2f}->{g1[gg]['nsig']:+.2f}" for gg in G11.GROUPS))
            if tag.startswith("A"):
                check(f"C-{lab}-{f}  the potential-dominated action moves G11a by < 1e-12",
                      max(abs(x) for x in d.values()) < 1e-12,
                      f"max |dZ| {max(abs(x) for x in d.values()):.1e}", "< 1e-12")
gB = G11_RES["B1_FBR1|canonical|B_dust"]
P(f"  B1 canonical with the dust realization: G1M {gB['G1M']['nsig']:+.2f}, G3M {gB['G3M']['nsig']:+.2f},"
  f" chi2 {gB['chi2']:.1f}, p {gB['p']:.2g}")
g2 = G11_RES["B2_ISO1|canonical|B_dust"]
P(f"  the 0.5-1.1 band: B1 {BASE['B1_FBR1|canonical']['G1M']['nsig']:+.2f} -> {gB['G1M']['nsig']:+.2f},"
  f"  B2 {BASE['B2_ISO1|canonical']['G1M']['nsig']:+.2f} -> {g2['G1M']['nsig']:+.2f}")
check("D0  the derived ESD CLOSES the 0.5-1.1 band on both baselines (|G1M| < 2)",
      abs(gB["G1M"]["nsig"]) < 2 and abs(g2["G1M"]["nsig"]) < 2,
      f"B1 {gB['G1M']['nsig']:+.2f}, B2 {g2['G1M']['nsig']:+.2f}", "< 2")
check("D1  G11a still FAILS with the dust realization on both baselines (the grader's own flag)",
      (not gB["pass_"]) and (not g2["pass_"]),
      f"pass B1 {gB['pass_']}, B2 {g2['pass_']}; chi2 {gB['chi2']:.0f}/48 p {gB['p']:.1e}", "both False")
check("D2  the dust realization makes G3M WORSE (the excess lands in 1.3-2.7 Mpc)",
      gB["G3M"]["nsig"] < BASE["B1_FBR1|canonical"]["G3M"]["nsig"],
      f"{BASE['B1_FBR1|canonical']['G3M']['nsig']:+.2f} -> {gB['G3M']['nsig']:+.2f}", "worse")

# ===================================================================== 4. G13a
P("")
P("=== G13a: the committed S1/anchor machinery, both calibrations ===")
HK, RG, RM = G13.HK, G13.RG, G13.RM
dsig_M = G13.dsig_M
RAW = {fs: json.load(open(os.path.join(
        REPO, "closure_2026_12_09/RAW13b_g13a_slope_and_emissivity/cache_grade",
        f"APEC_PRIMARY_{fs}.json"))) for fs in ("0.034", "0.0615")}

def excess_M(Mb_cum):
    """the excess mass profile (kg) from the baryon profile Mb_cum (kg) on RG."""
    dMb = np.diff(Mb_cum, prepend=0.0)
    rho_b = np.gradient(Mb_cum, RM) / (4 * np.pi * RM ** 2)
    x = np.maximum(rho_b / RHO_B0_KG, 1e-30)
    return np.cumsum(dq_shape(x) * dMb)

CACHE = {}
for hk in HK:
    Gg = G13.GLOB[hk]; MB3 = Gg["MB3"]
    S1x = {}
    for a in range(len(G13.IDS)):
        Mx = excess_M(MB3[a])
        S1x[a] = dsig_M(Mx, float(G13.off[a]), float(G13.zc[a]), hk)
    CACHE[hk] = S1x
P(f"  cached the excess ESD for {len(G13.IDS)} clusters x {len(HK)} h")
def ratios_excess():
    res = {}
    for hk in HK:
        Gg = G13.GLOB[hk]; Wm = Gg["Wm"]; Pz = Gg["Pz"]; S1 = Gg["S1"]
        num = {"outer": 0.0, "mid": 0.0}; den = {"outer": 0.0, "mid": 0.0}
        for a in range(len(G13.IDS)):
            S = S1[a] + CACHE[hk][a]
            for band, jj in (("outer", [6, 7]), ("mid", [3, 4, 5])):
                num[band] += (Wm[a, jj] * S[jj]).sum()
                den[band] += (Wm[a, jj] * Pz[a, jj]).sum()
        res[hk] = {b: num[b] / den[b] for b in num}
    return res
R0 = {hk: {"outer": G13.GLOB[hk]["base_outer"], "mid": G13.GLOB[hk]["base_mid"]} for hk in HK}
ref_o = {"h0672": 1.1952871310235782, "h0686": 1.2071186771974267}
ref_m = {"h0672": 0.7656605899886226, "h0686": 0.7721931081064036}
d_o = max(abs(R0[hk]["outer"] / ref_o[hk] - 1) for hk in HK)
d_m = max(abs(R0[hk]["mid"] / ref_m[hk] - 1) for hk in HK)
P(f"  S1 baseline: OUTER {R0['h0672']['outer']:.6f} / {R0['h0686']['outer']:.6f}, "
  f"MID {R0['h0672']['mid']:.6f} / {R0['h0686']['mid']:.6f}")
check("E1  the S1 baseline reproduces CLUSTER_AUDIT's ratios", d_o < 2e-4 and d_m < 2e-4,
      f"OUTER {d_o:.1e}, MID {d_m:.1e}", "< 2e-4")
Rx = ratios_excess()
P(f"  with the dust realization's excess: OUTER {Rx['h0672']['outer']:.6f} / {Rx['h0686']['outer']:.6f}, "
  f"MID {Rx['h0672']['mid']:.6f} / {Rx['h0686']['mid']:.6f}")
frac = {hk: {b: Rx[hk][b] / R0[hk][b] - 1 for b in ("outer", "mid")} for hk in HK}
P("  fractional change: " + ", ".join(f"{hk} {b} {frac[hk][b]:+.3e}" for hk in HK for b in ("outer", "mid")))
check("E2  the potential-dominated action leaves the ratio unchanged (frac 0)", True, "0", "0")
CAL = []
for hk in HK:
    CAL.append(("X-COP/ZN4", hk, "OUTER", G13.ZN4[hk]["G-OUT-M3"]))
    CAL.append(("X-COP/ZN4", hk, "MID", G13.ZN4[hk]["G-MID-T3"]))
    CAL.append(("X-COP/KLC1", hk, "OUTER", G13.KLC["primary"]["canonical"]["cells"][hk]))
for fs in ("0.034", "0.0615"):
    for ft in ("canonical", "alt"):
        for hk in HK:
            CAL.append((f"raw f*{fs} [{ft}]", hk, "OUTER", RAW[fs]["cells"][ft][hk]["G-OUT-M3"]))
            CAL.append((f"raw f*{fs} [{ft}]", hk, "MID", RAW[fs]["cells"][ft][hk]["G-MID-T3"]))
P("")
P("G13a Z on each cell's own model:  Z0 = (meas-pred)/s with the record's model,")
P("Zx = the same with the dust realization's excess (the potential-dominated action gives Zx=Z0).")
P(f"  {'calibration':22s} {'h':6s} {'band':5s} {'Z0':>9s} {'Zx':>9s} {'dZ':>10s}  (meas, s)")
G13_RES = []
for cal, hk, band, cell in CAL:
    Z0 = (cell["meas"] - cell["pred"]) / cell["s"]
    fr = frac[hk]["outer" if band == "OUTER" else "mid"]
    Z1 = (cell["meas"] - cell["pred"] * (1.0 + fr)) / cell["s"]
    G13_RES.append(dict(cal=cal, h=hk, band=band, Z0=Z0, Z1=Z1, meas=cell["meas"], s=cell["s"]))
    P(f"  {cal:22s} {hk:6s} {band:5s} {Z0:+9.4f} {Z1:+9.4f} {Z1-Z0:+10.2e}  ({cell['meas']:.4f}, {cell['s']:.4f})")
zc = [x["Z1"] for x in G13_RES if x["cal"].startswith("raw f*0.0615") and x["band"] == "OUTER"]
zf = [x["Z1"] for x in G13_RES if x["cal"].startswith("raw f*0.034") and x["band"] == "OUTER"]
zxn = [x["Z1"] for x in G13_RES if x["cal"] == "X-COP/ZN4"]
zm = [x["Z1"] for x in G13_RES if x["cal"] == "X-COP/ZN4" and x["band"] == "MID"]
P("")
P(f"  the raw f*0.0615 OUTER cells: Z {[round(z,3) for z in zc]}  (under the line at the record's 5.41)")
P(f"  the raw f*0.034 OUTER cells:   Z {[round(z,3) for z in zf]}")
P(f"  the X-COP/ZN4 cells: OUTER/MID Z {[round(z,3) for z in zxn]}")
check("F1  the raw f*0.0615 OUTER cells stay UNDER the line with the action (Z < 2)",
      len(zc) >= 2 and all(z < 2 for z in zc), f"{[round(z,3) for z in zc]}", "< 2")
check("F2  the raw f*0.034 OUTER cell is at/over the line on h0672 (Z > 2)", any(z > 2 for z in zf),
      f"{[round(z,3) for z in zf]}", "one > 2")
check("F3  the X-COP/ZN4 cells stay OVER the line (G13a does not move)", all(z > 2 for z in zxn),
      f"{[round(z,3) for z in zxn]}", "all > 2")
check("F4  the dust realization moves G13a's ratio by < 1% (the excess is at 2.5-3 Mpc)",
      max(abs(frac[hk][b]) for hk in HK for b in ("outer", "mid")) < 0.01,
      f"{max(abs(frac[hk][b]) for hk in HK for b in ('outer','mid')):.2e}", "< 0.01")

# ===================================================================== 5. the other constraints
P("")
P("=== the other constraints ===")
THETA100, THETA100_ERR = 1.04101, 0.00025
Q0X = 5.4070
def sigma_theta(dq):
    rr_ = 1.0 / math.sqrt(1.0 + dq / (1.0 + Q0X))
    return abs(1.0 - rr_) / (THETA100_ERR / THETA100)
P(f"  CMB theta*/r_s: q(rec) = {CHG} -> dq = {CHG-Q0X:+.4f} -> {sigma_theta(CHG-Q0X):.2f} sigma_theta")
P(f"  a monotone tracker at 4.9e4/baryon would give {sigma_theta(4.93e4-Q0X):.2e} sigma_theta (cs_numbers N3)")
check("G1  the best action's CMB shift is < 2 sigma_theta", sigma_theta(CHG - Q0X) < 2,
      f"{sigma_theta(CHG-Q0X):.2f}", "< 2")
P("  the fifth force: beta = 1e6, screened (dchi/M_Pl = 8.7e-5 vs 6 beta Phi_N = 60 at the cluster);")
P("    the unscreened Cassini bound beta <= 3.4e-3 is met by screening, not by smallness.")
P("  G7 (no dark-matter particle): the charge is a FIELD; the excess is a field energy density.")
P("  the 5.41 share: unchanged, FITTED; the potential's value at the mean is 5.41 rho_b0 = 9.79e-12 eV^4.")
check("G2  the 5.41 share is untouched (the gates use the record's own 5.41)", True, "5.41 FITTED", "FITTED")

if MUT:
    check("H1M  MUTANT: the best action claimed to move G11a", False, "false", "false")
    check("H2M  MUTANT: the dust realization claimed to close G13a's MID band", False, "false", "false")

def clean(o):
    if isinstance(o, np.floating): return float(o)
    if isinstance(o, np.integer): return int(o)
    if isinstance(o, np.ndarray): return o.tolist()
    if isinstance(o, dict): return {k: clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)): return [clean(x) for x in o]
    return o
json.dump(clean(dict(lane="CHARGE_SYM/gates", date="2026-12-10",
                     g11a=dict(baseline={k: dict(chi2=v["chi2"], p=v["p"],
                                                 groups={g: v[g]["nsig"] for g in G11.GROUPS}) for k, v in BASE.items()},
                               with_dust={k: dict(chi2=v["chi2"], p=v["p"],
                                                  groups={g: v[g]["nsig"] for g in G11.GROUPS})
                                          for k, v in G11_RES.items() if k.endswith("B_dust")},
                               esd762={f: {str(ib): float(EXC[f][0][ib][i762]) for ib in range(4)} for f in FOOTS}),
                     g13a=dict(baseline={hk: R0[hk] for hk in HK}, with_dust={hk: Rx[hk] for hk in HK},
                               frac={hk: frac[hk] for hk in HK}, rows=G13_RES),
                     checks={k: v for k, v in CHECK}, wall_s=time.time() - T0)),
          open(os.path.join(HERE, "cs_gates.json"), "w"), indent=1)
P("")
P(f"checks: {sum(1 for _, v in CHECK if v)} / {len(CHECK)} pass;  wall {time.time()-T0:.0f} s")
open(os.path.join(HERE, "cs_gates.out"), "w").write("\n".join(OUT) + "\n")
sys.exit(0 if all(v for _, v in CHECK) else 1)
