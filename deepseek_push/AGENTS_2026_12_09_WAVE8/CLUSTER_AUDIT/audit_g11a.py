#!/usr/bin/env python3
"""CLUSTER_AUDIT / G11a -- can the cluster charge share exceed the cosmic 5.41 per baryon
without violating G14's CMB bound?  If it can, what profile and what CMB cost?

Reads only committed files.  No network.  Footings never pooled.  kappa = 1/2 and 5.41 FITTED.
Adopts nothing; changes no gate word.

WHAT IS COMPUTED
----------------
1. The bin-1 budget, from the committed B21 Fig-3 data and the record's own rule-6 layout:
   the charge enclosed at 0.561 / 0.762 / 1.036 Mpc the data require, in units of the region's
   charge budget X Mb, and in units of charge per region baryon (5.41 is the cosmic share).
2. The homogeneous CMB cost: the record's own z = 1100 background (K1_CMB: rho_d/rho_b = 5.407,
   rho_d/rho_tot = 0.633, H_1100) is rescaled to the bin-1 share.  The shift in H(1100), in z_eq
   and in the sound horizon is compared with the record's own acoustic-scale measurement
   (CSA1: 100 theta* = 1.04101 +- 0.00025) and with the record's own two CMB fits of the share
   (B6P X = 5.2137 H0-free, B5c X = 5.4096 tied).
3. The local (1-halo) branch: what a compensated late-time excess would require (the deficit
   volume), and what the record says about it -- G14's pass is the linear content, and the
   1-halo redistribution is explicitly NOT EVALUATED (OWNER_DECISION 2026-11-09, line 28).

Exit 0 if every check PASSes, 1 otherwise.  Writes numbers_g11a.json and audit_g11a.out.
"""
import os, sys, json, math, re, hashlib, time
import numpy as np
sys.dont_write_bytecode = True

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = HERE
while not os.path.isdir(os.path.join(REPO, "rebuild_2026_10_22")):
    REPO = os.path.dirname(REPO); assert REPO != "/"
OUT = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); OUT.append(s)
def sha(p): return hashlib.sha256(open(p, "rb").read()).hexdigest()
CHECK = []
def check(name, ok, val, thr):
    CHECK.append((name, bool(ok))); P(f"{name} {'PASS' if ok else 'FAIL'}   {val}    [{thr}]")
T0 = time.time()

P(f"CLUSTER_AUDIT / G11a   {time.strftime('%Y-%m-%d %H:%M')}")
P("kappa = 1/2 and 5.41 FITTED.  Footings never pooled.  No network.  Adopts nothing; changes no gate word.")

MSUN, MPC, G = 1.98847e30, 3.0857e22, 6.6743e-11
B21 = os.path.join(REPO, "real_research/data/lensing_rar/brouwer2021_rar")
G11 = json.load(open(os.path.join(REPO, "deepseek_push/AGENTS_2026_12_09_WAVE7/G11A_FIRST/numbers.json")))
K1 = json.load(open(os.path.join(REPO, "deepseek_push/AGENTS_2026_12_09_WAVE2/K1_CMB/numbers.json")))
SA = open(os.path.join(REPO, "closure_2026_11_19/CSA1_cmb_stronghold_symmetric_audit/RESULT.md")).read()
OWNER = open(os.path.join(REPO, "closure_2026_11_09/OWNER_DECISION_2026-11-09_FINAL_FORM_B.md")).read()
P(f"inputs: G11A_FIRST/numbers.json sha256 {sha(os.path.join(REPO,'deepseek_push/AGENTS_2026_12_09_WAVE7/G11A_FIRST/numbers.json'))[:16]}, "
  f"K1_CMB/numbers.json sha256 {sha(os.path.join(REPO,'deepseek_push/AGENTS_2026_12_09_WAVE2/K1_CMB/numbers.json'))[:16]}, "
  f"CSA1/RESULT.md sha256 {sha(os.path.join(REPO,'closure_2026_11_19/CSA1_cmb_stronghold_symmetric_audit/RESULT.md'))[:16]}")

RES = dict(lane="CLUSTER_AUDIT / G11a", date="2026-12-09", constants=dict(share=5.41, kappa="1/2 FITTED"))

# ===================================================================== 1. the committed data
ESD, ERR, RAD = [], [], None
for b in range(4):
    f = os.path.join(B21, f"Fig-3_Lensing-rotation-curves_Massbin-{b+1}.txt")
    d = np.loadtxt(f)
    RAD = d[:, 0]; ESD.append(d[:, 1] / d[:, 4]); ERR.append(d[:, 3] / d[:, 4])
ESD = np.array(ESD); ERR = np.array(ERR)
P(f"\n=== the B21 Fig-3 stack ({ESD.shape[0]} bins x {ESD.shape[1]} radii, bias-corrected) ===")
P("  bin 1 ESD at 0.561 / 0.762 / 1.036 Mpc: " + " / ".join(f"{ESD[0, i]:.4f}" for i in (9, 10, 11)))
d_data = max(abs(ESD[0, i] / G11["data"]["esd_Msun_pc2"][0][i] - 1) for i in (9, 10, 11))
check("A1  the committed Fig-3 file reproduces G11A_FIRST's bin-1 data (bias-corrected)",
      d_data < 1e-3, f"max rel dev {d_data:.2e}", "< 1e-3")

# ===================================================================== 2. the bin-1 budget
BUD = G11["budget"]; QT = G11["q_table"]
P(f"\n=== 1. the bin-1 budget (charge = 5.41 per baryon; region = X/5.41 baryon masses) ===")
P(f"  {'R (Mpc)':>8s} {'ESD data':>9s} {'M_req (Msun)':>13s} {'X Mb (Msun)':>12s} {'M_req/XMb':>9s} {'per-baryon':>10s}")
B = {}
for foot in ("canonical", "alt"):
    row = BUD[foot][0]; X = QT[foot][0]["X"]; Mb = row["Mb"]
    B[foot] = dict(Mb=Mb, X=X, r_ta=QT[foot][0]["r_ta_Mpc"], rows={})
    for iR, R in ((9, 0.561), (10, 0.762), (11, 1.036)):
        key = f"R{round(G11['data']['radii_Mpc'][iR], 3)}"
        Mreq = ESD[0, iR] * math.pi * (G11["data"]["radii_Mpc"][iR] * 1e6) ** 2
        r = row[key]["M_req_over_XMb"]; per = r * 5.41
        B[foot]["rows"][key] = dict(R=G11["data"]["radii_Mpc"][iR], ESD=float(ESD[0, iR]), M_req=float(Mreq),
                                    M_layout=row[key]["M_layout_Msun"], r=r, per_baryon=per)
        P(f"  {foot:9s} {G11['data']['radii_Mpc'][iR]:8.4f} {ESD[0, iR]:9.3f} {Mreq:13.4e} "
          f"{row[key]['M_layout_Msun']:12.4e} {r:9.3f} {per:10.2f}")
P(f"  region r_ta (bin 1): {QT['canonical'][0]['r_ta_Mpc']:.4f} Mpc (canonical) / {QT['alt'][0]['r_ta_Mpc']:.4f} (alt)")
P(f"  the 0.762 and 1.036 Mpc demands sit OUTSIDE the region (r_ta {QT['canonical'][0]['r_ta_Mpc']:.3f} < 0.762)")
r762 = B["canonical"]["rows"]["R0.762"]["r"]
check("A2  bin 1 at 0.762 Mpc needs 3.4-3.8x the region's charge budget",
      3.4 <= r762 <= 3.8, f"M_req/(X Mb) = {r762:.3f}", "3.4-3.8")
check("A3  the bin-1 demand at 0.762 Mpc is outside the turnaround sphere (r_ta < 0.762 Mpc)",
      QT["canonical"][0]["r_ta_Mpc"] < 0.762, f"r_ta {QT['canonical'][0]['r_ta_Mpc']:.4f} Mpc", "< 0.762")
per762 = B["canonical"]["rows"]["R0.762"]["per_baryon"]
P(f"  charge per region baryon: {B['canonical']['rows']['R0.561']['per_baryon']:.2f} / {per762:.2f} / "
  f"{B['canonical']['rows']['R1.036']['per_baryon']:.2f} at 0.561 / 0.762 / 1.036 Mpc, against the cosmic 5.41")
RES["A_budget"] = B

# ===================================================================== 3. the homogeneous CMB cost
bg = K1["background_1100"]
rho_b, rho_d, frac, H0z = bg["rho_b"], bg["rho_d"], bg["rho_d_over_rho_total"], bg["H_1100"]
rho_tot = rho_d / frac; rho_r = rho_tot - rho_d - rho_b
q_now = rho_d / rho_b
P(f"\n=== 2. the homogeneous CMB cost (the record's own z = 1100 background, K1_CMB) ===")
P(f"  rho_b {rho_b:.4e}, rho_d {rho_d:.4e}, rho_d/rho_b {q_now:.4f}, rho_d/rho_tot {frac:.4f}, rho_r {rho_r:.4e} kg/m^3")
P(f"  H(1100) {H0z:.4e} s^-1; rho_tot {rho_tot:.4e} kg/m^3")
CMB = {}
for tag, q in (("bin1_0.762", per762), ("bin1_1.036", B["canonical"]["rows"]["R1.036"]["per_baryon"]),
               ("x2_global", 2 * 5.41), ("x3.77_global", 20.45)):
    rd = q * rho_b; rt = rd + rho_b + rho_r
    Hr = math.sqrt(rt / rho_tot)
    zeq = (rd + rho_b) / (rho_d + rho_b)
    rs = 1 / math.sqrt(zeq)
    CMB[tag] = dict(q=float(q), rho_d=float(rd), rho_tot=float(rt), H_ratio=float(Hr),
                    zeq_ratio=float(zeq), rs_ratio=float(rs), rs_shift=float(1 - rs),
                    frac_new=float(rd / rt))
    P(f"  q = {q:6.2f}: rho_d {rd:.3e}, rho_tot {rt:.3e}, H(1100) x{Hr:.3f}, z_eq x{zeq:.2f}, "
      f"r_s x{rs:.3f} (shift {1-rs:.1%}), rho_d/rho_tot {rd/rt:.3f}")
RES["B_cmb_global"] = CMB
# the record's own acoustic scale and its own two fits of the share
mth = re.search(r"100 theta\* = ([0-9.]+) \+-\s*([0-9.]+)", SA)
TH, THE = float(mth.group(1)), float(mth.group(2))
def rowval(prefix):
    for ln in SA.splitlines():
        if ln.strip().startswith(prefix):
            c = [x.strip() for x in ln.split("|")]
            return float(c[3]), float(c[6])
    raise KeyError(prefix)
chiB6, XB6 = rowval("| B6P (form B)")
chiB5, XB5 = rowval("| B5c (tied, canonical)")
P(f"  the record's own CMB fit: B6P (H0 free) chi2 {chiB6:.4f}, X {XB6:.4f}; B5c (tied) chi2 {chiB5:.4f}, X {XB5:.4f} "
  f"(dchi2 {chiB5-chiB6:+.2f})")
P(f"  the record's acoustic scale: 100 theta* = {TH} +- {THE} ({THE/TH:.2%})")
sh = CMB["bin1_0.762"]["rs_shift"]; sh2 = CMB["x3.77_global"]["rs_shift"]
P(f"  the bin-1 share ({per762:.2f}/baryon) shifts r_s by {sh:.1%}; the record's theta* is measured to {THE/TH:.2%}: "
  f"{sh/(THE/TH):.0f}x its 1-sigma")
spread = XB5 - XB6
P(f"  the share itself: the record's two fits differ by {spread:.4f} in X ({spread/XB5:.1%}); the bin-1 need "
  f"{per762:.2f} is {(per762-XB5)/spread:.0f}x that spread above the tied fit")
check("B1  a homogeneous raise to the bin-1 share shifts r_s far beyond the measured theta* error",
      sh / (THE / TH) > 100, f"r_s shift {sh:.1%} = {sh/(THE/TH):.0f} sigma_theta", "> 100 sigma")
check("B2  the record's own two CMB fits pin X to a few per cent (5.2137 / 5.4096)",
      spread / XB5 < 0.05, f"spread {spread:.4f} ({spread/XB5:.1%})", "< 5 %")
RES["B_cmb_record"] = dict(theta=TH, theta_err=THE, B6P=dict(X=XB6, chi2=chiB6), B5c=dict(X=XB5, chi2=chiB5),
                           spread=float(spread), sigma_theta=float(sh / (THE / TH)))

# ===================================================================== 4. the local (1-halo) branch
P(f"\n=== 3. the local (1-halo) branch ===")
b1 = B["canonical"]; Q = b1["X"] * b1["Mb"]; Mreq = b1["rows"]["R0.762"]["M_req"]
dQ = Mreq - Q
dMb = dQ / 5.41
region_b = b1["X"] / 5.41 * b1["Mb"]
ratio_comp = dMb / region_b
# cosmic mean baryon density from the record's own numbers (Omega_b 0.049221178314504836, h 0.674)
Ob, h = bg["Omega_b"], 0.674
rhoc = 1.878e-26 * h * h; rho_b0 = Ob * rhoc
rho_b0_Msun_Mpc3 = rho_b0 / (MSUN / MPC**3)
R_comp = (3 * (dMb / rho_b0_Msun_Mpc3) / (4 * math.pi)) ** (1 / 3)
P(f"  region charge X Mb = {Q:.4e} Msun; the 0.762 Mpc data require {Mreq:.4e} Msun; excess dQ = {dQ:.4e} Msun")
P(f"  that excess is {dMb:.3e} Msun of baryons at 5.41 = {ratio_comp:.2f}x the region's baryon content "
  f"({region_b:.3e} Msun)")
P(f"  a total deficit at the cosmic mean baryon density ({rho_b0_Msun_Mpc3:.3e} Msun/Mpc^3, Omega_b {Ob:.4f}, h {h}) "
  f"needs {dMb/rho_b0_Msun_Mpc3:.1f} Mpc^3, i.e. a sphere of R {R_comp:.2f} Mpc (r_ta {b1['r_ta']:.2f})")
P(f"  the profile the data ask for (charge per region baryon): "
  + " / ".join(f"{b1['rows'][k]['per_baryon']:.2f} at {b1['rows'][k]['R']:.2f}" for k in ("R0.561", "R0.762", "R1.036")))
# the record on the 1-halo redistribution
m1h = re.search(r"1-halo redistribution is NOT EVALUATED", OWNER)
P(f"  OWNER_DECISION 2026-11-09 line 28: 'the 1-halo redistribution is NOT EVALUATED' -- found {bool(m1h)}")
P(f"  CLOSURE_SHEET G14: 'by construction (5.41 fitted to the CMB); likelihood 3732.7558 vs LCDM 3732.7550'")
check("C1  the record's CMB pass does not cover the 1-halo redistribution (explicit NOT EVALUATED)",
      bool(m1h), "OWNER_DECISION line 28", "present")
# the point ceiling: it closes 0.5-1.1 but breaks the inner groups (the lane's own numbers)
g1m = G11["grades"]["B1_FBR1"]["canonical"]["point"]["groups"]["G1M"]
g100 = G11["grades"]["B1_FBR1"]["canonical"]["point"]["groups"]["G100"]
P(f"  the point-charge ceiling (all of X Mb at r = 0): G1M {g1m['logA']:+.3f} ({g1m['nsig']:+.2f} sigma) but "
  f"G100 {g100['logA']:+.3f} ({g100['nsig']:+.1f} sigma), chi2 "
  f"{G11['grades']['B1_FBR1']['canonical']['point']['chi2']:.0f}/48")
RES["C_local"] = dict(Q=float(Q), Mreq=float(Mreq), dQ=float(dQ), dMb=float(dMb), region_b=float(region_b),
                      ratio_comp=float(ratio_comp), rho_b0=float(rho_b0_Msun_Mpc3), R_comp=float(R_comp),
                      point_G1M=dict(logA=g1m["logA"], nsig=g1m["nsig"]), point_G100=dict(logA=g100["logA"], nsig=g100["nsig"]),
                      point_chi2=G11["grades"]["B1_FBR1"]["canonical"]["point"]["chi2"])
check("C2  the profile that would close 0.5-1.1 (the point ceiling) is excluded by the inner groups",
      g100["nsig"] < -10, f"G100 {g100['logA']:+.3f} ({g100['nsig']:+.1f} sigma)", "< -10 sigma")

# ===================================================================== 5. the row's independent failures
P(f"\n=== 4. the row's other failures (the lane's own committed numbers) ===")
for f in ("canonical", "alt"):
    g = G11["grades"]["B1_FBR1"][f]["law+2h"]
    P(f"  B1 [{f}] P1+2h: chi2 {g['chi2']:.2f}/48, G1M {g['groups']['G1M']['logA']:+.3f} ({g['groups']['G1M']['nsig']:+.2f}), "
      f"G3M {g['groups']['G3M']['logA']:+.3f} ({g['groups']['G3M']['nsig']:+.2f})")
g = G11["grades"]["B1_FBR1"]["canonical"]["law+2h"]
check("D1  the row still fails independently of 0.5-1.1 (chi2 and the 1.3-2.7 band)",
      g["chi2"] > 73.68 and abs(g["groups"]["G3M"]["nsig"]) > 2,
      f"chi2 {g['chi2']:.1f} vs pass 73.68; G3M {g['groups']['G3M']['nsig']:+.2f} sigma", "both")

RES["checks"] = {k: v for k, v in CHECK}
RES["wall_s"] = time.time() - T0
RES["verdict"] = dict(
    homogeneous="excluded: the bin-1 share shifts r_s by " + f"{sh:.1%}" + f" ({sh/(THE/TH):.0f} sigma_theta); X is pinned at the few-% level by the record's own CMB fits",
    local="formally not covered by G14 (1-halo NOT EVALUATED) but not permitted: form B's charge is locked to the baryon current (q constant), a spatially varying share is the free charge G0b FAILS to derive; a compensated excess needs " + f"{ratio_comp:.2f}x the region's baryons (deficit sphere R {R_comp:.2f} Mpc at the cosmic mean)",
    profile="charge per region baryon " + f"{B['canonical']['rows']['R0.561']['per_baryon']:.2f} / {per762:.2f} / {B['canonical']['rows']['R1.036']['per_baryon']:.2f}" + " at 0.561/0.762/1.036 Mpc (a shell outside r_ta), with the inner 0.08-0.45 shape unchanged",
    g11a="FAILS (no gate word changed)")
json.dump(RES, open(os.path.join(HERE, "numbers_g11a.json"), "w"), indent=1, default=float)
open(os.path.join(HERE, "audit_g11a.out"), "w").write("\n".join(OUT) + "\n")
P(f"\nnumbers_g11a.json written; wall {time.time()-T0:.0f} s")
sys.exit(0 if all(v for _, v in CHECK) else 1)
