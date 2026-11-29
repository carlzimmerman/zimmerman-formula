#!/usr/bin/env python3
"""VNT1: can the VNT24 Oort-cloud / detached-disk test see form B's screened Solar-System field?
Criteria: FROZEN_CRITERIA.md (sha256 in FROZEN_CRITERIA.sha256). Run: python3 -I vnt1.py [--mutate]"""
import json, math, sys, hashlib, os
MUT = "--mutate" in sys.argv
HERE = os.path.dirname(os.path.abspath(__file__))
c = 299792458.0; G = 6.67430e-11; Mpc = 3.0856775814913673e22; PC = Mpc / 1e6; AU = 1.495978707e11
GM = 1.32712440018e20; H0 = 67400 / Mpc; T = 4.5e9 * 3.15576e7
def a0of(Om): return 0.5 * c * math.sqrt(3 * Om * H0 ** 2 / (8 * math.pi))
A0 = {"canonical": a0of(0.6847), "alt": a0of(1.0)}
LFL = {"canonical": 21.682, "alt": 22.849}            # CQ2 L* floor, pc
Q2C6 = {"canonical": 1.86e-34, "alt": 1.58e-34}        # C6 max Q2 at L* = 24 pc, s^-2
Q2BARE_MIN = 2.183e-26                                 # C6 check C4, unscreened E0 (smallest of E0-E3)
CQ2_ANI = {"canonical": 1.717772361643225e-07, "alt": 1.2468269496610718e-07}
CQ2_G30 = {"canonical": 4.450e-05, "alt": 4.013e-05}
RGRID = [30, 50, 100, 250, 500, 1000, 2000, 5000, 1e4, 3e4, 1e5]
def law(a0, gN): return (gN + math.sqrt(gN * gN + 4 * gN * a0)) / 2
out = {"criteria_sha256": hashlib.sha256(open(os.path.join(HERE, "FROZEN_CRITERIA.md"), "rb").read()).hexdigest(),
       "mutate": MUT, "footings": {}}
checks = {}
checks["K4"] = abs(A0["canonical"] / 9.3603e-11 - 1) < 1e-4 and abs(A0["alt"] / 1.1312e-10 - 1) < 1e-4
lines = []
for f, a0 in A0.items():
    L = LFL[f] * PC; Q2B = Q2C6[f] * (24.0 / LFL[f]) ** 3
    def anc_B(r): return min(Q2BARE_MIN * r, a0) if MUT else Q2B * r
    def anc_bare(r): return min(Q2BARE_MIN * r, a0)
    def dgr_B(r): return (law(a0, GM / r ** 2) - GM / r ** 2) if MUT else GM / L ** 2   # F = 1 upper bound
    k1 = Q2B * (30e3 * AU) ** 3 / GM; checks[f"K1_{f}"] = abs(k1 / CQ2_ANI[f] - 1) <= 1e-3
    k2 = (30e3 * AU / L) ** 2; checks[f"K2_{f}"] = abs(k2 / CQ2_G30[f] - 1) <= 0.0125
    checks[f"K3_{f}"] = 1e5 * AU / L < 0.05
    rows = []
    for rA in RGRID:
        r = rA * AU; gN = GM / r ** 2
        rows.append(dict(r_AU=rA, gN=gN, anc_B=anc_B(r), anc_bare=anc_bare(r), ratio=anc_B(r) / anc_bare(r),
                         dgr_B=dgr_B(r), dgr_bare=law(a0, gN) - gN))
    S1 = max(x["ratio"] for x in rows)
    Lq = math.sqrt(2 * GM * 35 * AU)
    s2rows = {a: (2 * a - 35) * AU * anc_B((2 * a - 35) * AU) * T / Lq for a in (250, 500, 1000, 2000)}
    S2 = max(s2rows.values())
    s3rows = {rA: dgr_B(rA * AU) * rA * AU / (GM / (rA * AU)) for rA in (1e4, 3e4, 1e5)}
    S3 = max(s3rows.values())
    if S1 <= 1e-3 and S2 <= 1e-3 and S3 <= 1e-3: v = "PASS"
    elif S1 >= 0.1 or S2 >= 0.1 or S3 >= 0.1: v = "FAIL"
    else: v = "NO VERDICT"
    out["footings"][f] = dict(a0=a0, Lstar_pc=LFL[f], Q2_B=Q2B, K1=k1, K2=k2, rows=rows, S1=S1, S2=S2, S2_rows=s2rows,
                              S3=S3, S3_rows=s3rows, verdict=v)
    lines.append(f"[{f}] a0 {a0:.4e}  L* {LFL[f]} pc  Q2_B {Q2B:.3e} s^-2  hedgehog GM/L*^2 {GM / L ** 2:.3e} m/s^2")
    lines.append("   r(AU)      g_N        a_nc,B     a_nc,bare  ratio      dg_r,B     dg_r,bare")
    for x in rows:
        lines.append(f"   {x['r_AU']:<8g} {x['gN']:.3e}  {x['anc_B']:.3e}  {x['anc_bare']:.3e}  {x['ratio']:.2e}  {x['dgr_B']:.3e}  {x['dgr_bare']:.3e}")
    lines.append(f"   S1 {S1:.3e}  S2 {S2:.3e} (" + ", ".join(f"a={a}: {v_:.2e}" for a, v_ in s2rows.items()) + f")  S3 {S3:.3e}")
    lines.append(f"   VERDICT [{f}]: {v}")
out["checks"] = checks
lines.append("checks: " + ", ".join(f"{k} {'PASS' if v else 'FAIL'}" for k, v in checks.items()))
lines.append(f"criteria sha256 {out['criteria_sha256']}")
txt = "\n".join(lines); print(txt)
sfx = "_MUTATE" if MUT else ""
open(os.path.join(HERE, f"vnt1{sfx}.out"), "w").write(txt + "\n")
json.dump(out, open(os.path.join(HERE, f"vnt1{sfx}.json"), "w"), indent=1)
sys.exit(0 if all(checks.values()) else 1)
