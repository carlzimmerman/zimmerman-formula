#!/usr/bin/env python3
"""PAY1 stage S (FROZEN_CRITERIA.md section 2, reported, no label): the 175 SPARC galaxies loaded as the record's rotation-curve
lanes load them. Loader: QX8's load_sparc() (closure_2026_11_06/QX8_sparc_exact_field/qx8.py), imported read-only exactly as
closure_2026_11_14/BJ1_charge_budget_junction/bj1_sparc.py imports it. Baryon mass: PD1's / BJ1's Mb_of(), copied from bj1_sparc.py:
the largest enclosed baryon mass max_R[(Vgas|Vgas| + 0.5 Vdisk^2 + 0.7 Vbul^2) R / G], i.e. mass-to-light 0.5 for the disc and
1.4 x 0.5 = 0.7 for the bulge (as that loader does), gas as SPARC's Vgas (which already carries the 1.33 helium factor).
Variant reported: M_b = 0.5 L[3.6] + 1.33 M_HI from SPARC's table (the criteria's words read literally).
r_M = sqrt(G M_b / a0) per footing; x_last = R_last / r_M; counts beyond x_t(X_0) and x_t(X_marg) from pay1_ledger.json.
  python3 -I pay1_sparc.py -> pay1_sparc.json / .out
kappa = 1/2 FITTED; not theory closed. Adopts nothing."""
import os, sys, io, json, math, contextlib, warnings
warnings.filterwarnings("ignore")
sys.dont_write_bytecode = True
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
OUT = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); OUT.append(s)
G, MSUN, MPC = 6.6743e-11, 1.98892e30, 3.0856775814913673e22
KPC = MPC / 1e3
G_KPC = 4.3009172706e-6                                   # bj1_sparc.py's G in kpc (km/s)^2 / Msun
FOOT = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
sys.path.insert(0, os.path.join(REPO, "closure_2026_11_06", "QX8_sparc_exact_field")); a_ = sys.argv; sys.argv = [a_[0]]
with contextlib.redirect_stdout(io.StringIO()):
    import qx8 as Q8
sys.argv = a_
GALS = Q8.load_sparc()
def Mb_of(q):                                             # copied from bj1_sparc.py (PD1's M_b)
    R = q["R"]; VB2 = np.sign(q["Vgas"]) * q["Vgas"] ** 2 + 0.5 * q["Vdisk"] ** 2 + 0.7 * q["Vbul"] ** 2
    return max(float(np.max(np.clip(VB2 * R / G_KPC, 0, None))), 1e3)
L = json.load(open(os.path.join(HERE, "pay1_ledger.json")))["main"]
X0 = L["X0_roots"]; XM = L["Xmarg_roots"]
xt = lambda X: math.sqrt(X * (1 + X))
P(f"PAY1 stage S. {len(GALS)} SPARC galaxies (QX8 loader). X_0 = {X0} -> x_t {[round(xt(x), 6) for x in X0]}; X_marg = {XM} -> x_t {[round(xt(x), 6) for x in XM]}")
RES = dict(lane="PAY1", stage="S", n_galaxies=len(GALS), X0=X0, Xmarg=XM, note="kappa = 1/2 FITTED; not theory closed. Adopts nothing.", footings={})
for variant in ("PD1", "table_0.5L36_1.33MHI"):
    if variant == "PD1": Mb = np.array([Mb_of(q) for q in GALS])
    else: Mb = np.array([0.5 * q["meta"]["L36"] * 1e9 + 1.33 * q["meta"]["MHI"] * 1e9 for q in GALS])
    Rl = np.array([float(q["R"][-1]) for q in GALS])
    for ft, a0 in FOOT.items():
        rM = np.sqrt(G * Mb * MSUN / a0) / KPC; x = Rl / rM
        pc = np.percentile(x, [16, 50, 84])
        n0 = [int((x > xt(X)).sum()) for X in X0]; nm = [int((x > xt(X)).sum()) for X in XM]
        RES["footings"][f"{variant}/{ft}"] = dict(x_last_min=float(x.min()), p16=float(pc[0]), p50=float(pc[1]), p84=float(pc[2]), x_last_max=float(x.max()),
                                                 n_beyond_xt_X0=n0, n_beyond_xt_Xmarg=nm, logMb_min_med_max=[float(np.log10(Mb).min()), float(np.median(np.log10(Mb))), float(np.log10(Mb).max())])
        P(f"[{variant} / {ft}] x_last = R_last / r_M: min {x.min():.4f}, 16% {pc[0]:.4f}, 50% {pc[1]:.4f}, 84% {pc[2]:.4f}, max {x.max():.4f}; "
          f"beyond x_t(X_0): {n0} of {len(x)}; beyond x_t(X_marg): {nm} of {len(x)}")
P("kappa = 1/2 FITTED; not theory closed. Adopts nothing.")
json.dump(RES, open(os.path.join(HERE, "pay1_sparc.json"), "w"), indent=1)
open(os.path.join(HERE, "pay1_sparc.out"), "w").write("\n".join(OUT) + "\n")
