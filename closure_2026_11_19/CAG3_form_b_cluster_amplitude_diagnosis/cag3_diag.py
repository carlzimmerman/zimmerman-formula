#!/usr/bin/env python3
"""CAG3 part 1: which piece sets form B's cluster lensing level at 0.5-3 Mpc on ESH1's clusters (record's predictor, unchanged).
Per cluster (62 association clusters with a catalogue gas mass; the 41 M3-range ones flagged), central cell canonical, f* 0.034, h 0.672:
enclosed masses of the pieces (baryons, cold dark energy inside the fair-share R2, cold beyond R2), the patch charge total (1 + X) M_b,tot,
the standing-clock law's charge C_law = M_b (nu - 1) (simple mu) on the same baryons, the 59.5 M_b galaxy cap, and LCDM-cat (catalogue M500,
Diemer19 c; the model that passes HSC) as the proxy of what HSC asks. Stacked Delta Sigma fractions per piece in ESH1's anchor and outer bands.
Writes cag3_diag.json / cag3_diag.out. kappa = 1/2 and X FITTED; cold dark energy, never a particle; not theory closed."""
import os, sys, json, math, time
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); sys.dont_write_bytecode = True
import numpy as np
import cag3_lib as L
from colossus.halo import concentration, profile_nfw
T0 = time.time(); LOG = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); LOG.append(s)
E, MPC, MSUN, RM = L.E, L.MPC, L.MSUN, L.RM; X = L.NS["NAT_RRAT"]; G = L.G
FS, H = 0.034, 0.672; RR = np.array([0.5, 1.0, 1.4, 2.0, 2.5, 3.0])
cls = [c for c in E["A63"] if c["name"] not in E["NOGAS"]]
def lcdm_M3(c, r_mpc):
    M = c["M500cat"] * 1e13; h = E["cosmo"].h; cc = concentration.concentration(M * h, "500c", c["cat_z"], model="diemer19")
    pr = profile_nfw.NFWProfile(M=M * h, c=cc, z=c["cat_z"], mdef="500c"); return pr.enclosedMass(np.asarray(r_mpc) * 1e3 * h) / h
def law_charge(Mb_kg, r_m, a0):
    gN = G * Mb_kg / r_m ** 2; nu = 0.5 + np.sqrt(0.25 + a0 / np.maximum(gN, 1e-300)); return Mb_kg * (nu - 1)
ROWS = []; DS = {k: [] for k in ("b", "cin", "cout", "lcdm")}; W = []
for c in cls:
    p = L.pieces(c, FS, H); f, Mb, R2, rta = p["f"], p["Mb"], p["R2"], p["rta"]; q = p["q"]
    r = RR * q * MPC   # record frame radii for the catalogue-frame physical radii
    Mb_r = np.interp(r, RM, Mb); Mc_r = f(r); McinR2 = f(np.minimum(r, R2)); Mtot = Mb_r + Mc_r
    Ml = lcdm_M3(c, RR) * MSUN
    Claw = {ft: law_charge(Mb_r, r, L.A0[ft]) for ft in ("canonical", "alt")}
    patch = (1 + X) * p["Mbt"]; Ml3 = float(Ml[-1])
    row = dict(name=c["name"], z=c["cat_z"], M3like=c["tercile_like"] == 2, fgas_cat=c["FGAS500"], M500cat=c["M500cat"] * 1e13,
               R500=p["R500"], R2_mpc=R2 / MPC, rta_mpc=rta / MPC, M2_over_M500cat=p["M2"] / (c["M500cat"] * 1e13 * MSUN),
               Mbt_over_Mb500=p["Mbt"] / float(np.interp(p["R500"] * MPC, RM, Mb)),
               formB_over_lcdm=(Mtot / Ml).tolist(), frac_b=(Mb_r / Mtot).tolist(), frac_cin=(McinR2 / Mtot).tolist(), frac_cout=((Mc_r - McinR2) / Mtot).tolist(),
               patch_over_lcdm3=patch / Ml3, cold_layout_over_patchcold=(Mc_r / p["pp"]["Mfair"]).tolist(),
               law_over_layout={ft: (Claw[ft] / Mc_r).tolist() for ft in Claw}, law_tot_over_lcdm={ft: ((Mb_r + Claw[ft]) / Ml).tolist() for ft in Claw},
               cap595_over_lcdm=((Mb_r * 60.5) / Ml).tolist())
    ROWS.append(row)
    Rp, dsb = L.dsig_of_M(Mb); _, dsin = L.dsig_of_M(f(np.minimum(RM, R2))); _, dsall = L.dsig_of_M(Mb + f(RM))
    rr = np.array(E["dset"]("H_all63")[0])
    ip = lambda y: q * E["interp_log"](Rp, y, q * rr)
    DS["b"].append(ip(dsb)); DS["cin"].append(ip(dsin)); DS["cout"].append(ip(dsall) - ip(dsb) - ip(dsin)); DS["lcdm"].append(E["model_lcdm_cat"](c, rr, rs=False)); W.append(c["W"])
W = np.array(W); rr = np.array(E["dset"]("H_all63")[0])
st = {k: (W[:, None] * np.array(v)).sum(0) / W.sum() for k, v in DS.items()}
def band(y, lo, hi): m = (rr >= lo) & (rr <= hi); return float(y[m].mean())
P(f"CAG3 diagnosis: record's form B on ESH1's {len(cls)} clusters (41 M3-range flagged *); canonical, f* {FS}, h {H}; X native = {X:.4f}; cold dark energy, never a particle")
P("radii (catalogue-frame physical Mpc): " + " ".join(f"{x:g}" for x in RR))
P(f"{'cluster':18s} {'z':>5s} {'fgas':>5s} {'R2':>5s} {'R500':>5s} {'M2/M5c':>6s} | formB/LCDM M3D at r | f_b f_cin f_cout @1Mpc | patch/LCDM(3) | law/layout @1, 2.5 (can) | law tot/LCDM @2.5 | 59.5cap/LCDM @1")
for w in ROWS:
    P(f"{w['name']:17s}{'*' if w['M3like'] else ' '} {w['z']:5.3f} {w['fgas_cat']:5.3f} {w['R2_mpc']:5.2f} {w['R500']:5.2f} {w['M2_over_M500cat']:6.2f} | " + " ".join(f"{x:4.2f}" for x in w["formB_over_lcdm"]) +
      f" | {w['frac_b'][1]:.2f} {w['frac_cin'][1]:.2f} {w['frac_cout'][1]:.2f} | {w['patch_over_lcdm3']:5.2f} | {w['law_over_layout']['canonical'][1]:.2f} {w['law_over_layout']['canonical'][4]:.2f} | {w['law_tot_over_lcdm']['canonical'][4]:.2f} | {w['cap595_over_lcdm'][1]:.2f}")
def med(key, i=None, sub=None, ft=None):
    v = [(w[key][ft] if ft else w[key]) for w in ROWS if (sub is None or w["M3like"] == sub)]; v = [x[i] if i is not None else x for x in v]; return float(np.median(v)), float(np.percentile(v, 16)), float(np.percentile(v, 84))
SUM = {}
for sub, lab in ((None, "all 62"), (True, "41 M3-range")):
    P(f"\n== medians [16, 84] over {lab}:")
    P("  fgas_cat (catalogue MGAS500 / M500cat): %.3f [%.3f, %.3f]; cosmic native f_b = 1/(1+X) = %.3f" % (*med("fgas_cat", sub=sub), 1 / (1 + X)))
    for i, rv in enumerate(RR):
        a = med("formB_over_lcdm", i, sub); b = med("frac_b", i, sub); ci = med("frac_cin", i, sub); co = med("frac_cout", i, sub)
        lc = med("law_over_layout", i, sub, "canonical"); la = med("law_over_layout", i, sub, "alt"); lt = med("law_tot_over_lcdm", i, sub, "canonical"); cp = med("cap595_over_lcdm", i, sub)
        P(f"  r {rv:3.1f}: formB/LCDM M3D {a[0]:.2f} [{a[1]:.2f},{a[2]:.2f}] ({math.log10(a[0]):+.2f} dex); pieces b {b[0]:.2f} cold<R2 {ci[0]:.2f} cold>R2 {co[0]:.2f}; law charge / layout cold: can {lc[0]:.2f} alt {la[0]:.2f}; (b + law)/LCDM can {lt[0]:.2f}; 59.5 cap (60.5 M_b)/LCDM {cp[0]:.2f}")
        SUM[f"{lab}|{rv}"] = dict(formB_over_lcdm=a, b=b, cin=ci, cout=co, law_can=lc, law_alt=la, lawtot=lt, cap=cp)
    pt = med("patch_over_lcdm3", sub=sub); P(f"  patch total (1+X) M_b,tot / LCDM M3D(<3 Mpc): {pt[0]:.2f} [{pt[1]:.2f},{pt[2]:.2f}]; R2 {med('R2_mpc', sub=sub)[0]:.2f} Mpc, R500 {med('R500', sub=sub)[0]:.2f}, r_ta {med('rta_mpc', sub=sub)[0]:.2f}; M2/M500cat {med('M2_over_M500cat', sub=sub)[0]:.2f}; M_b,tot/M_b(R500) {med('Mbt_over_Mb500', sub=sub)[0]:.2f}")
    SUM[f"{lab}|patch"] = pt
tot = st["b"] + st["cin"] + st["cout"]
P("\n== stacked Delta Sigma (H-A radii, lensing weights, no reduced shear), fraction of form B by piece, and LCDM-cat / form B:")
for lo, hi, lab in ((0.5, 1.4, "anchor 0.5-1.4"), (1.9, 3.05, "outer 1.9-3.05")):
    fb, fi, fo = (band(st[k], lo, hi) / band(tot, lo, hi) for k in ("b", "cin", "cout")); rl = band(st["lcdm"], lo, hi) / band(tot, lo, hi)
    P(f"  {lab}: baryons {fb:.2f}, cold inside R2 {fi:.2f}, cold beyond R2 {fo:.2f}; LCDM-cat/form B {rl:.2f} ({math.log10(rl):+.3f} dex)")
    SUM[f"stack|{lab}"] = dict(b=fb, cin=fi, cout=fo, lcdm_over_formB=rl)
P(f"\nruntime {time.time() - T0:.0f} s")
json.dump(dict(rows=ROWS, summary=SUM), open(os.path.join(HERE, "cag3_diag.json"), "w"), indent=1, default=float)
open(os.path.join(HERE, "cag3_diag.out"), "w").write("\n".join(LOG) + "\n")
