#!/usr/bin/env python3
"""SPS3 probe (b): DES Y1 redMaPPer Delta Sigma (McClintock et al. 2019, arXiv 1805.00039; 12 stacks lambda >= 20, digitised by SPL1) out to 25 Mpc,
against Newton (miscentred NFW + 2-halo) and the same + SPS1's outskirts extra mass (FROZEN_CRITERIA.md section 2b). M200m fitted per stack and per model.
    python3 -B sps3_dy.py [--zero-extra]  -> sps3_dy.out/.json or sps3_dy_zero_extra.out/.json
Boost table and miscentring from SPL1's frozen inputs (read, not run); 2-halo projection SPL1's ds_lin (imported read-only). Information only; footings never pooled. kappa = 1/2, 5.41 and L* FITTED."""
import os, sys, math, json, time
sys.dont_write_bytecode = True
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[v] = "1"
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); SPL = os.path.join(HERE, "../../closure_2026_11_19/SPL1_outer_shape_high_sn_stacks")
import sps3_lib as L
sys.path.insert(1, SPL); from spl1_lin import ds_lin; sys.path.remove(SPL)
from colossus.cosmology import cosmology; cosmology.setCurrent(L.cosmo)          # spl1_lin sets planck18; SPS3's cosmology is put back
from colossus.halo import concentration, profile_nfw
from colossus.lss import bias as cbias
ZERO = "--zero-extra" in sys.argv; TAG = "_zero_extra" if ZERO else ""; OUT, BAD, T0 = [], [], time.time()
def P(s=""): print(s, flush=True); OUT.append(str(s))
def check(n, ok, m):
    P(f"{'PASS' if ok else 'FAIL'} {n}: {m}")
    if not ok: BAD.append(n)
_trap = getattr(np, "trapezoid", None) or np.trapz
EXT = json.load(open(os.path.join(SPL, "spl1_extracted.json")))["DY"]; HC = 0.70
DYb = {"[20,30)": ((0.34, 0.44), (0.05, 0.89), (0.13, 0.38)), "[30,45)": ((0.37, 0.50), (0.14, 0.44), (0.13, 0.44)),
       "[45,60)": ((0.27, 0.80), (0.05, 1.72), (0.09, 0.85)), "[60,inf)": ((0.23, 1.37), (0.21, 0.51), (0.03, 35.94))}
DYlam = {"[20,30)": 24, "[30,45)": 36, "[45,60)": 51, "[60,inf)": 75}
ST = [dict(key=f"z{zr}|lam{lr}", z=z, boost=DYb[lr][iz], tau=0.17 * (DYlam[lr] / 100) ** 0.2 / HC) for iz, (zr, z) in enumerate([("[0.2,0.35)", 0.275), ("[0.35,0.5)", 0.425), ("[0.5,0.65)", 0.575)]) for lr in DYb]
def data(s, boost=True):
    e = EXT[s["key"]]; R, d, er = np.array(e["R"]), np.array(e["y"]), np.array(e["err"])
    if boost:
        B0, Rs = s["boost"]; x = R / Rs; q = np.sqrt(np.abs(x * x - 1)) + 1e-30
        Fx = np.where(x > 1, np.arctan(q) / q, np.arctanh(np.minimum(q, 1 - 1e-12)) / q); Bf = 1 + B0 * (1 - Fx) / (x * x - 1); d, er = d * Bf, er * Bf
    return R, d, er
RG = np.geomspace(0.01, 40.0, 150)                                                   # physical Mpc
def cum_ds(R, Sig):
    c = np.r_[0.5 * Sig[0] * R[0] ** 2, 0.5 * Sig[0] * R[0] ** 2 + np.cumsum(0.5 * (Sig[1:] * R[1:] + Sig[:-1] * R[:-1]) * np.diff(R))]; return 2 * c / R ** 2 - Sig
TH = np.linspace(0, math.pi, 49)
def mis_sigma(Sig, tau):
    """offset population, Gamma(k = 2, scale tau) offsets"""
    u = np.linspace(0.005, 8, 120) * tau; p = u / tau ** 2 * np.exp(-u / tau); p /= _trap(p, u)
    rr = np.sqrt(RG[:, None, None] ** 2 + u[None, :, None] ** 2 + 2 * RG[:, None, None] * u[None, :, None] * np.cos(TH)[None, None, :])
    So = np.exp(np.interp(np.log(np.maximum(rr, RG[0])), np.log(RG), np.log(np.maximum(Sig, 1e-30)))).mean(2); return _trap(So * p[None], u, axis=1)
def phantom(M, z, foot):
    """Sigma and Delta Sigma (Msun / pc^2) of SPS1's extra mass round a host of M200m = M (Msun) at z, headline choices"""
    Mh = M * L.h; c = float(concentration.concentration(Mh, "200m", z, model="diemer19")); r200 = (3 * M / (4 * math.pi * 200 * L.RHO0)) ** (1 / 3) / (1 + z)
    rsp = float(L.r_sp(np.array([M]), z, "more15")[0][0]); r, dM = L.extra_profile(M, c, r200, rsp, foot, L.HEAD["w"], L.HEAD["rout"], z, zero=ZERO)
    dd = np.diff(dM); rm = 0.5 * (r[1:] + r[:-1]); X = np.clip(RG[:, None] / rm[None], 0, 1)
    Mcyl = ((1 - np.sqrt(1 - X ** 2)) * dd[None]).sum(1)                              # mass of each thin shell inside the cylinder of radius R
    Sig = np.gradient(Mcyl, RG) / (2 * math.pi * RG) / 1e12; DS = Mcyl / (math.pi * RG ** 2) / 1e12 - Sig; return Sig, DS
_C = {}
def model(s, M, foot, mis=True):
    k = (s["key"], round(math.log10(M), 4), foot, mis)
    if k in _C: return _C[k]
    z = s["z"]; Mh = M * L.h; c = float(concentration.concentration(Mh, "200m", z, model="diemer19")); pr = profile_nfw.NFWProfile(M=Mh, c=c, z=z, mdef="200m"); Rk = RG * 1e3 * L.h
    Sn, Dn = pr.surfaceDensity(Rk) * L.h * 1e-6, pr.deltaSigma(Rk) * L.h * 1e-6
    if foot == "newton": Sp, Dp = 0 * RG, 0 * RG
    else: Sp, Dp = phantom(M, z, foot)
    Sc, Dc = Sn + Sp, Dn + Dp
    if mis: f = 0.25; Sm = mis_sigma(Sc, s["tau"]); Dc = Dc + f * (cum_ds(RG, Sm) - cum_ds(RG, Sc))
    b = float(cbias.haloBias(Mh, z, "200m", model="tinker10")); out = Dc + b * ds_lin(RG, z); _C[k] = out; return out
LGM = np.arange(13.0, 15.601, 0.02)
def best(s, foot, infl=1.3, rmax=99, boost=True, mis=True):
    R, d, er = data(s, boost); m = (R >= 0.2) & (R <= rmax); sg = er * infl; ch = [float((((d - np.interp(np.log(R), np.log(RG), model(s, 10 ** q, foot, mis))) / sg)[m] ** 2).sum()) for q in LGM]
    i = int(np.argmin(ch)); return ch[i], float(LGM[i]), int(m.sum())
if __name__ == "__main__":
    P(f"SPS3 DES Y1{TAG}: 12 redMaPPer stacks (lambda >= 20), Delta Sigma 0.2 to 25 Mpc, M200m fitted per stack and model. Information only; footings never pooled; kappa = 1/2, 5.41 and L* FITTED")
    r, dM = L.extra_profile(1e15, 1e6, 2.0, 2.0, "canonical", w=1e-6, rout=2.0, a0=1.2e-10); check("K3", abs((dM[-1] + 1e15) / 1e15 - 4.2445) < 0.01, f"SPS1 table, 1e15 Msun at r_sp 2 Mpc: lensing mass inside 2 r_sp / host {(dM[-1] + 1e15) / 1e15:.3f} (SPS1 4.2)")
    ROB = dict(head={}, infl15=dict(infl=1.5), r5=dict(rmax=5.0), noboost=dict(boost=False), nomis=dict(mis=False)); RES = {}
    for kind, kw in ROB.items():
        N = [best(s, "newton", **kw) for s in ST]
        for foot in L.A0:
            S = [best(s, foot, **kw) for s in ST]; D = sum(a[0] - b[0] for a, b in zip(S, N)); RES[f"{kind}|{foot}"] = dict(D=D, newton=sum(b[0] for b in N), sps=sum(a[0] for a in S), npts=sum(b[2] for b in N), lgM_newton=[b[1] for b in N], lgM_sps=[a[1] for a in S])
            P(f"[{foot}] {kind}: D = {D:+.1f} (Newton chi2 {RES[f'{kind}|{foot}']['newton']:.1f}, SPS {RES[f'{kind}|{foot}']['sps']:.1f}, {RES[f'{kind}|{foot}']['npts']} points); fitted lg M200m Newton {np.round(RES[f'{kind}|{foot}']['lgM_newton'], 2).tolist()}, SPS {np.round(RES[f'{kind}|{foot}']['lgM_sps'], 2).tolist()}")
    for foot in L.A0:
        d = RES[f"head|{foot}"]["D"]; rob = [RES[f"{k}|{foot}"]["D"] for k in ROB if k != "head"]
        w = "EXCLUDED" if d >= 9 and min(rob) >= 9 else "STRAINED" if d >= 4 else "ALLOWED" if max(rob) < 9 else "CANNOT TELL"; RES[f"word|{foot}"] = w; P(f"[{foot}] DES Y1 word: {w} (D {d:+.1f}; robust " + ", ".join(f"{r:+.1f}" for r in rob) + ")")
    if ZERO: check("MUT_zero", all(abs(RES[f"{k}|{f}"]["D"]) < 1e-6 for k in ROB for f in L.A0), "zero extra: D = 0 everywhere")
    P(f"checks failed: {BAD}; {time.time() - T0:.0f} s")
    json.dump(RES, open(os.path.join(HERE, f"sps3_dy{TAG}.json"), "w"), indent=1); open(os.path.join(HERE, f"sps3_dy{TAG}.out"), "w").write("\n".join(OUT) + "\n"); sys.exit(1 if BAD else 0)
