#!/usr/bin/env python3
"""TSD4 analytic parts A-D (criteria TIDAL_CRITERIA.md, frozen before this script).
python3 -I tsd4_analytic.py -> tsd4_analytic.out, tsd4_analytic.json
Units kpc, km/s, Msun. kappa = 1/2 FITTED; not theory closed. Cold dark energy is a gravitating field component, never a particle."""
import json, math, os
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
G = 4.30091e-6
A0 = {"canonical": 9.3603e-11 * 3.0857e13, "alt": 1.1312e-10 * 3.0857e13}   # (km/s)^2/kpc
REV = 1.30477
OUT = []
def P(s=""): print(s); OUT.append(str(s))
def gl(gN, a0): y = gN / a0; return a0 * (0.5 * y + np.sqrt(0.25 * y * y + y))
DF4 = dict(Ms=1.5e8, Re=1.6, sig={"fiducial": (6.3, 2.5, 1.6), "KCWI_stars": (8.0, 2.3, 1.9), "GC7": (4.2, 4.4, 2.2)})
def plM(r, M, a): return M * r ** 3 / (r * r + a * a) ** 1.5
def sig_pred(Ms, Re, a0, mode="iso", rJ=np.inf):
    r12 = 4 / 3 * Re; a = r12 / REV; gN = G * plM(r12, Ms, a) / r12 ** 2
    if mode == "N": g = gN
    elif rJ >= r12: g = gl(gN, a0)
    else:
        gNJ = G * plM(rJ, Ms, a) / rJ ** 2
        g = gN + (gl(gNJ, a0) - gNJ) * rJ ** 2 / r12 ** 2
    return math.sqrt(r12 * g / 3)
def resid(s, ep, em, sp):
    R = 2 * math.log10(s / sp); e = ep if s < sp else em; return R, 2 * e / s / math.log(10)
def host_M(d, Mb, a0): return d * d * gl(G * Mb / d ** 2, a0) / G
def rJ_of(d, Mb_h, k, a0, Ms=DF4["Ms"], Re=DF4["Re"]):
    r12 = 4 / 3 * Re; a = r12 / REV; K = k * G * host_M(d, Mb_h, a0) / d ** 3
    lo, hi = -4, 3
    for _ in range(100):
        m = 0.5 * (lo + hi); r = 10 ** m
        if gl(G * plM(r, Ms, a) / r ** 2, a0) / r > K: lo = m
        else: hi = m
    return 10 ** lo
RES = {}
for foot, a0 in A0.items():
    P(f"\n================ [{foot}] a0 = {a0:.1f} (km/s)^2/kpc")
    r12 = 4 / 3 * DF4["Re"]; a = r12 / REV
    si = sig_pred(DF4["Ms"], DF4["Re"], a0); sN = sig_pred(DF4["Ms"], DF4["Re"], a0, "N")
    F = dict(sig_iso=si, sig_N=sN, base={})
    P(f"KA1: B isolated sigma {si:.2f} km/s, Newton {sN:.2f}; r_1/2 {r12:.3f} kpc, r_M(M*) {math.sqrt(G*DF4['Ms']/a0):.3f} kpc")
    for k_, v in DF4["sig"].items():
        R, s = resid(*v, si); RN, sNn = resid(*v, sN)
        need = 2 * math.log10((v[0] + 2 * v[1]) / si)   # S needed so that R+2s >= 0, approx: sigma_pred <= sigma_obs + 2 e+
        F["base"][k_] = dict(R=R, s=s, R2s=R + 2 * s, R_N=RN, S_needed=need, sig_pred_needed=v[0] + 2 * v[1])
        P(f"  {k_:11s}: R_B {R:+.3f} (s {s:.3f}, R+2s {R+2*s:+.3f}); Newton R {RN:+.3f}; B consistent at 2s needs sigma_pred <= {v[0]+2*v[1]:.1f} km/s, i.e. S <= {need:+.3f} dex")
    # A: Jacobi radius
    P("\nA. r_J / r_1/2 against d (form B host NGC 1035 = law field of its baryons)")
    A = {}
    for Mbh in (0.5e10, 1.5e10, 3e10):
        Vf = (G * Mbh * a0) ** 0.25
        for k in (2.0, 3.0, 4.0):
            row = {d: rJ_of(d, Mbh, k, a0) / r12 for d in (5, 8, 11, 15, 21.5, 30, 40)}
            need = {}
            for tgt in (1.0, 0.5, 0.25):
                lo, hi = math.log10(0.3), math.log10(300)
                for _ in range(70):
                    m = 0.5 * (lo + hi)
                    if rJ_of(10 ** m, Mbh, k, a0) / r12 > tgt: hi = m
                    else: lo = m
                need[tgt] = 10 ** hi
            A[f"Mb{Mbh:.1e}_k{k}"] = dict(Vf=Vf, rJ_over_r12=row, d_needed=need)
            P(f"  Mb {Mbh:.1e} (V_f {Vf:.0f}) k {k}: " + ", ".join(f"d{d}:{v:.2f}" for d, v in row.items())
              + f" | r_J = r12 / 0.5 / 0.25 needs d <= {need[1.0]:.1f} / {need[0.5]:.1f} / {need[0.25]:.1f} kpc")
    F["A"] = A
    # B: stellar fraction outside the cut, and the instantaneous-cut remnant
    P("\nB. instantaneous cut at r_J (RB2's gB): remnant sigma and stellar mass outside r_J (Plummer)")
    Bc = {}
    for f_ in (2.0, 1.0, 0.75, 0.5, 0.25, 0.1):
        rJ = f_ * r12; out = 1 - plM(rJ, 1, a)
        sp = sig_pred(DF4["Ms"], DF4["Re"], a0, "B", rJ)
        R, s = resid(*DF4["sig"]["fiducial"], sp)
        Bc[f_] = dict(stars_outside=out, sig=sp, R=R, R2s=R + 2 * s)
        P(f"  r_J = {f_:4.2f} r12: stars outside {out*100:5.1f} % (observed in tails 7 +- 1 %); sigma_B {sp:5.2f}; R {R:+.3f}, R+2s {R+2*s:+.3f}")
    F["B"] = Bc
    # C: impulse approximation (Spitzer distant tide, point host mass M(<b), generous) with Gnedin-Ostriker adiabatic correction
    P("\nC. impulse: one passage, Delta E(r) = (4/3) G^2 M(<b)^2 r^2 / (b^4 V^2) x A(x); stars at r_1/2; Newtonian re-virialisation of the stars' K")
    Cc = {}
    s3 = math.sqrt(3) * si
    for Mbh in (1.5e10, 3e10):
        for b in (5, 8, 12, 17):
            for V in (150, 210, 300):
                M = host_M(b, Mbh, a0); dE0 = 4 / 3 * G ** 2 * M ** 2 * r12 ** 2 / (b ** 4 * V ** 2)
                t_shock = b / V; t_dyn = r12 / si; x = t_shock / t_dyn   # omega tau, omega = sigma / r (Gnedin & Ostriker 1999 form)
                Aad = (1 + x * x) ** -1.5
                dE = dE0 * Aad; eps = dE / (0.5 * s3 ** 2)
                # after re-virialisation of a Newtonian bound body K' = K - dE (negative heat capacity); bounded below by 0
                fac = max(0.0, 1 - eps); sig_after = si * math.sqrt(fac)
                Cc[f"{Mbh:.1e}_{b}_{V}"] = dict(dE=dE, eps=eps, adiabatic=Aad, sig_after=sig_after)
        best = min((v for kk, v in Cc.items() if kk.startswith(f"{Mbh:.1e}")), key=lambda v: v["sig_after"] if v["eps"] < 1 else 1e9)
    for kk, v in Cc.items():
        P(f"  Mb_h {kk.split('_')[0]}, b {kk.split('_')[1]:>2s} kpc, V {kk.split('_')[2]}: dE/K {v['eps']:.3f} (adiabatic factor {v['adiabatic']:.3f}); revirialised sigma {v['sig_after']:.2f}")
    F["C"] = Cc
    # D: R2 (local closure): deep-regime sigma^4 = (4/81) G M a0 independent of radius; baryon loss f
    P("\nD. R2 (boost a local function of present baryons): sigma after losing a fraction f of stars; inflation by q")
    Dd = {}
    for f in (0.07, 0.3, 0.5, 0.9):
        sp = sig_pred(DF4["Ms"] * (1 - f), DF4["Re"], a0); sq = sig_pred(DF4["Ms"] * (1 - f), DF4["Re"] * 2, a0)
        R, s = resid(*DF4["sig"]["fiducial"], sp)
        Dd[f] = dict(sig=sp, sig_inflated_x2=sq, R=R, R2s=R + 2 * s)
        P(f"  lose {f*100:4.0f} % of stars: sigma {sp:5.2f} (R {R:+.3f}, R+2s {R+2*s:+.3f}); same body inflated x2: {sq:5.2f}")
    sdeep = (4 / 81 * G * DF4["Ms"] * a0) ** 0.25
    P(f"  deep-regime limit (4/81 G M a0)^(1/4) = {sdeep:.2f} km/s, radius-independent: inflation cannot lower sigma under R2")
    F["D"] = Dd; F["D_deep"] = sdeep
    RES[foot] = F
json.dump(RES, open(os.path.join(HERE, "tsd4_analytic.json"), "w"), indent=1, default=float)
open(os.path.join(HERE, "tsd4_analytic.out"), "w").write("\n".join(OUT) + "\n")
