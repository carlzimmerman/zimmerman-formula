#!/usr/bin/env python3
"""TCM1 numbers (FROZEN_CRITERIA.md sections 1, 3-5). Q3 delays (matched M-c, unmatched, MT1, MT2), Q2 slip rows,
Q4 per-cell key table, Q5 edge demand, M-b Vainshtein radii, known answers KA1-KA4.
Read-only input: closure_2026_11_21/RRG1_rearrangement_budget/rrg1_budget.json. Supply S1 = DEC1's table (transcribed).
  nice -n 19 python3 -I -B tcm1_numbers.py OUT.json [MUTATE]
Cold dark energy is a gravitating field component, never a particle. Footings never pooled. kappa = 1/2 FITTED; not theory closed."""
import os, sys, json, math, time
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"): os.environ[_v] = "1"
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
OUTF = sys.argv[1]; MODE = sys.argv[2] if len(sys.argv) > 2 else "main"
T0 = time.time(); LOG = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); LOG.append(s)
G = 6.674e-11; MS = 1.989e30; KPC = 3.0857e19; MPC = 1e3 * KPC; CL = 2.99792458e8; PC = KPC / 1e3
A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}; FOOTS = ("canonical", "alt"); ZS = (0.0, 0.3); KS = (2, 3); CELLS_LM = (9.4, 10.45, 11.5)
def glaw(gN, a0): gN = np.asarray(gN, float); return 0.5 * gN + np.sqrt(0.25 * gN * gN + a0 * gN)
def Xlaw(x): x = np.asarray(x, float); return (np.sqrt(1 + 4 * x * x) - 1) / 2
def xs_of(S): return math.sqrt(S * S + S)
RES = dict(lane="TCM1", mode=MODE, criteria_sha256=open(os.path.join(HERE, "FROZEN_SHA256.txt")).read().split()[0], KA={}, gw={}, cells={}, slip={}, MUT={})

# ---- supply (DEC1 dec1_numbers.py:27-39, transcribed)
S1 = {"canonical": {(9.4, 0.0, 2): 0.844, (9.4, 0.0, 3): 0.873, (9.4, 0.3, 2): 0.856, (9.4, 0.3, 3): 0.894,
                    (10.45, 0.0, 2): 0.967, (10.45, 0.0, 3): 0.988, (10.45, 0.3, 2): 0.982, (10.45, 0.3, 3): 1.021},
      "alt": {(9.4, 0.0, 2): 0.766, (9.4, 0.0, 3): 0.792, (9.4, 0.3, 2): 0.777, (9.4, 0.3, 3): 0.811,
              (10.45, 0.0, 2): 0.877, (10.45, 0.0, 3): 0.895, (10.45, 0.3, 2): 0.890, (10.45, 0.3, 3): 0.924}}
def Dsup(f, lM, z, k):
    a, b = S1[f][(9.4, z, k)], S1[f][(10.45, z, k)]; t = min(max((lM - 9.4) / (10.45 - 9.4), 0.0), 1.0)
    return 10 ** ((1 - t) * math.log10(a) + t * math.log10(b))
RR = json.load(open(os.path.join(REPO, "closure_2026_11_21", "RRG1_rearrangement_budget", "rrg1_budget.json")))["rows"]
LMS = [8.0, 9.0, 9.4, 10.0, 10.45, 10.7, 10.9, 11.2, 11.5]
def row(f, z, k, lM): return RR[f"{f}|z{z}|k{k}|{float(lM)}"]
def xk_of(f, z, k, lM):
    lM = min(max(lM, LMS[0]), LMS[-1]); return 10 ** float(np.interp(lM, LMS, np.log10([row(f, z, k, m)["x_k"] for m in LMS])))
def S_of(f, z, k, lM): return Dsup(f, lM, z, k) * float(Xlaw(xk_of(f, z, k, lM)))

# ---- B profile and delays. Photon: c_g^2 = 1 - B/A^2; graviton: c_T^2 = 1/(1+alpha). A^2 = exp(B/2) (ln A = -Phi_f, B = -4 Phi_f/c^2).
def B_profile(Mb, r_in, Rs, Rv, a0, S, N=40000):
    r = np.geomspace(r_in, Rv, N); gN = G * Mb / r ** 2
    gf = np.where(r > Rs, np.maximum(glaw(gN, a0) - G * Mb * (1 + S) / r ** 2, 0.0), 0.0); gB = 4 * gf / CL ** 2
    cum = np.concatenate([[0.0], np.cumsum(0.5 * (gB[1:] + gB[:-1]) * np.diff(r))]); return r, cum[-1] - cum
def lag(B, scheme):
    """(1/c_gamma - 1/c_T) per unit c-time, computed with log1p/expm1 (no cancellation)."""
    if scheme == "dec1":                       # DEC1: A = 1, c_T = 1
        return 1 / np.sqrt(1 - B) - 1
    A2 = np.exp(B / 2)
    inv_cg = np.expm1(-0.5 * np.log1p(-B / A2))            # 1/c_gamma - 1
    alpha = {"matched": B / (A2 - B), "alpha0": 0.0 * B, "alphaB": B}[scheme]
    inv_cT = np.expm1(0.5 * np.log1p(alpha))               # 1/c_T - 1
    return inv_cg - inv_cT
def gw_total(f, k, Rv_mode, scheme):
    a0 = A0[f]; tot = 0.0; parts = {}
    for nm, Mb_s, r_in in (("host_NGC4993", 1e11, 2 * KPC), ("MilkyWay", 6e10, 8 * KPC)):
        Mb = Mb_s * MS; S = S_of(f, 0.0, k, math.log10(Mb_s)); Rs = xs_of(S) * math.sqrt(G * Mb / a0)
        Rv = {"3Mpc": 3 * MPC, "1Mpc": MPC}[Rv_mode]; r, B = B_profile(Mb, r_in, Rs, Rv, a0, S); lg = lag(B, scheme)
        dt = float(np.sum(0.5 * (lg[1:] + lg[:-1]) * np.diff(r)) / CL)
        maxrel = float(np.max(np.abs(lg)))
        parts[nm] = dict(S=S, R_s_kpc=Rs / KPC, B_Rs=float(B[0]), delay_s=dt, max_abs_dc_over_c=maxrel); tot += dt
    return dict(total_s=tot, parts=parts)

# ================= known answers
for f in FOOTS:
    RES["gw"][f] = {}
    for sch in ("dec1", "matched", "alpha0", "alphaB"):
        for m in ("3Mpc", "1Mpc"):
            for k in KS: RES["gw"][f][f"{sch}|k{k}|{m}"] = gw_total(f, k, m, sch)
ka1 = {f: min(RES["gw"][f][f"dec1|k{k}|3Mpc"]["total_s"] for k in KS) for f in FOOTS}
RES["KA"]["KA1"] = dict(delay_s=ka1, pass_=bool(abs(ka1["canonical"] / 3.509e8 - 1) <= 0.01 and abs(ka1["alt"] / 3.916e8 - 1) <= 0.01))
P(f"KA1 unmatched disformal (DEC1 scheme) min_k 3 Mpc: {ka1['canonical']:.4e} / {ka1['alt']:.4e} s (DEC1 3.509e8 / 3.916e8) -> {'PASS' if RES['KA']['KA1']['pass_'] else 'FAIL'}")
c4, G4, kpc4, Ms4 = 2.998e8, 6.674e-11, 3.086e19, 1.989e30
def ka2(a0):
    tot = 0.0
    for M, rin in ((1e11 * Ms4, 2 * kpc4), (6e10 * Ms4, 8 * kpc4)):
        r = np.linspace(rin, 300 * kpc4, 6000); gb = G4 * M / r ** 2; gB = (4 / c4 ** 2) * (np.sqrt(1 + a0 / gb) - 1) * gb
        cum = np.concatenate([[0.0], np.cumsum(0.5 * (gB[1:] + gB[:-1]) * np.diff(r))]); B = cum[-1] - cum; lg = 1 / np.sqrt(1 - B) - 1
        tot += float(np.sum(0.5 * (lg[1:] + lg[:-1]) * np.diff(r)) / c4)
    return tot
k2 = {"canonical": ka2(9.36e-11), "alt": ka2(1.13e-10)}
RES["KA"]["KA2"] = dict(delay_s=k2, pass_=bool(abs(k2["canonical"] / 3.53e7 - 1) <= 0.01 and abs(k2["alt"] / 3.92e7 - 1) <= 0.01))
P(f"KA2 record GW setup: {k2['canonical']:.4e} / {k2['alt']:.4e} s (3.53e7 / 3.92e7) -> {'PASS' if RES['KA']['KA2']['pass_'] else 'FAIL'}")
# KA4 SI check: B(R_s) of the Milky Way cell, k 2, 3 Mpc, scipy quad, CODATA constants
from scipy.integrate import quad
Gs, Mss, kpcs, cs = 6.67430e-11, 1.98847e30, 3.0856776e19, 2.99792458e8
ka4 = {}
for f in FOOTS:
    a0 = A0[f]; Mb = 6e10 * Mss; S = S_of(f, 0.0, 2, math.log10(6e10)); Rs = xs_of(S) * math.sqrt(Gs * Mb / a0)
    def gfun(r): gN = Gs * Mb / r ** 2; return max(0.5 * gN + math.sqrt(0.25 * gN * gN + a0 * gN) - Gs * Mb * (1 + S) / r ** 2, 0.0)
    val = 4 / cs ** 2 * quad(gfun, Rs, 3e3 * kpcs, limit=400)[0]
    main = RES["gw"][f]["dec1|k2|3Mpc"]["parts"]["MilkyWay"]["B_Rs"]
    ka4[f] = dict(B_quad=val, B_main=main, rel=abs(val / main - 1))
RES["KA"]["KA4"] = dict(v=ka4, pass_=bool(all(v["rel"] <= 0.01 for v in ka4.values())))
P(f"KA4 SI quad B(R_s) MW k2: canonical {ka4['canonical']['B_quad']:.4e} vs {ka4['canonical']['B_main']:.4e}; alt {ka4['alt']['B_quad']:.4e} vs {ka4['alt']['B_main']:.4e} -> {'PASS' if RES['KA']['KA4']['pass_'] else 'FAIL'}")

for f in FOOTS:
    for sch in ("matched", "alpha0", "alphaB"):
        v = [RES["gw"][f][f"{sch}|k{k}|3Mpc"] for k in KS]
        P(f"[{f}] GW {sch:8s} 3 Mpc: delay k2 {v[0]['total_s']:.3e} s, k3 {v[1]['total_s']:.3e} s; max |1/c_g - 1/c_T| {max(p['max_abs_dc_over_c'] for x in v for p in x['parts'].values()):.2e}")

# ================= Q4 / Q5 per cell
for f in FOOTS:
    a0 = A0[f]
    for z in ZS:
        for k in KS:
            for lM in CELLS_LM:
                Mb = 10 ** lM * MS; rM = math.sqrt(G * Mb / a0); S = S_of(f, z, k, lM); xs = xs_of(S); xta = row(f, z, k, lM)["x_ta"]
                rhoL = Mb / (4 * math.pi * rM ** 3) * 2 / (xs * math.sqrt(1 + 4 * xs * xs)) / (MS / PC ** 3)
                x3 = 3 * MPC / rM
                r, B = B_profile(Mb, 0.5 * xs * rM, xs * rM, max(3 * MPC, 1.01 * xs * rM), a0, S, N=20000)
                Bs = float(B[0]); alpha_s = Bs / (math.exp(Bs / 2) - Bs)
                edge_fixed = (1 + S) * xta ** 2 / (xta ** 2 + 1 + S) - S
                RES["cells"][f"{f}|z{z}|k{k}|{lM}"] = dict(S=S, x_s=xs, R_s_kpc=xs * rM / KPC, rho_L_at_xs_Msun_pc3=rhoL, x_ta=xta,
                    field_mass_to_ta=float(Xlaw(xta)) - S, field_mass_to_3Mpc=float(Xlaw(x3)) - S, B_Rs=Bs, alpha_Rs=alpha_s,
                    edge_demand_fixed_mass=edge_fixed, edge_demand_selfconsistent=float(Xlaw(xta)) - S, x_3Mpc=x3)
    cs_ = [v for kk, v in RES["cells"].items() if kk.startswith(f + "|")]
    rng = lambda key: (min(c[key] for c in cs_), max(c[key] for c in cs_))
    for key in ("S", "R_s_kpc", "rho_L_at_xs_Msun_pc3", "field_mass_to_ta", "field_mass_to_3Mpc", "B_Rs", "alpha_Rs", "edge_demand_fixed_mass", "edge_demand_selfconsistent"):
        lo, hi = rng(key); P(f"[{f}] cells {key}: {lo:.4g} - {hi:.4g}")
# KA3 DEC1 C3 edge demand at its cells (log M_b 10.7 / 10.9)
ka3 = {}
for f in FOOTS:
    vals = []
    for z in ZS:
        for k in KS:
            for lM in (10.7, 10.9):
                S = S_of(f, z, k, lM); xta = row(f, z, k, lM)["x_ta"]; vals.append((1 + S) * xta ** 2 / (xta ** 2 + 1 + S) - S)
    ka3[f] = (min(vals), max(vals))
tgt = {"canonical": (0.9904, 0.9941), "alt": (0.9920, 0.9951)}
RES["KA"]["KA3"] = dict(range=ka3, pass_=bool(all(abs(ka3[f][i] - tgt[f][i]) <= 1e-4 for f in FOOTS for i in (0, 1))))
P(f"KA3 DEC1 C3 edge demand: canonical {ka3['canonical'][0]:.4f}-{ka3['canonical'][1]:.4f}, alt {ka3['alt'][0]:.4f}-{ka3['alt'][1]:.4f} -> {'PASS' if RES['KA']['KA3']['pass_'] else 'FAIL'}")

# ================= Q2 slip rows (lensing mass vs dynamical mass, units M_b) at 0.1, 0.3, 1, 3 Mpc
RADII = (0.1, 0.3, 1.0, 3.0)
def masses(f, z, k, lM, Rmpc, model):
    a0 = A0[f]; Mb = 10 ** lM * MS; rM = math.sqrt(G * Mb / a0); S = S_of(f, z, k, lM); x = Rmpc * MPC / rM; XL = float(Xlaw(x))
    fp = max(XL - S, 0.0) if x > xs_of(S) else 0.0; ch = min(XL, S)
    if model == "Mc":     return 1 + ch + fp, 1 + ch + fp             # TeVeS pair: lensing = dynamics = law
    if model == "MT3":    return 1 + ch + fp, 1 + ch + 2 * fp         # A = 1: dynamics sees 2 Phi_f
    if model == "Mb_vDVZ": return 1 + ch + 0.75 * fp, 1 + ch + fp     # field part on the massive mode, linear (dynamics tuned to law)
    if model == "Ma1":    return 1 + ch, None                          # lensing = charge only (conformal numbers)
for model in ("Mc", "MT3", "Mb_vDVZ"):
    for f in FOOTS:
        worst = 0.0; rows = {}
        for z in ZS:
            for k in KS:
                for lM in CELLS_LM:
                    for Rm in RADII:
                        Ml, Md = masses(f, z, k, lM, Rm, model); d = math.log10(Ml / Md); rows[f"z{z}|k{k}|{lM}|{Rm}"] = d; worst = max(worst, abs(d))
        RES["slip"][f"{model}|{f}"] = dict(worst_abs_dex=worst, status="PASS" if worst <= 0.05 else "FAIL", rows=rows)
        P(f"[{f}] slip {model}: worst |log10(M_lens/M_dyn)| {worst:.3f} dex -> {'PASS' if worst <= 0.05 else 'FAIL'}")

# ================= M-b Vainshtein radius, m_g = H0/c, H0 = 70
H0 = 70e3 / MPC
for f in FOOTS:
    rv = []
    for kk, c in RES["cells"].items():
        if not kk.startswith(f + "|"): continue
        lM = float(kk.split("|")[-1]); Mb = 10 ** lM * MS
        rv.append(dict(cell=kk, r_V_Mpc_charge=(2 * G * Mb * (1 + c["S"]) / H0 ** 2) ** (1 / 3) / MPC,
                       r_V_Mpc_fieldpart=(2 * G * Mb * max(c["field_mass_to_3Mpc"], 1e-30) / H0 ** 2) ** (1 / 3) / MPC))
    RES.setdefault("vainshtein", {})[f] = rv
    P(f"[{f}] M-b Vainshtein r_V (m_g = H0): source M_b(1+S) {min(v['r_V_Mpc_charge'] for v in rv):.2f}-{max(v['r_V_Mpc_charge'] for v in rv):.2f} Mpc; "
      f"source field part to 3 Mpc {min(v['r_V_Mpc_fieldpart'] for v in rv):.2f}-{max(v['r_V_Mpc_fieldpart'] for v in rv):.2f} Mpc")

# ================= MUTATE (separate output)
if MODE == "MUTATE":
    for f in FOOTS:
        mt1 = min(RES["gw"][f][f"alpha0|k{k}|3Mpc"]["total_s"] for k in KS); mt2 = min(RES["gw"][f][f"alphaB|k{k}|3Mpc"]["total_s"] for k in KS)
        m0 = max(abs(RES["gw"][f][f"matched|k{k}|3Mpc"]["total_s"]) for k in KS)
        RES["MUT"][f] = dict(MT1_delay_s=mt1, MT1_bites=bool(mt1 > 10), MT2_delay_s=mt2, MT2_bites=bool(mt2 > 10), matched_delay_s=m0,
                            MT3_slip=RES["slip"][f"MT3|{f}"]["status"], MT3_bites=bool(RES["slip"][f"MT3|{f}"]["status"] == "FAIL"))
        P(f"[{f}] MUTATE: MT1 alpha=0 delay {mt1:.3e} s ({'BITES' if mt1 > 10 else 'NO BITE'}); MT2 alpha=B delay {mt2:.3e} s ({'BITES' if mt2 > 10 else 'NO BITE'}); "
          f"MT3 A=1 slip {RES['MUT'][f]['MT3_slip']} ({'BITES' if RES['MUT'][f]['MT3_bites'] else 'NO BITE'}); matched {m0:.2e} s")
RES["seconds"] = round(time.time() - T0, 1); RES["log"] = LOG
P(f"done [{RES['seconds']} s]")
json.dump(RES, open(OUTF, "w"), indent=1, default=float)
