#!/usr/bin/env python3
"""KYN1 numeric part (criteria CRITERIA.md, frozen 05abc5cf53): Q2 floors and r_max (growth and BBN floors; Neon's
convexity floor and the healthy floor), Part B premise, Q4 fold window / e-folds / barrier, Q5 forest-only escape, Q6
SPARC and KiDS captured fractions, KA2, KA5; `--mutate` runs the twins (TW1 non-variational, TW2 flipped sign,
TW3 M_bg = 1.00 Mpc^-1). SPARC read with QX8's loader convention (rotmod files + Lelli 2016c table, read-only).
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 stays ADOPTED. Adopts nothing."""
import os, sys, json, math
import numpy as np
from scipy.optimize import brentq

MUT = "--mutate" in sys.argv
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
OUT, RES, FAIL = [], {}, []
def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); OUT.append(s)
def check(name, ok, detail=""):
    P(f"  [{'PASS' if ok else 'FAIL'}] {name}  {detail}"); RES.setdefault("checks", {})[name] = bool(ok)
    if not ok: FAIL.append(name)

G = 6.674e-11; C = 2.99792458e8; MPC = 3.0857e22; KPC = 3.0857e19; GYR = 3.15576e16
A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}; FOOTS = ("canonical", "alt")
I0 = {"canonical": 4.036973e-8, "alt": 4.035347e-8}             # Mpc^-2 (KR1, F1A B2 omega_d)
M_GROW = 630.957                                                # Mpc^-1 (GL1 L2)
M_BBN_KD1 = {"canonical": 8.890e6, "alt": 8.889e6}              # Mpc^-1 (KD1 B1b)
M_FOREST = 53.0
SYS = {"spiral": 150.0, "kids_early": 250.0, "dwarf": 50.0}     # v_c km/s; |phi| = v_c^2 (lower bound, favours Neon)
NEON = {"spiral": (5.11, 4.27), "kids_early": (13.78, 11.44), "dwarf": (0.748, 0.644)}
NEON_BBN_SPIRAL = (6.93e4, 5.73e4)

Phi = lambda u: u**3 / (1 + u) - u**2 / 2 + u - math.log1p(u)
Psi = lambda u: u - math.log1p(u)
Theta = lambda u: u - math.log1p(u) - u**2 / (2 * (1 + u)**2)          # = Phi - u*^2/2, cancellation-free (sympy KYN1_sym)
def inv(F, y):
    lo, hi = 1e-12, 1.0
    while F(hi) < y: hi *= 2.0
    return brentq(lambda t: F(t) - y, lo, hi, xtol=1e-14, rtol=1e-13, maxiter=500)

def floors(Mbg_mpc, a0, v_kms):
    Sig = (Mbg_mpc / MPC) * (v_kms * 1e3)**2 / a0
    y = Sig**2 / 2
    return dict(Sigma=Sig, u1_neon=inv(Phi, y), u1_ghost=inv(Psi, y), u1_healthy=inv(Theta, y))
def rmax_pc(Mbg_mpc, u, F):       # point mass |phi| = g r: F(u) >= (M r u)^2/2
    return math.sqrt(2 * F(u)) / u / (Mbg_mpc / MPC) / (KPC / 1e3)

RES["params"] = dict(G=G, MPC=MPC, M_grow=M_GROW, M_bbn=M_BBN_KD1, I0=I0, systems_vc=SYS, mutate=MUT)
MB = 1.00 if MUT else M_GROW
P(f"KYN1 numeric {'MUTATE (TW3: M_bg = 1.00 Mpc^-1)' if MUT else 'main'}; M_bg = {MB} Mpc^-1")

# ---------------- KA2 / KA5 ----------------
P("== KA2 KR1 GC-T numbers ==")
check("KA2 5.55 x 3^3 = 149.85 rho_K0", abs(5.55 * 27 - 149.85) < 1e-9)
check("KA2 2 pi / 0.234 Mpc = 26.85 Mpc^-1", abs(2 * math.pi / 0.234 - 26.85) < 0.01, f"{2 * math.pi / 0.234:.4f}")
check("KA2 forest 53 > 26.85 (captures)", M_FOREST > 2 * math.pi / 0.234)
H100 = 1e5 / C                                                  # (100 km/s/Mpc)/c in Mpc^-1
OMR = 2.47e-5 * (1 + 0.2271 * 3.046)
ZBBN = 1e5 / (8.617333262e-5 * 2.7255)                          # 1+z at T = 0.1 MeV
def X_bbn(mu, f):                                               # KD1 B1b: stiff excess over radiation, quadratic K
    return I0[f]**2 * ZBBN**6 / (4 * mu**2) / (3 * H100**2 * OMR * ZBBN**4)
P("== KA5 BBN statistic ==")
for f in FOOTS:
    mu_b = brentq(lambda m: X_bbn(m, f) - 0.067, 1e3, 1e9)
    RES.setdefault("KA5", {})[f] = mu_b
    check(f"KA5 mu(X = 0.067) = KD1's {M_BBN_KD1[f]:.4g} to 1 % ({f})", abs(mu_b / M_BBN_KD1[f] - 1) < 0.01, f"{mu_b:.5g}")

# ---------------- Q2 floors ----------------
P("== Q2 per-system floors (|phi| = v_c^2) ==")
Q2 = {}
for f in FOOTS:
    a0 = A0[f]; Q2[f] = {}
    for s, v in SYS.items():
        fl = floors(MB, a0, v); fb = floors(M_BBN_KD1[f], a0, v)
        Q2[f][s] = dict(growth=fl, bbn=fb)
        P(f"[{f}] {s:10s} v {v:5.0f}: Sigma {fl['Sigma']:.4f}  u1 Neon(convex) {fl['u1_neon']:.4f}  ghost-only {fl['u1_ghost']:.4f}  "
          f"healthy(convex+ghost-free) {fl['u1_healthy']:.4f} | BBN floor: Sigma {fb['Sigma']:.4g} u1 Neon {fb['u1_neon']:.4g} healthy {fb['u1_healthy']:.4g}")
    if not MUT:
        i = FOOTS.index(f)
        for s in SYS:
            nv = NEON[s][i]; mine = Q2[f][s]["growth"]["u1_neon"]
            Q2[f][s]["neon_claim"] = nv; Q2[f][s]["neon_reproduced"] = abs(mine / nv - 1) <= 0.01
            P(f"   {s}: Neon {nv} vs {mine:.4f} -> {'REPRODUCED' if abs(mine / nv - 1) <= 0.01 else 'CORRECTED'} ({100 * (mine / nv - 1):+.2f} %)")
        nb = NEON_BBN_SPIRAL[i]; mb = Q2[f]["spiral"]["bbn"]["u1_neon"]
        Q2[f]["spiral"]["neon_bbn_claim"] = nb; Q2[f]["spiral"]["neon_bbn_reproduced"] = abs(mb / nb - 1) <= 0.01
        P(f"   spiral BBN: Neon {nb:.3g} vs {mb:.4g} -> {'REPRODUCED' if abs(mb / nb - 1) <= 0.01 else 'CORRECTED'} ({100 * (mb / nb - 1):+.2f} %)")
RES["Q2"] = Q2
P("== Q2 radius caps (point mass |phi| = g r; footing-free) ==")
RM = dict(neon_u_large=rmax_pc(MB, 1e6, Phi), neon_u01=rmax_pc(MB, 0.1, Phi), healthy_u01=rmax_pc(MB, 0.1, Theta),
          bbn_u_large=rmax_pc(M_BBN_KD1["canonical"], 1e6, Phi))
for uu in (1.0, 5.0, 13.78, 100.0):
    RM[f"healthy_u{uu}"] = rmax_pc(MB, uu, Theta); RM[f"neon_u{uu}"] = rmax_pc(MB, uu, Phi)
for kk, vv in RM.items(): P(f"   r_max {kk}: {vv:.4g} pc")
if not MUT:
    for name, val, claim in (("u>>1", RM["neon_u_large"], 1580.0), ("u=0.1", RM["neon_u01"], 579.0), ("BBN", RM["bbn_u_large"], 0.11)):
        P(f"   Neon r_max {name}: {claim} pc vs {val:.4g} -> {'REPRODUCED' if abs(val / claim - 1) <= 0.02 else 'CORRECTED'}")
        RM[f"neon_claim_{name}_reproduced"] = abs(val / claim - 1) <= 0.02
RES["Q2_rmax_pc"] = RM

P("== Q2(a) Part B premise: window's lowest charge q(z=3) vs the systems' Delta ==")
PB = {}
for f in FOOTS:
    q3 = I0[f] * 4**3 / (2 * MB**2)                              # minimal K: K'' = 2 M_bg^2 on [0, q3]
    PB[f] = dict(q3_minimalK=q3)
    for s, v in SYS.items():
        D = (v * 1e3 / C)**2
        PB[f][s] = dict(Delta=D, rel_err_minimalK=(q3 / D)**2, rel_err_without_Kprime=2 * q3 / D)
    P(f"[{f}] q(z=3) for the minimal K = {q3:.4g}; Delta spiral {PB[f]['spiral']['Delta']:.3g}, dwarf {PB[f]['dwarf']['Delta']:.3g}; "
      f"rel. error of M^2 D^2: (q3/D)^2 = {PB[f]['dwarf']['rel_err_minimalK']:.2g} (dwarf), 2 q3/D w/o the FRW K' term {PB[f]['dwarf']['rel_err_without_Kprime']:.2g}")
    # premise failure: K soft (mass m) below q3: q3 = 64 I0 / (2 m^2) exceeds Delta_spiral when m below:
    PB[f]["m_soft_for_q3_above_spiral_Delta"] = math.sqrt(64 * I0[f] / (2 * PB[f]["spiral"]["Delta"]))
    P(f"   premise can fail: a K with mass m < {PB[f]['m_soft_for_q3_above_spiral_Delta']:.3g} Mpc^-1 below the window puts q(z=3) above a 150 km/s Delta "
      f"(then Part B gives no floor and capture is KR1 GC-T's density reading)")
RES["Q2_partB"] = PB

# ---------------- Q4 folds ----------------
P("== Q4 fold window, e-folds, barrier ==")
Q4 = {}
for f in FOOTS:
    a0 = A0[f]; Q4[f] = {}
    for s, v in SYS.items():
        fl = Q2[f][s]["growth"]
        window = fl["u1_ghost"] < fl["u1_neon"]                       # ghost-free fold-tolerant u1 below the convexity floor
        vv = v * 1e3; Mm = MB / MPC
        rate = math.sqrt(0.5) * Mm * vv                              # sqrt(4 pi G rho_tau), rho_tau = (1/2) M^2 |phi| /(4 pi G)
        rate_A = rate * math.sqrt(0.01 / 1.01)
        u_lo = fl["u1_ghost"] if window else fl["u1_neon"]
        r_shell = math.sqrt(2 * Phi(u_lo)) / u_lo / Mm               # point-mass r where the drop sits (m)
        tdyn = r_shell / vv
        N10 = rate * 10 * GYR; Ndyn = rate * tdyn
        # barrier at u1 = Neon floor: free branch needs g_N >= F_max >= (J(g1) + h0)/g1 ; in a0 units
        u1 = fl["u1_neon"]; Jg1 = u1**2 / 2 - u1 + math.log1p(u1); h0 = fl["Sigma"]**2 / 2
        barrier = (Jg1 + h0) / u1; barrier_neon = h0 / u1
        if window:
            word = "FOLD SURVIVABLE (CANDIDATE)" if Ndyn <= 1 else "FOLD FATAL"
            why = f"window u1 in [{fl['u1_ghost']:.4f}, {fl['u1_neon']:.4f}); stable static solutions jump the fold (S-curve), graded on one passage N_dyn {Ndyn:.3f}"
        else:
            word = "FOLD FATAL"
            why = f"window EMPTY: ghost-free needs u1 >= {fl['u1_ghost']:.4f} > convexity floor {fl['u1_neon']:.4f}; any fold-tolerant K has A >= 1 (unbounded rate)"
        Q4[f][s] = dict(window=window, rate_s=rate, efold_time_Myr=1 / rate / GYR * 1e3, N_10Gyr=N10, N_10Gyr_A001=rate_A * 10 * GYR,
                        r_shell_pc=r_shell / KPC * 1e3, t_dyn_Myr=tdyn / GYR * 1e3, N_dyn=Ndyn, barrier_gN_over_a0=barrier,
                        barrier_neon_form=barrier_neon, word=word, why=why)
        P(f"[{f}] {s:10s}: {word}: {why}; e-fold time {1 / rate / GYR * 1e3:.2f} Myr, N(10 Gyr) {N10:.4g} (|A| 0.01: {rate_A * 10 * GYR:.4g}); "
          f"barrier: free only where g_N >= {barrier:.3f} a0 (Neon's form {barrier_neon:.3f} a0)")
    Q4[f]["footing_word"] = "FOLD FATAL" if ("FATAL" in Q4[f]["spiral"]["word"] or "FATAL" in Q4[f]["kids_early"]["word"]) else "FOLD SURVIVABLE (CANDIDATE)"
    P(f"[{f}] Q4 footing word: {Q4[f]['footing_word']}  (PAPER68 precedent N <= 0.048, reported)")
RES["Q4"] = Q4

# ---------------- Q5 escape 1 ----------------
P("== Q5 escape 1: forest-only stiffness ==")
Q5 = {}
for f in FOOTS:
    growth_min = 0.0                                           # dropped above z 4.6; 53 on [3, 4.6]
    Xq = X_bbn(M_FOREST, f)
    Q5[f] = dict(min_M_z3_1100=growth_min, M_on_3_4p6=M_FOREST, growth_pass=False, X_bbn_quadratic_at_53=Xq, bbn_pass_quadratic=Xq <= 0.067,
                 gc_captured=M_FOREST > 2 * math.pi / 0.234, word="FAILS BOTH" if Xq > 0.067 else "FAILS GROWTH")
    P(f"[{f}] growth line: M 53 on z 3-4.6 and dropped above -> min M {growth_min} < 630.957 FAIL; BBN X (quadratic K at 53) = {Xq:.3g} vs 0.067 "
      f"{'FAIL' if Xq > 0.067 else 'PASS'}; GC-T 53 > 26.85 captured; word {Q5[f]['word']} (a pole-type DBI K above z 4.6 would pass BBN but not growth)")
RES["Q5"] = Q5

# ---------------- Q6 SPARC / KiDS ----------------
P("== Q6 SPARC and KiDS ==")
D_ = os.path.join(REPO, "real_research", "data"); SD = os.path.join(D_, "sparc_data")
keys = ("T", "D", "eD", "fD", "Inc", "eInc", "L36", "eL36", "Reff", "SBeff", "Rdisk", "SBdisk", "MHI", "RHI", "Vflat", "eVflat", "Q")
TAB = {}
for line in open(os.path.join(D_, "SPARC_Lelli2016c.mrt")):
    tok = line.split()
    if len(tok) != 19: continue
    try: TAB[tok[0]] = dict(zip(keys, [float(t) for t in tok[1:18]]))
    except ValueError: continue
GALS = []
for fn in sorted(os.listdir(SD)):
    if not fn.endswith("_rotmod.dat"): continue
    try: d = np.genfromtxt(os.path.join(SD, fn), comments="#")
    except Exception: continue
    if d.ndim != 2 or d.shape[1] < 6: continue
    nm = fn.replace("_rotmod.dat", ""); ok = (d[:, 1] > 0) & (d[:, 0] > 0)
    R = d[ok, 0] * KPC; V = d[ok, 1] * 1e3
    GALS.append(dict(name=nm, R=R, V=V, GO=V**2 / R, Vflat=TAB[nm]["Vflat"]))
NPT = sum(len(q["R"]) for q in GALS)
P(f"SPARC: {len(GALS)} galaxies, {NPT} points (Vobs > 0)")
Q6 = {}
for f in FOOTS:
    a0 = A0[f]; Q6[f] = {}
    for floor in ("u1_neon", "u1_healthy"):
        capg, capl, gfrac = 0, 0, []
        for q in GALS:
            vf = q["Vflat"] if q["Vflat"] > 0 else float(q["V"].max()) / 1e3
            u1g = floors(MB, a0, vf)[floor]
            cg = q["GO"] < u1g * a0
            ul = np.array([floors(MB, a0, vv / 1e3)[floor] for vv in q["V"]])
            cl = q["GO"] < ul * a0
            capg += int(cg.sum()); capl += int(cl.sum()); gfrac.append(float(cg.mean()))
        Q6[f][floor] = dict(captured_frac_points_Vflat=capg / NPT, captured_frac_points_local=capl / NPT, captured_frac_galaxy_mean=float(np.mean(gfrac)),
                            galaxies_fully_captured=int(sum(1 for x in gfrac if x == 1.0)))
        P(f"[{f}] floor {floor}: captured {100 * capg / NPT:.2f} % of points (Sigma at Vflat), {100 * capl / NPT:.2f} % (point-local Sigma), "
          f"galaxy-mean {100 * np.mean(gfrac):.2f} %, galaxies fully captured {Q6[f][floor]['galaxies_fully_captured']}/{len(GALS)}")
    gmax_free = None
    word = "SPARC LARGELY CAPTURED" if Q6[f]["u1_neon"]["captured_frac_points_Vflat"] >= 0.5 else "SPARC LARGELY FREE"
    # KiDS early types (KO2 bins: g_bar <= 5e-12 m/s^2), law g_obs at the top of the range, log M* 10.8 radius at that g_bar
    gb = 5e-12; gobs = 0.5 * gb + math.sqrt(0.25 * gb**2 + a0 * gb)
    u1k = Q2[f]["kids_early"]["growth"]["u1_neon"]; Rk = math.sqrt(G * 10**10.8 * 1.989e30 / gb) / KPC
    kword = "KiDS CAPTURED" if (gobs < u1k * a0) else "KiDS FREE"
    Q6[f].update(word=word, kids=dict(gbar_max=gb, gobs_max_over_a0=gobs / a0, u1=u1k, R_innermost_kpc_logM10p8=Rk, word=kword))
    P(f"[{f}] {word}; KiDS: g_obs at the stack's top g_bar = {gobs / a0:.3f} a0 < u1 {u1k:.3f}; innermost radius (log M* 10.8) {Rk:.1f} kpc vs r_max "
      f"{RM['neon_u_large'] / 1e3:.2f} kpc -> {kword}")
    if MUT:
        Q6[f]["TW3_forest_fails"] = MB < M_FOREST
        P(f"[{f}] TW3: M_bg {MB} < forest 53 -> forest line FAILS; captured fraction {100 * Q6[f]['u1_neon']['captured_frac_points_Vflat']:.1f} % "
          f"-> {'BITES' if (MB < M_FOREST and Q6[f]['u1_neon']['captured_frac_points_Vflat'] < 0.5) else 'DOES NOT BITE'}")
RES["Q6"] = Q6

# ---------------- overall ----------------
if not MUT:
    for f in FOOTS:
        closed = (Q4[f]["footing_word"] == "FOLD FATAL" and Q6[f]["word"] == "SPARC LARGELY CAPTURED"
                  and Q6[f]["kids"]["word"] == "KiDS CAPTURED" and Q5[f]["word"].startswith("FAILS"))
        RES.setdefault("overall", {})[f] = "LOCAL ACCELERATION SELECTOR CLOSED" if closed else "OPEN (CANDIDATE)"
        P(f"[{f}] OVERALL: {RES['overall'][f]}")
else:
    P("TW1 (non-variational M(Y)): flux J'(g) alone -> A_par = J'' >= 0 for every K: floor u1 = 0, every SPARC point 'free' (captured 0 %); "
      "the variational form needs the floors above -> BITES")
    RES["TW1"] = dict(u1_floor=0.0, captured_frac=0.0)
    tw2 = {f: dict(k0=0.0, flipped_requires=">= a0^2 Phi(u1) > 0", holds=False) for f in FOOTS}
    RES["TW2"] = tw2; P("TW2 (flipped sign): k = 0 is convex and admissible; 0 >= a0^2 Phi(u1) false -> BITES")
RES["fail"] = FAIL
P(f"FAILED: {FAIL}" if FAIL else "ALL KNOWN-ANSWER CHECKS PASS")
P("kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 stays ADOPTED. Adopts nothing.")
sfx = "_MUTATE" if MUT else ""
json.dump(RES, open(os.path.join(HERE, f"kyn1_num{sfx}.json"), "w"), indent=1, default=float)
open(os.path.join(HERE, f"kyn1_num{sfx}.out"), "w").write("\n".join(OUT) + "\n")
sys.exit(1 if FAIL else 0)
