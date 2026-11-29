#!/usr/bin/env python3
"""NEON01: does relativity open the joint? Parts A (exact static spherical GR edge), B (weak-field robustness of the
no-go's routes), C (null-thrust amount). Frozen criteria: CRITERIA.md (sha256 in CRITERIA_SHA256.txt).
Usage: python3 -I -B neon01.py OUT.json [--mutate MT1|MT2] > OUT.out
Reads (read-only): MDF1 mdf1_numbers.json (cells, KA1), OUT1 out1_numbers.json (KA2), and the record files whose
strings the gap table quotes. SI throughout. Cold dark energy is a gravitating field component, never a particle.
Adopts nothing. kappa = 1/2 and 5.41 FITTED."""
import os, sys, json, math
from scipy.integrate import quad

MUT = sys.argv[sys.argv.index("--mutate") + 1] if "--mutate" in sys.argv else None
OUT = sys.argv[1]
HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
# SI (same values as OUT1 so that KA1 / KA2 compare like with like)
G = 6.6743e-11; C_TRUE = 2.99792458e8; MSUN = 1.98892e30; PC = 3.0856775814913673e16; KPC = 1e3 * PC
MPC = 1e6 * PC; GYR = 3.15576e16; H0 = 67.4e3 / MPC; OMM, OMD = 0.31, 0.69
c = C_TRUE / 2000.0 if MUT == "MT2" else C_TRUE
WMULT = 1e9 if MUT == "MT1" else 1.0
FOOT = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
B = 0.3            # Plummer scale in r_M (MSE1, OUT1)
C_PN = 10.0        # frozen order-unity coefficient of the post-Newtonian corrections (assumption H-PN)
LOG = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); LOG.append(s)

qd = lambda f, a, b: quad(f, a, b, limit=800, epsabs=0, epsrel=1e-11)[0]
w = lambda s: -s - math.log1p(-s)
Hz = lambda z: H0 * math.sqrt(OMM * (1 + z)**3 + OMD)
age = lambda z: qd(lambda a: 1 / (a * H0 * math.sqrt(OMM / a**3 + OMD)), 1e-10, 1 / (1 + z))

sha = open(os.path.join(HERE, "CRITERIA_SHA256.txt")).read().split()[0]
P(f"NEON01; criteria {sha[:12]}; mutate {MUT}; c used = {c:.6e} m/s; W multiplier {WMULT:g}")

cells = json.load(open(os.path.join(REPO, "closure_2026_11_22", "MDF1_mass_defect_payment", "mdf1_numbers.json")))["cells"]
out1 = json.load(open(os.path.join(REPO, "closure_2026_11_28", "OUT1_outlet_in_the_action", "out1_numbers.json")))["rows"]

rows = []
for cl in cells:
    fo, z, k, lM = cl["footing"], cl["z"], cl["k"], cl["logMb"]
    a0 = FOOT[fo]; M = 10**lM * MSUN
    rM = math.sqrt(G * M / a0); vf = (G * M * a0) ** 0.25
    Rk = cl["x_k"] * rM; Rta = cl["x_ta"] * rM
    Mb = lambda r: M * r**3 / (r * r + (B * rM)**2) ** 1.5
    def g(r):
        gN = G * Mb(r) / r**2
        return 0.5 * (gN + math.sqrt(gN * gN + 4 * gN * a0))
    Qph = lambda r: g(r) * r * r / G - Mb(r)                     # held (phantom) charge inside r, kg
    def W(r):                                                    # held-field tension sigma_rr = W, Pa
        s = G * Qph(r) / (a0 * r * r)
        return WMULT * a0 * a0 * w(s) / (4 * math.pi * G)
    m = lambda r: g(r) * r * r / G                               # gravitating mass inside r (counted once)
    p_need = lambda r: m(r) * c * c / (4 * math.pi * r**3)       # radial tension that zeroes A at r

    # ---- Part A: max of W / p_need over 0.05 r_M <= r <= R_k
    n = 2000; r0 = 0.05 * rM
    RA, rA = 0.0, None
    for i in range(n + 1):
        r = r0 * (Rk / r0) ** (i / n)
        q = W(r) / p_need(r)
        if q > RA: RA, rA = q, r
    # ---- Part B: post-Newtonian parameters
    vk = math.sqrt(2 * qd(g, Rk, Rta))
    eps_v = (vk / c) ** 2
    eps_Phi = qd(g, r0, 10 * Rta) / c**2
    V = cl["V_kms"] * 1e3
    eps_V = (V / c) ** 2
    eps_H = (Hz(z) * Rta / c) ** 2
    eps_W = RA / 3.0                                             # W / (rho_mean c^2) = (W / p_need) / 3
    eps = dict(v=eps_v, Phi=eps_Phi, V=eps_V, H=eps_H, W=eps_W)
    eps_max = max(eps.values())
    # ---- Part C: null thrust holding the static edge tension
    FT = 4 * math.pi * Rk**2 * W(Rk)
    t = age(z)
    f_burn = (FT * t / c) / Qph(Rk)
    # ---- known answers
    ka1 = max(abs(vf / 1e3 / cl["vf_kms"] - 1), abs(Rk / KPC / cl["R_k_kpc"] - 1))
    ka2 = None
    if z == 0.0:
        o = [x for x in out1 if x["footing"] == fo and x["k"] == k and abs(x["logMb"] - lM) < 1e-9][0]
        ka2 = abs(W(Rk) / WMULT / o["T_Pa"] - 1)
    row = dict(footing=fo, z=z, k=k, logMb=lM, x_k=cl["x_k"], R_k_kpc=Rk / KPC, R_ta_kpc=Rta / KPC,
               v_f_kms=vf / 1e3, v_k_kms=vk / 1e3, V_kms=V / 1e3, W_Rk_Pa=W(Rk), p_need_Rk_Pa=p_need(Rk),
               RA=RA, r_at_RA_over_rM=rA / rM, eps=eps, eps_max=eps_max, F_T_N=FT, Qph_Rk_Mb=Qph(Rk) / M,
               age_Gyr=t / GYR, f_burn=f_burn, KA1=ka1, KA2=ka2)
    rows.append(row)
    P(f"{fo:9s} z{z:.1f} k{k} lM {lM:5.2f}: R_k {Rk/KPC:7.2f} kpc  v_k {vk/1e3:6.1f}  RA {RA:.3e} (r/rM {rA/rM:.3f})  "
      f"eps v {eps_v:.2e} Phi {eps_Phi:.2e} V {eps_V:.2e} H {eps_H:.2e} W {eps_W:.2e}  f_burn {f_burn:.3e}  "
      f"KA1 {ka1:.1e} KA2 {ka2 if ka2 is None else f'{ka2:.1e}'}")

# ---- gap table (CRITERIA.md), each quoted string checked in its file
GAPS = [
    ("C2 supply", "closure_2026_11_24/NOGO1_counted_once_halo_no_go/THEOREM.md",
     "84-232 (canonical) / 92-255 (alt) M_b [N03]", {"canonical": 84 / 59.49 - 1, "alt": 92 / 59.50 - 1}),
    ("C3 energy", "closure_2026_11_24/NOGO1_counted_once_halo_no_go/THEOREM.md",
     "0.83-0.89 / 0.83-0.88 with it, never 1", {"canonical": 1 - 0.89, "alt": 1 - 0.88}),
    ("C1 skin", "closure_2026_11_24/NOGO1_counted_once_halo_no_go/THEOREM.md",
     "everything coupled supplies at most 0.12", {"canonical": 1 - 0.12, "alt": 1 - 0.12}),
    ("C4 cones", "closure_2026_11_24/NOGO1_counted_once_halo_no_go/THEOREM.md",
     "at least 3.5e8 s (canonical) / 3.9e8 s (alt)", {"canonical": 3.5e8 / 10 - 1, "alt": 3.9e8 / 10 - 1}),
    ("C5 key", "closure_2026_11_24/NOGO1_counted_once_halo_no_go/THEOREM.md",
     "+3.92 (canonical) / +3.88 (alt) dex", {"canonical": 10**3.92 - 1, "alt": 10**3.88 - 1}),
    ("H12 streams", "closure_2026_11_28/JCL1_joint_closure_statement/JOINT_CLOSURE_STATEMENT.md",
     "Streams supply 0.13-0.25 of the edge tension's momentum", {"canonical": 1 - 0.25, "alt": 1 - 0.25}),
    ("H4 reach", "closure_2026_11_28/JCL1_joint_closure_statement/JOINT_CLOSURE_STATEMENT.md",
     "by 0.16-0.18 dex at the most favourable one", {"canonical": 10**0.16 - 1, "alt": 10**0.16 - 1}),
    ("AEK1 fold", "closure_2026_11_28/JCL1_joint_closure_statement/JOINT_CLOSURE_STATEMENT.md",
     "at 0.13-0.90 / 0.12-0.76 of the time its front needs", {"canonical": 1 - 0.90, "alt": 1 - 0.76}),
    ("H10 price", "closure_2026_11_28/JCL1_joint_closure_statement/JOINT_CLOSURE_STATEMENT.md",
     "5.653-128.6 / 10.62-241.5 times the infall energy", {"canonical": 5.653 - 1, "alt": 10.62 - 1}),
    ("H8 outlet", "closure_2026_11_28/OUT1_outlet_in_the_action/RESULT.md",
     "SHORT: R_p <= 1.4e-6", {"canonical": 1 - 1.2e-6, "alt": 1 - 1.4e-6}),
    ("CPF1 charge", "closure_2026_11_21/CPF1_clock_past_the_fold/RESULT.md",
     "N(< R_fold) <= 1.727 M_b against 7.4-23.6", {"canonical": 7.4 / 1.727 - 1, "alt": 7.4 / 1.727 - 1}),
    ("PMX1 mixing", "closure_2026_11_24/NOGO1_counted_once_halo_no_go/THEOREM.md",
     "f_osc <= 0.011, against the 0.09-0.31", {"canonical": 0.09 / 0.011 - 1, "alt": 0.09 / 0.011 - 1}),
]
gap_rows, str_ok = [], True
for name, path, s, gp in GAPS:
    found = s in open(os.path.join(REPO, path)).read()
    str_ok &= found
    gap_rows.append(dict(route=name, file=path, quote=s, found=found, gap=gp))
    P(f"gap {name:12s} canonical {gp['canonical']:.4g}  alt {gp['alt']:.4g}  quote found: {found}")

# ---- KA3 (sympy): static-observer acceleration in an anisotropic static spherical source
import sympy as sp
r_, m_, p_, G_, c_, M_ = sp.symbols("r m p_r G c M", positive=True)
A_expr = G_ * (m_ + 4 * sp.pi * r_**3 * p_ / c_**2) / (r_**2 * sp.sqrt(1 - 2 * G_ * m_ / (r_ * c_**2)))
ka3_schw = sp.simplify(A_expr.subs({m_: M_, p_: 0}) - G_ * M_ / (r_**2 * sp.sqrt(1 - 2 * G_ * M_ / (r_ * c_**2)))) == 0
ka3_newt = sp.limit(A_expr.subs(p_, 0), c_, sp.oo) == G_ * m_ / r_**2
ka3_zero = sp.simplify(A_expr.subs(p_, -m_ * c_**2 / (4 * sp.pi * r_**3))) == 0
KA3 = bool(ka3_schw and ka3_newt and ka3_zero)
P(f"KA3 (sympy): Schwarzschild exterior {ka3_schw}; Newtonian limit {ka3_newt}; zero at p_r = -m c^2/(4 pi r^3) {ka3_zero}")

# ---- grade
res = {}
for fo in ("canonical", "alt"):
    rs = [r for r in rows if r["footing"] == fo]
    RAmax = max(r["RA"] for r in rs)
    wA = ("SMOOTH EDGE EXCLUDED IN GR" if RAmax < 1e-3 else "SMOOTH EDGE POSSIBLE" if RAmax >= 1 else "NO VERDICT")
    epsmax = max(r["eps_max"] for r in rs)
    gmin_name, gmin = min(((g["route"], g["gap"][fo]) for g in gap_rows), key=lambda t: t[1])
    if gmin >= 100 * C_PN * epsmax:
        wB = "NO ROUTE FLIPS AT WEAK FIELD"
    elif gmin < C_PN * epsmax:
        flips = [g["route"] for g in gap_rows if g["gap"][fo] < C_PN * epsmax]
        wB = "A ROUTE COULD FLIP (" + ", ".join(flips) + ")"
    else:
        wB = "NO VERDICT"
    fb = max(r["f_burn"] for r in rs)
    wC = ("NULL THRUST SMALL IN AMOUNT" if fb <= 0.01 else "NULL THRUST LARGE IN AMOUNT" if fb >= 0.1
          else "NULL THRUST MODERATE")
    ka1 = max(r["KA1"] for r in rs); ka2 = max(r["KA2"] for r in rs if r["KA2"] is not None)
    ka_ok = (ka1 <= 1e-6) and (ka2 <= 1e-6) and KA3 and str_ok
    if not ka_ok:
        lane = "NO VERDICT (a known answer or a quoted string failed)"
    elif wA == "SMOOTH EDGE EXCLUDED IN GR" and wB == "NO ROUTE FLIPS AT WEAK FIELD":
        lane = "RELATIVITY DOES NOT OPEN THE JOINT"
    elif wA == "SMOOTH EDGE POSSIBLE" or wB.startswith("A ROUTE COULD FLIP"):
        lane = "RELATIVITY OPENS (" + ("A" if wA == "SMOOTH EDGE POSSIBLE" else "B") + ")"
    else:
        lane = "NO VERDICT"
    res[fo] = dict(RAmax=RAmax, partA=wA, eps_max=epsmax, min_gap=gmin, min_gap_route=gmin_name,
                   critical_C_PN=gmin / epsmax, partB=wB, f_burn_max=fb,
                   f_burn_min=min(r["f_burn"] for r in rs), partC=wC, KA1=ka1, KA2=ka2, KA3=KA3,
                   quotes_found=str_ok, lane=lane)
    P(f"[{fo}] A: RAmax {RAmax:.3e} -> {wA} | B: eps_max {epsmax:.3e}, min gap {gmin:.3g} ({gmin_name}), "
      f"critical C_PN {gmin/epsmax:.3e} -> {wB} | C: f_burn {res[fo]['f_burn_min']:.3e}..{fb:.3e} -> {wC} | "
      f"KA1 {ka1:.1e} KA2 {ka2:.1e} KA3 {KA3} quotes {str_ok} | LANE: {lane}")

json.dump(dict(lane="NEON01", mutate=MUT, criteria_sha256=sha, c_used=c, W_multiplier=WMULT, C_PN=C_PN,
               rows=rows, gaps=gap_rows, grade=res, log=LOG), open(OUT, "w"), indent=1)
