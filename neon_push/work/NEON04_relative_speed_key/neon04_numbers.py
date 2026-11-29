#!/usr/bin/env python3
"""NEON04 numbers: part A (window of the relative-speed key), part B (health of the keyed dust streaming through AEK1's
standing frame), part D (Neon's disformal alternative), known answers KA4-KA7, twins MT1a / MT1b / MT2.
Frozen criteria: CRITERIA.md (sha256 in CRITERIA_SHA256.txt); implementation note A0 in AMENDMENTS.md.
Usage: python3 -I -B neon04_numbers.py OUT.json [--mutate MT1a|MT1b|MT2] > OUT.out
Reads (read only): MDF1 mdf1_numbers.json (cells), OUT1 out1_numbers.json (KA5), AEK1 aek1_numbers.json (s_gal, L_web),
QX15 qx15.json (cosmology). SI throughout. Cold dark energy is a gravitating field component, never a particle.
Adopts nothing. kappa = 1/2 and 5.41 FITTED."""
import json, math, os, sys, time
import numpy as np
from scipy import integrate, stats

T0 = time.time()
MUT = sys.argv[sys.argv.index("--mutate") + 1] if "--mutate" in sys.argv else None
OUT = sys.argv[1]
HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
LOG = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); LOG.append(s)

# ---- SI constants (as OUT1 / NEON01)
G = 6.6743e-11; CL = 2.99792458e8; MSUN = 1.98892e30; PC = 3.0856775814913673e16; KPC = 1e3 * PC; MPC = 1e6 * PC
FOOT = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
BPL = 0.3                                                  # Plummer scale in r_M
MU_WEB = 198.0 / MPC; MU_FOREST = 17.0 / MPC
MU_GAL = {"canonical": 1.00 / MPC, "alt": 0.765 / MPC}
FLINE = {"canonical": 0.345, "alt": 0.215}
LSTAR = {"canonical": 21.7 * PC, "alt": 22.9 * PC}
MED = math.sqrt(stats.chi2.ppf(0.5, 3) / 3)               # median speed / 3D rms, isotropic Gaussian
WEBSCALE = {"MT1a": 10.0, "MT1b": 0.01}.get(MUT, 1.0)
KSIGN = -1.0 if MUT == "MT2" else 1.0                       # MT2 flips the dust's kinetic coefficient
qd = lambda f, a, b: integrate.quad(f, a, b, limit=800, epsabs=0, epsrel=1e-11)[0]
def xkey(v):                                               # gamma - 1 at relative speed v (m/s)
    b2 = (v / CL) ** 2
    return b2 / (math.sqrt(1 - b2) * (1 + math.sqrt(1 - b2)))   # = 1/sqrt(1-b2) - 1, no cancellation

sha = open(os.path.join(HERE, "CRITERIA_SHA256.txt")).read().split()[0]
P(f"NEON04 numbers; criteria {sha[:12]}; mutate {MUT}; web speed factor {WEBSCALE}; dust kinetic sign {KSIGN:+.0f}; "
  f"median/rms {MED:.5f}")
CELLS = json.load(open(os.path.join(REPO, "closure_2026_11_22", "MDF1_mass_defect_payment", "mdf1_numbers.json")))["cells"]
OUT1 = json.load(open(os.path.join(REPO, "closure_2026_11_28", "OUT1_outlet_in_the_action", "out1_numbers.json")))["rows"]
AEK = json.load(open(os.path.join(REPO, "closure_2026_11_28", "AEK1_aether_kinetic_law_frame", "aek1_numbers.json")))
Q15 = json.load(open(os.path.join(REPO, "closure_2026_11_06", "QX15_cmb_primary_likelihood", "qx15.json")))["footings"]
RES = dict(lane="NEON04", mutate=MUT, criteria_sha256=sha, KA={}, A={}, B={}, D={}, words={})

# ================================================================ cosmology (as TDK1: QX15 main, EH no-wiggle)
TCMB = 2.7255; OMR_H2 = 4.18e-5
def cosmo(f):
    th = Q15[f]["main"]["theta"]; h = Q15[f]["main"]["h"]
    om = th["omega_b"] + th["omega_d"]
    return dict(h=h, ob=th["omega_b"], od=th["omega_d"], om=om, Om=om / h ** 2, Or=OMR_H2 / h ** 2,
                As=math.exp(th["lnAs1e10"]) * 1e-10, ns=th["n_s"])
def T_EH(kh, C):
    om, ob, h = C["om"], C["ob"], C["h"]; fb = ob / om; th = TCMB / 2.7
    s = 44.5 * math.log(9.83 / om) / math.sqrt(1 + 10 * ob ** 0.75)
    aG = 1 - 0.328 * math.log(431 * om) * fb + 0.38 * math.log(22.3 * om) * fb ** 2
    k = kh * h; Geff = C["Om"] * h * (aG + (1 - aG) / (1 + (0.43 * k * s) ** 4))
    q = kh * th ** 2 / Geff; L0 = math.log(2 * math.e + 1.8 * q); C0 = 14.2 + 731 / (1 + 62.5 * q)
    return L0 / (L0 + C0 * q * q)
def Efun(C, a): return math.sqrt(C["Om"] / a ** 3 + 1 - C["Om"])
def Dgrowth(C, a):                                          # normalised to a in the matter era (TDK1)
    I = qd(lambda x: 1 / (x * Efun(C, x)) ** 3, 0, a)
    return 2.5 * C["Om"] * Efun(C, a) * I
def frate(C, a, d=1e-4):
    return (math.log(Dgrowth(C, a * (1 + d))) - math.log(Dgrowth(C, a * (1 - d)))) / (math.log(1 + d) - math.log(1 - d))
def Delta2(kh, C, D):
    kp = 0.05 / C["h"]; kH = kh * CL / 100e3
    return (4 / 25) * C["As"] * (kh / kp) ** (C["ns"] - 1) * kH ** 4 * T_EH(kh, C) ** 2 * (D / C["Om"]) ** 2
def sigma8(C):
    D0 = Dgrowth(C, 1.0)
    def integ(lnk):
        kh = math.exp(lnk); x = kh * 8.0; W = 3 * (math.sin(x) - x * math.cos(x)) / x ** 3
        return Delta2(kh, C, D0) * W * W
    return math.sqrt(qd(integ, math.log(1e-5), math.log(50 / 8.0)))

def growth_tables(C, a_end, n=6000):
    """J(a) = int a' D' da' and K(a) = int J/(a'^2 E) da' on a log grid (D = a below 1e-6)."""
    la = np.linspace(math.log(1e-6), math.log(a_end), n); a = np.exp(la)
    D = np.array([Dgrowth(C, x) for x in a])
    Dp = np.gradient(D, a)
    J = np.empty(n); Kc = np.empty(n)
    J[0] = a[0] ** 2 / 2; Kc[0] = a[0] ** 2.5 / (5 * math.sqrt(C["Om"]))
    fJ = a * Dp * a                                          # integrand of J in d ln a
    J[1:] = J[0] + integrate.cumulative_trapezoid(fJ, la)
    E = np.array([Efun(C, x) for x in a])
    fK = J / (a ** 2 * E) * a
    Kc[1:] = Kc[0] + integrate.cumulative_trapezoid(fK, la)
    return dict(a=a, D=D, J=J, K=Kc, E=E)

# ================================================================ KA6, KA4
COS = {f: cosmo(f) for f in FOOT}
ka6 = {}
for f, ref in (("canonical", 0.8449), ("alt", 0.8448)):
    s8 = sigma8(COS[f]); ka6[f] = dict(sigma8=s8, ref=ref, ok=bool(abs(s8 / ref - 1) < 2e-3))
RES["KA"]["KA6_sigma8"] = ka6
P("KA6 sigma8: " + "; ".join(f"{f} {v['sigma8']:.4f} (TDK1 {v['ref']})" for f, v in ka6.items())
  + f" -> {'PASS' if all(v['ok'] for v in ka6.values()) else 'FAIL'}")
LWEB = AEK["KA6_L_web"]
ka4 = {}
for f in FOOT:
    C = COS[f]; tb = growth_tables(C, 1 / 1.25)
    I2 = tb["J"][-1] / tb["D"][-1]
    sweb = math.sqrt(3 * C["Om"] * LWEB[f] / I2) * 100.0 / 0.1
    tm = growth_tables(C, 1e-3, n=2000); a = tm["a"][-1]
    fr = frate(C, a)
    ratio = (tm["K"][-1] / (2 * fr * a * a * Efun(C, a) * tm["D"][-1])) / (tm["J"][-1] / tm["D"][-1] / (3 * C["Om"]))
    ka4[f] = dict(I2_z025=I2, s_web_kms=sweb, Rv_over_pgN_MD=ratio,
                  ok=bool(abs(I2 / 0.36529 - 1) < 5e-3 and abs(sweb / 308.62 - 1) < 5e-3 and abs(ratio / 0.6 - 1) < 1e-2))
RES["KA"]["KA4"] = ka4
P("KA4 AEK1 web line: " + "; ".join(f"{f} I(z0.25) {v['I2_z025']:.4f} (0.3653), s_web {v['s_web_kms']:.1f} (308.6), "
                                   f"R_v/(p/g_N) at a 1e-3 {v['Rv_over_pgN_MD']:.4f} (0.6)" for f, v in ka4.items())
  + f" -> {'PASS' if all(v['ok'] for v in ka4.values()) else 'FAIL'}")

# ================================================================ cells: galaxy side
def cell_numbers(cl):
    fo, z, k, lM = cl["footing"], cl["z"], cl["k"], cl["logMb"]
    a0 = FOOT[fo]; M = 10 ** lM * MSUN
    rM = math.sqrt(G * M / a0); vf = (G * M * a0) ** 0.25
    Rk = cl["x_k"] * rM; Rta = cl["x_ta"] * rM
    Mb = lambda r: M * r ** 3 / (r * r + (BPL * rM) ** 2) ** 1.5
    def g(r):
        gN = G * Mb(r) / r ** 2; return 0.5 * (gN + math.sqrt(gN * gN + 4 * gN * a0))
    Qph = lambda r: g(r) * r * r / G - Mb(r)
    vk = math.sqrt(2 * qd(g, Rk, Rta))
    hR = 1e-5 * Rk
    rho_law = (Qph(Rk + hR) - Qph(Rk - hR)) / (2 * hR) / (4 * math.pi * Rk * Rk)
    key = f"{fo}|{z:.1f}|{k}|{lM:g}"
    return dict(footing=fo, z=z, k=k, logMb=lM, key=key, rM=rM, vf=vf, Rk=Rk, Rta=Rta, v_k=vk, g_Rk=g(Rk),
                rho_law=rho_law, s_gal=AEK["galaxy"][key]["s_gal_kms"] * 1e3, x_gal=xkey(vk), a0=a0)
cells = [cell_numbers(cl) for cl in CELLS]
ka5 = []
for r in OUT1:
    c_ = [x for x in cells if x["footing"] == r["footing"] and x["z"] == 0.0 and x["k"] == r["k"] and abs(x["logMb"] - r["logMb"]) < 1e-9][0]
    ka5.append(abs(c_["v_k"] / 1e3 / r["v_k_kms"] - 1))
RES["KA"]["KA5_vk_vs_OUT1"] = dict(max_rel=max(ka5), ok=bool(max(ka5) < 1e-3))
P(f"KA5 v_k vs OUT1 (z 0, 12 rows): max rel {max(ka5):.2e} -> {'PASS' if max(ka5) < 1e-3 else 'FAIL'}")

# ================================================================ part A: web key values
def web_speeds(f, z, kmax, s_list):
    C = COS[f]; a = 1 / (1 + z); tb = growth_tables(C, a)
    D, Jv, Kv, E = tb["D"][-1], tb["J"][-1], tb["K"][-1], tb["E"][-1]
    fr = frate(C, a)
    lk = np.linspace(math.log(1e-4), math.log(kmax), 3000); kh = np.exp(lk)
    Dv2 = np.array([(100 * fr * E / ((1 + z) * x)) ** 2 * Delta2(x, C, D) for x in kh])   # (km/s)^2 per ln k
    out = dict(z=z, kmax=kmax, f=fr, D=D, sigma3D_kms=math.sqrt(np.trapz(Dv2, lk)))
    rv = {}
    for s in s_list:
        Rv = (s / 1e3 * kh / 100) ** 2 * Kv / (2 * fr * a * a * E * D)
        cap = math.sqrt(np.trapz(Dv2 * np.minimum(Rv, 1) ** 2, lk))
        unc = math.sqrt(np.trapz(Dv2 * Rv ** 2, lk))
        rv[f"{s / 1e3:.1f}"] = dict(rms_capped_kms=cap, rms_uncapped_kms=unc, k_Rv1=float(kh[np.argmin(abs(Rv - 1))]) if Rv.max() >= 1 else None)
    out["L1"] = rv
    return out

REG = (("forest_z2", 2.0, 2 * math.pi / 0.42), ("forest_z3", 3.0, 2 * math.pi / 0.42), ("today_z0", 0.0, 1.0))
early = {}
# early (radiation era) bound: u(y) = (1/y) int_0^y y' phi(y'/sqrt3) dy', U^2 = int u^2 d ln y
phi_rd = lambda zz: 3 * (math.sin(zz) - zz * math.cos(zz)) / zz ** 3 if zz > 1e-3 else 1 - zz * zz / 10
ys = np.exp(np.linspace(math.log(1e-4), math.log(1e4), 20001))
integ_u = np.array([y * phi_rd(y / math.sqrt(3)) for y in ys])
cum = np.concatenate([[ys[0] ** 2 / 2], ys[0] ** 2 / 2 + integrate.cumulative_trapezoid(integ_u, ys)])
u = cum / ys
U = math.sqrt(np.trapz(u * u, np.log(ys)))
RES["A"]["early_U"] = U
P(f"early (radiation era): u(y -> 0)/y = {u[0] / ys[0]:.4f} (superhorizon 1/2); U = {U:.4f}")

A = {}
for f in FOOT:
    C = COS[f]; fc = [x for x in cells if x["footing"] == f]
    s_min = min(x["s_gal"] for x in fc)
    s_list = sorted(set([s_min, 308.62e3] + [x["s_gal"] for x in fc]))
    Phi_p = 10 / (15 + 4 * 0.405) * math.sqrt(C["As"])
    v_early = CL * Phi_p * U
    early[f] = dict(Phi_p=Phi_p, v_rms_kms=v_early / 1e3, x_rms=xkey(v_early), x_median=xkey(MED * v_early))
    regs = {}
    for lab, z, kmax in REG:
        regs[lab] = web_speeds(f, z, kmax, s_list)
    # governing limit L1 (D1 holds) at s_min, capped; L2 = full peculiar speed; median of the 3D speed
    def web_x(limit, s=None, capped=True):
        xs = {}
        for lab in regs:
            if limit == "L1":
                v = regs[lab]["L1"][f"{s / 1e3:.1f}"]["rms_capped_kms" if capped else "rms_uncapped_kms"]
            else:
                v = regs[lab]["sigma3D_kms"]
            xs[lab] = dict(v_rms_kms=v, v_median_kms=MED * v * WEBSCALE, x=xkey(MED * v * WEBSCALE * 1e3))
        return xs
    gov = web_x("L1", s_min)
    lim2 = web_x("L2")
    alt309 = web_x("L1", 308.62e3)
    unc = web_x("L1", s_min, capped=False)
    xw = max(v["x"] for v in gov.values()); xw_lab = max(gov, key=lambda k_: gov[k_]["x"])
    xg = min(x["x_gal"] for x in fc); cg = min(fc, key=lambda x: x["x_gal"])
    closed = xw >= xg
    n_closed = sum(1 for x in fc if x["x_gal"] <= xw)
    Rmu = (MU_WEB / MU_GAL[f]) ** 2; RmuF = (MU_FOREST / MU_GAL[f]) ** 2
    rx = xg / xw
    m = math.log(Rmu) / math.log(rx) if rx > 1 else None
    mF = math.log(RmuF) / math.log(rx) if rx > 1 else None
    xw2 = max(v["x"] for v in lim2.values()); n2 = sum(1 for x in fc if x["x_gal"] <= xw2)
    xw309 = max(v["x"] for v in alt309.values()); n309 = sum(1 for x in fc if x["x_gal"] <= xw309)
    xwu = max(v["x"] for v in unc.values()); nu = sum(1 for x in fc if x["x_gal"] <= xwu)
    # per cell at its own s_gal (L1 capped)
    percell = []
    for x in fc:
        xw_c = max(xkey(MED * regs[lab]["L1"][f"{x['s_gal'] / 1e3:.1f}"]["rms_capped_kms"] * WEBSCALE * 1e3) for lab in regs)
        percell.append(dict(key=x["key"], x_gal=x["x_gal"], x_web_own_s=xw_c, closed=bool(xw_c >= x["x_gal"])))
    word = "KEY WINDOW CLOSED" if closed else "OPEN"
    A[f] = dict(s_min_kms=s_min / 1e3, regimes=regs, governing_L1=gov, L2=lim2, L1_s308=alt309, L1_uncapped=unc,
                x_web_max=xw, x_web_max_regime=xw_lab, x_gal_min=xg, x_gal_min_cell=cg["key"], v_k_min_kms=cg["v_k"] / 1e3,
                v_k_max_kms=max(x["v_k"] for x in fc) / 1e3, closed=bool(closed), cells_closed=n_closed,
                R_mu=Rmu, R_mu_forest=RmuF, r_x=rx, m=m, m_forest=mF, word=word,
                L2_x_web_max=xw2, L2_cells_closed=n2, L2_word="KEY WINDOW CLOSED" if xw2 >= xg else "OPEN",
                s308_x_web_max=xw309, s308_cells_closed=n309, uncapped_x_web_max=xwu, uncapped_cells_closed=nu,
                per_cell_own_s=percell, per_cell_own_s_closed=sum(p_["closed"] for p_ in percell), early=early[f])
    P(f"[{f}] early: Phi_p {Phi_p:.3e}; v_rms {v_early / 1e3:.2f} km/s; x_median {early[f]['x_median']:.3e} (FRW background: 0 exactly)")
    for lab in regs:
        rg = regs[lab]
        P(f"[{f}] {lab} (k_h <= {rg['kmax']:.2f}): f {rg['f']:.3f}, D {rg['D']:.4f}; L2 sigma_3D {rg['sigma3D_kms']:.1f} km/s; "
          f"L1 at s_min {s_min / 1e3:.1f}: rms capped {rg['L1'][f'{s_min / 1e3:.1f}']['rms_capped_kms']:.1f} / uncapped "
          f"{rg['L1'][f'{s_min / 1e3:.1f}']['rms_uncapped_kms']:.1f} km/s (R_v = 1 at k_h {rg['L1'][f'{s_min / 1e3:.1f}']['k_Rv1']}); "
          f"at s 308.6: capped {rg['L1']['308.6']['rms_capped_kms']:.1f}")
    P(f"[{f}] galaxy: v_k {A[f]['v_k_min_kms']:.1f}-{A[f]['v_k_max_kms']:.1f} km/s; x_gal min {xg:.4e} ({cg['key']})")
    P(f"[{f}] PART A governing (L1, s_min, capped, median): x_web_max {xw:.4e} ({xw_lab}, v_med "
      f"{gov[xw_lab]['v_median_kms']:.1f} km/s) vs x_gal_min {xg:.4e}: {word}; cells with x_gal <= x_web_max: {n_closed}/12; "
      f"r_x {rx:.3f}; R_mu {Rmu:.0f}; m {m if m is None else round(m, 3)}; forest-line m_F {mF if mF is None else round(mF, 3)}")
    P(f"[{f}] reported: L2 (frame in cosmic frame) x_web_max {xw2:.4e} -> {A[f]['L2_word']} ({n2}/12 cells); L1 at s 308.6: "
      f"{xw309:.4e} ({n309}/12); L1 uncapped: {xwu:.4e} ({nu}/12); L1 at each cell's own s_gal: "
      f"{A[f]['per_cell_own_s_closed']}/12 cells closed; early x_median / x_gal_min = {early[f]['x_median'] / xg:.2e}")
RES["A"].update(A)

# ================================================================ part D: disformal
Dres = {}
for f in FOOT:
    a_ = A[f]; Rmu = a_["R_mu"]; vg = a_["v_k_min_kms"] * 1e3
    gg2 = 1 / (1 - (vg / CL) ** 2) - 1                       # gamma^2 - 1 at the galaxy
    eps_gal = 1 - 1 / Rmu
    BoverOneMinusB = eps_gal / gg2
    od = COS[f]["od"]; rc100 = 3 * (100e3 / MPC) ** 2 / (8 * math.pi * G)
    rows = {}
    for lab, z, _ in REG:
        v = a_["governing_L1"][lab]["v_median_kms"] * 1e3
        eps_w = BoverOneMinusB * (1 / (1 - (v / CL) ** 2) - 1)
        h_eq = (1 - eps_w) ** -0.5 - 1 if eps_w < 1 else float("inf")
        h_c = 4 * math.pi * G * od * rc100 * (1 + z) ** 3 / (MU_WEB ** 2 * CL ** 2)
        rows[lab] = dict(eps_web=eps_w, h_eq=h_eq, h_c=h_c, Z=h_eq / h_c)
    # soft band: 1 - 1/R_mu <= eps < 1
    gg_lo = eps_gal / BoverOneMinusB; gg_hi = 1 / BoverOneMinusB
    v_lo = CL * math.sqrt(gg_lo / (1 + gg_lo)); v_hi = CL * math.sqrt(gg_hi / (1 + gg_hi))
    need = a_["v_k_max_kms"] / a_["v_k_min_kms"]
    Zmax = max(r_["Z"] for r_ in rows.values())
    Dres[f] = dict(B_over_1mB=BoverOneMinusB, rows=rows, Z_max=Zmax, band_v_lo_kms=v_lo / 1e3, band_v_hi_kms=v_hi / 1e3,
                   band_ratio=v_hi / v_lo, needed_ratio=need,
                   zero_word="DISFORMAL FAILS AT ITS ZERO POINT" if Zmax >= 1 else "zero point ok",
                   band_word="DISFORMAL BAND TOO NARROW" if v_hi / v_lo < need else "band wide enough")
    P(f"[{f}] PART D disformal: B/(1-B) {BoverOneMinusB:.4e}; " + "; ".join(
        f"{lab}: eps {r_['eps_web']:.4f}, h_eq {r_['h_eq']:.3e}, h_c {r_['h_c']:.3e}, Z {r_['Z']:.3e}" for lab, r_ in rows.items())
      + f" -> {Dres[f]['zero_word']}; soft band {v_lo / 1e3:.4f}-{v_hi / 1e3:.4f} km/s (ratio {v_hi / v_lo:.6f}) vs needed "
      f"{need:.3f} -> {Dres[f]['band_word']}")
RES["D"] = Dres

# ================================================================ part B: health scan
def build(kp, th, prm, key_on=True, drop_frame=False, drop_dust=False):
    """Vectorised over th (array). K, B, U (N x n x n; fields phi, w_x, w_y, w_z minus dropped ones) after eliminating
    Phi; units R_k, R_k/V, rho_d V^2; V = 1 along x. Hermitian form: coef * A * B -> coef (conj(lA) lB^T + conj(lB) lA^T)/2."""
    th = np.atleast_1d(np.asarray(th, float)); N = th.size
    b2, gd, sig, c1p, ell, CLp, CTp, L1, L2 = (prm[k_] for k_ in ("b2", "gd", "sig", "c1p", "ell", "CL", "CT", "L1", "L2"))
    if not key_on:
        L1 = L2 = 0.0
    kv = np.stack([kp * np.cos(th), kp * np.sin(th), np.zeros(N)], axis=1)          # N x 3
    D0 = np.zeros((N, 5, 5), complex); D1 = np.zeros((N, 5, 5), complex); D2 = np.zeros((N, 5, 5), complex)
    def lin(l0=None, l1=None):
        a = np.zeros((N, 5), complex); b = np.zeros((N, 5), complex)
        for i, v_ in (l0 or {}).items(): a[:, i] = v_
        for i, v_ in (l1 or {}).items(): b[:, i] = v_
        return a, b
    def add(cf, LA_, LB_):
        (a0_, a1_), (b0_, b1_) = LA_, LB_
        cf = np.broadcast_to(np.asarray(cf, float), (N,))[:, None, None]
        o = lambda u_, v_: u_.conj()[:, :, None] * v_[:, None, :]
        D2[...] += cf * (o(a1_, b1_) + o(b1_, a1_)) / 2
        D1[...] += cf * (o(a0_, b1_) + o(a1_, b0_) + o(b0_, a1_) + o(b1_, a0_)) / 2
        D0[...] += cf * (o(a0_, b0_) + o(b0_, a0_)) / 2
    if not drop_dust:
        LA = lin({0: 1j * kv[:, 0], 4: 1.0}, {0: -1j})                  # D_t phi + Phi
        LE = lin({0: 1j * kv[:, 0], 1: -1.0})                           # V.(grad phi - w)
        add(KSIGN / (2 * b2), LA, LA)
        for j in range(3):
            Lg = lin({0: 1j * kv[:, j]}); add(-0.5, Lg, Lg)
            Lgw = lin({0: 1j * kv[:, j], 1 + j: -1.0}); add(b2 * L1 / 2, Lgw, Lgw)
        add(-2 * L1, LA, LE)
        add(b2 * L2, LE, LE)
    if not drop_frame:
        Cinv = np.diag([1 / CLp, 1 / CTp, 1 / CTp])[None, :, :] + (ell ** 2 / 4) * kv[:, :, None] * kv[:, None, :]
        Cm = np.linalg.inv(Cinv)
        La = [lin({4: 1j * kv[:, j]}, {1 + j: -1j}) for j in range(3)]
        for i in range(3):
            for j in range(3):
                add(Cm[:, i, j] / (4 * gd), La[i], La[j])
        Ldiv = lin({1: 1j * kv[:, 0], 2: 1j * kv[:, 1], 3: 1j * kv[:, 2]}); add(-sig ** 2 / (4 * gd), Ldiv, Ldiv)
        cr = [lin({2: -kv[:, 2], 3: kv[:, 1]}), lin({1: kv[:, 2], 3: -kv[:, 0]}), lin({1: -kv[:, 1], 2: kv[:, 0]})]
        for Lc in cr:
            add(-c1p / (4 * gd), Lc, Lc)
    for j in range(3):
        Lp = lin({4: 1j * kv[:, j]}); add(-1 / (2 * gd), Lp, Lp)
    keep = [i for i in range(4) if not ((drop_frame and i > 0) or (drop_dust and i == 0))]
    dpp = D0[:, 4, 4].real[:, None, None]
    a0v, a1v = D0[:, keep, 4], D1[:, keep, 4]; b0v, b1v = D0[:, 4, keep], D1[:, 4, keep]
    ix = np.ix_(keep, keep)
    o = lambda u_, v_: u_[:, :, None] * v_[:, None, :]
    K = D2[:, ix[0], ix[1]] - o(a1v, b1v) / dpp
    Bm = D1[:, ix[0], ix[1]] - (o(a0v, b1v) + o(a1v, b0v)) / dpp
    U = D0[:, ix[0], ix[1]] - o(a0v, b0v) / dpp
    return K, Bm, U, dpp[:, 0, 0]
def roots(K, Bm, U, kp):
    """All 2n roots omega (in V/R_k) for each of the N stacked problems; X = omega/k' and diagonal scaling."""
    N, n, _ = K.shape
    d = np.sqrt(np.abs(np.real(np.diagonal(K, axis1=1, axis2=2)))); d[d == 0] = 1.0
    T = 1 / d
    sc = lambda M: M * T[:, :, None] * T[:, None, :]
    Ks, Bs, Us = sc(K), sc(Bm) / kp, sc(U) / kp ** 2
    Ki = np.linalg.inv(Ks)
    Acomp = np.zeros((N, 2 * n, 2 * n), complex)
    Acomp[:, :n, n:] = np.eye(n)
    Acomp[:, n:, :n] = -Ki @ Us
    Acomp[:, n:, n:] = -Ki @ Bs
    return np.linalg.eigvals(Acomp) * kp
KGRID = np.logspace(0, 5, 241); TGRID = np.linspace(0, math.pi, 61)

def params(x, f, rho, L1, L2, c1p):
    V = x["v_k"]; mu = MU_GAL[f]; Rk = x["Rk"]
    cs2 = 4 * math.pi * G * rho / mu ** 2
    tt = x["a0"] / (x["a0"] + x["g_Rk"])
    return dict(b2=cs2 / V ** 2, gd=4 * math.pi * G * rho * Rk ** 2 / V ** 2, sig=x["s_gal"] / V, c1p=c1p,
                ell=LSTAR[f] / Rk, CL=2 * tt * tt, CT=2 * tt, L1=L1, L2=L2, cs=math.sqrt(cs2), t=tt)

# ---- KA7 (code checks)
x0c = cells[0]; f0 = x0c["footing"]; rho0 = FLINE[f0] * x0c["rho_law"]
pr = params(x0c, f0, rho0, 0.0, 0.0, (x0c["s_gal"] / x0c["v_k"]) ** 2)
kp, th = 5.0, math.radians(30)
K, Bm, U, _ = build(kp, th, pr, key_on=False, drop_frame=True)
r_ = np.sort_complex(roots(K, Bm, U, kp)[0])
exp_ = np.sort_complex(np.array([kp * math.cos(th) + s_ * np.sqrt(complex(pr["b2"] * kp ** 2 - pr["gd"])) for s_ in (1, -1)]))
ka7a = float(np.max(np.abs(r_ - exp_)) / np.max(np.abs(exp_)))
K, Bm, U, _ = build(kp, 0.0, pr, key_on=False, drop_dust=True)
r2 = roots(K, Bm, U, kp)[0]
Cpar = pr["CL"] / (1 + pr["CL"] * (pr["ell"] * kp) ** 2 / 4)
cS = pr["sig"] * math.sqrt((1 - Cpar / 2) / Cpar)
ka7b = float(np.min(np.abs(np.abs(r2) - cS * kp)) / (cS * kp))
K, Bm, U, _ = build(kp, 0.0, params(x0c, f0, 1e-12 * rho0, 0.0, 0.0, pr["c1p"]), key_on=False)
r3 = roots(K, Bm, U, kp)[0]
ka7c = float(np.min(np.abs(np.abs(r3) - cS * kp)) / (cS * kp))
RES["KA"]["KA7"] = dict(jeans_streaming_rel=ka7a, frame_alone_rel=ka7b, frozen_literal_rho_1e_minus12_rel=ka7c,
                        ok=bool(ka7a < 1e-6 and ka7b < 1e-6))
P(f"KA7 (code): key off, frame dropped: streaming Jeans roots rel err {ka7a:.2e}; key off, dust dropped (A0): frame spin-0 "
  f"root vs AEK1 c_S rel err {ka7b:.2e} -> {'PASS' if RES['KA']['KA7']['ok'] else 'FAIL'}; frozen literal (rho x 1e-12, "
  f"dust kept): {ka7c:.2e} (A0: not a decoupling)")

def scan(x, f, rho, L1, L2, c1p, key_on=True, kgrid=KGRID, tgrid=TGRID):
    pr_ = params(x, f, rho, L1, L2, c1p)
    gmax, arg, kmin_eig = -1.0, None, float("inf")
    for kp_ in kgrid:
        K, Bm, U, dpp = build(kp_, tgrid, pr_, key_on=key_on)
        Kh = (K + np.conj(np.swapaxes(K, 1, 2))) / 2
        ev = np.linalg.eigvalsh(Kh) / np.max(np.abs(np.diagonal(K, axis1=1, axis2=2)), axis=1)[:, None]
        kmin_eig = min(kmin_eig, float(ev.min()))
        im = roots(K, Bm, U, kp_).imag.max(axis=1)
        i = int(np.argmax(im))
        if im[i] > gmax:
            gmax, arg = float(im[i]), (float(kp_), float(math.degrees(tgrid[i])))
    uv = {}
    for kp_ in (1e6, 1e7):
        K, Bm, U, dpp = build(kp_, tgrid, pr_, key_on=key_on)
        uv[f"{kp_:.0e}"] = float(roots(K, Bm, U, kp_).imag.max()) / kp_
    grad = bool(uv["1e+06"] > 1e-6 and uv["1e+07"] > 1e-6 and abs(uv["1e+06"] / uv["1e+07"] - 1) < 0.1)
    return dict(N_tr=gmax, at_kRk_theta=arg, min_kinetic_eig_rel=kmin_eig, ghost=bool(kmin_eig < 0), UV_Im_over_kV=uv,
                gradient=grad, beta=math.sqrt(pr_["b2"]), g_d=pr_["gd"], sigma=pr_["sig"], C_L=pr_["CL"], C_T=pr_["CT"])

Bres = {}
for f in FOOT:
    a_ = A[f]
    m = a_["m"] if a_["m"] is not None else 10.0
    graded = "alpha>0" if not a_["closed"] else None
    signs = {"alpha>0": (-m, m * (m + 1)), "alpha<0": (m, m * (m - 1))}
    fc = [x for x in cells if x["footing"] == f]
    out = {}
    for x in fc:
        dens = {"rho_hi": FLINE[f] * x["rho_law"], "rho_lo": COS[f]["od"] * 3 * (100e3 / MPC) ** 2 / (8 * math.pi * G) * (1 + x["z"]) ** 3}
        c1s = {"c1c2=s2": (x["s_gal"] / x["v_k"]) ** 2, "c1=2": 2 * CL ** 2 / x["v_k"] ** 2}
        row = {}
        for dl, rho in dens.items():
            for sl, (L1, L2) in signs.items():
                if MUT == "MT2" and sl != "alpha>0":
                    continue
                res_c1 = {cl_: scan(x, f, rho, L1, L2, c1p) for cl_, c1p in c1s.items()}
                Ntr = min(r_["N_tr"] for r_ in res_c1.values())
                row[f"{dl}|{sl}"] = dict(by_c1=res_c1, N_tr=Ntr, ghost=any(r_["ghost"] for r_ in res_c1.values()),
                                         gradient=any(r_["gradient"] for r_ in res_c1.values()))
            if MUT != "MT2":
                ctl = scan(x, f, rho, 0.0, 0.0, c1s["c1c2=s2"], key_on=False)
                row[f"{dl}|key_off"] = dict(by_c1={"c1c2=s2": ctl}, N_tr=ctl["N_tr"], ghost=ctl["ghost"], gradient=ctl["gradient"])
                if a_["m_forest"] is not None:
                    mF = a_["m_forest"]
                    rF = scan(x, f, rho, -mF, mF * (mF + 1), c1s["c1c2=s2"])
                    row[f"{dl}|alpha>0_forest_m"] = dict(by_c1={"c1c2=s2": rF}, N_tr=rF["N_tr"], ghost=rF["ghost"], gradient=rF["gradient"])
            # drag on the frame (reported): J t_tr / P_law, J = rho c_s^2 m / V
            cs2 = 4 * math.pi * G * rho / MU_GAL[f] ** 2
            Jd = rho * cs2 * m / x["v_k"]
            Plaw = x["a0"] / (4 * math.pi * G) * x["g_Rk"] / (x["a0"] + x["g_Rk"])
            row[f"{dl}|drag_ratio"] = Jd * (x["Rk"] / x["v_k"]) / Plaw
        out[x["key"]] = row
        P(f"[{f}] {x['key']}: " + "; ".join(
            f"{k_}: N_tr {v_['N_tr']:.3g}{' GHOST' if v_['ghost'] else ''}{' GRADIENT' if v_['gradient'] else ''}"
            for k_, v_ in row.items() if isinstance(v_, dict))
          + f"; drag J t_tr/P_law hi {row['rho_hi|drag_ratio']:.2e} lo {row['rho_lo|drag_ratio']:.2e}", f"({time.time() - T0:.0f} s)")
    # words
    def word_for(sl):
        keys = [f"{d}|{sl}" for d in ("rho_hi", "rho_lo")]
        rows = [out[c][k_] for c in out for k_ in keys if k_ in out[c]]
        if not rows:
            return None, {}
        modes = []
        if any(r_["ghost"] for r_ in rows): modes.append("ghost")
        if any(r_["gradient"] for r_ in rows): modes.append("gradient")
        Nmax = max(r_["N_tr"] for r_ in rows)
        if Nmax >= 1: modes.append("two-stream")
        if modes:
            w_ = "HEALTH FAILS (" + " / ".join(modes) + ")"
        elif Nmax < 0.1:
            w_ = "HEALTH PASSES"
        else:
            w_ = "NO VERDICT"
        return w_, dict(N_tr_max=Nmax, N_tr_min=min(r_["N_tr"] for r_ in rows),
                        N_tr_hi=[out[c][f"rho_hi|{sl}"]["N_tr"] for c in out if f"rho_hi|{sl}" in out[c]],
                        N_tr_lo=[out[c][f"rho_lo|{sl}"]["N_tr"] for c in out if f"rho_lo|{sl}" in out[c]])
    wpos, spos = word_for("alpha>0"); wneg, sneg = word_for("alpha<0"); wctl, sctl = word_for("key_off")
    wF, sF = word_for("alpha>0_forest_m")
    Bres[f] = dict(m_used=m, graded_sign=graded, cells=out, word_alpha_pos=wpos, stats_alpha_pos=spos, word_alpha_neg=wneg,
                   stats_alpha_neg=sneg, word_key_off=wctl, stats_key_off=sctl, word_forest_m=wF, stats_forest_m=sF)
    P(f"[{f}] PART B (m {m:.3f}): alpha > 0: {wpos} {spos.get('N_tr_min', 0):.3g}-{spos.get('N_tr_max', 0):.3g}; alpha < 0: {wneg} "
      f"{(sneg or {}).get('N_tr_min', float('nan')):.3g}-{(sneg or {}).get('N_tr_max', float('nan')):.3g}; key off: {wctl} "
      f"{(sctl or {}).get('N_tr_min', float('nan')):.3g}-{(sctl or {}).get('N_tr_max', float('nan')):.3g}; forest-line m_F: {wF}")
RES["B"] = Bres

# ================================================================ lane words
for f in FOOT:
    a_, b_ = A[f], Bres[f]
    if a_["closed"]:
        lane = "KEY WINDOW CLOSED"
    elif b_["word_alpha_pos"].startswith("HEALTH FAILS"):
        lane = b_["word_alpha_pos"]
    elif b_["word_alpha_pos"] == "HEALTH PASSES":
        lane = "CANDIDATE SURVIVES BOTH CHECKS"
    else:
        lane = "NO VERDICT"
    RES["words"][f] = dict(lane=lane, part_A=a_["word"], part_B_alpha_pos=b_["word_alpha_pos"], part_B_alpha_neg=b_["word_alpha_neg"],
                           disformal=[Dres[f]["zero_word"], Dres[f]["band_word"]], S1="NO SETTLED KEEP-OUT")
    P(f"[{f}] LANE WORD: {lane}  | part A {a_['word']} | part B alpha>0 {b_['word_alpha_pos']} | alpha<0 {b_['word_alpha_neg']} | "
      f"disformal {Dres[f]['zero_word']}; {Dres[f]['band_word']} | S1 NO SETTLED KEEP-OUT (sympy)")
RES["runtime_s"] = time.time() - T0
P(f"runtime {RES['runtime_s']:.0f} s")
RES["log"] = LOG
json.dump(RES, open(OUT, "w"), indent=1, default=str)
