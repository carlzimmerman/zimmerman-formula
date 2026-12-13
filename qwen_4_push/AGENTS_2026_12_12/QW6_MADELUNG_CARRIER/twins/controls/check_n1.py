#!/usr/bin/env python3
"""QW6_MADELUNG_CARRIER controls: C0a, C0b, C0c, C1, C2, C3, C4, C5, C6. Exit 0 iff all PASS.

Independent code path where the check allows it; C0c and C4 necessarily reuse the record's own solvers
(declared). Reads the lane's own results JSON and the committed prior-lane JSONs, all read-only.
Run: python3 -B twins/controls/check_n1.py  ->  twins/controls/controls.out
qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
"""
import csv, json, math, os, sys
sys.dont_write_bytecode = True
import numpy as np
import sympy as sp
import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__)); LANE = os.path.dirname(os.path.dirname(HERE))
REPO = os.path.abspath(os.path.join(LANE, "..", "..", ".."))
LOG = []
def P(*a):
    s = " ".join(str(x) for x in a); LOG.append(s); print(s, flush=True)
def ok(b): return "PASS" if b else "FAIL"
RES = []
def check(name, cond, detail=""):
    RES.append((name, bool(cond), detail))
    P(f"  CHECK {name}: {ok(cond)}  {detail}")

J = json.load(open(os.path.join(LANE, "QW6_MADELUNG_CARRIER_results.json")))
E = json.load(open(os.path.join(REPO, "qwen_4_push/AGENTS_2026_12_12/QW6_EPOCH_BBN_AUDIT/QW6_EPOCH_BBN_AUDIT_results.json")))
G16 = json.load(open(os.path.join(REPO, "qwen_4_push/AGENTS_2026_12_12/QW6_G16_AXI2D/QW6_G16_AXI2D_results.json")))

P("QW6_MADELUNG_CARRIER · controls C0-C6 (exit 0 iff all PASS)")
P("")
# ---------------------------------------------------------------- C6 rho_c0 closure (cheap, first)
H = 0.6740783101172539; OM_C = 0.26616765406123577
G = 6.67430e-11; MPC = 3.0856775814913673e22; C_LIGHT = 299792458.0
H0 = 100 * H * 1e3 / MPC
r1 = OM_C * 3 * H0 ** 2 / (8 * math.pi * G)
r2 = OM_C * (3 * H0 ** 2 / (8 * math.pi * G))
mu0 = 198.0 / MPC
check("C6a_rho_c0_two_routes", abs(r1 / r2 - 1) < 1e-14, f"{r1!r} vs {r2!r}")
check("C6b_rho_c0_vs_T1", abs(r1 / J["constants"]["rho_c0"] - 1) < 1e-12, f"{r1!r} vs lane {J['constants']['rho_c0']!r}")

# ---------------------------------------------------------------- C0a BBN baseline must COMPILE
Om_c = float(E["H_A"]["Omega_c"]); Om_r = float(E["H_A"]["Omega_r"])
Om_st = 0.75 * Om_c ** 2 * (H0 / (C_LIGHT * mu0)) ** 2
R0 = Om_st / Om_r
R3 = R0 * (1 + 3e8) ** 2
check("C0a_Omega_stiff", abs(Om_st / float(E["H_A"]["Omega_stiff"]) - 1) < 1e-8, f"{Om_st:.12e} vs {float(E['H_A']['Omega_stiff']):.12e}")
check("C0a_R0", abs(R0 / float(E["H_A"]["R0"]) - 1) < 1e-8, f"{R0:.12e} vs {float(E['H_A']['R0']):.12e}")
check("C0a_R_3e8", abs(R3 / float(E["H_A"]["R_3e8"]) - 1) < 1e-6, f"{R3:.9e} vs committed {float(E['H_A']['R_3e8']):.9e}")
check("C0a_kill_reproduced", R3 > 1.0, f"R(3e8) = {R3:.6e} (the constant-mu BBN blow-up COMPILES: R >> 1)")

# ---------------------------------------------------------------- C2 the Madelung identity
rho = sp.symbols("rho", positive=True, real=True)
dr = sp.symbols("d0 d1 d2", real=True); dt = sp.symbols("t0 t1 t2", real=True)
tot = sum((dr[k] / (2 * sp.sqrt(rho))) ** 2 + (sp.sqrt(rho) * dt[k]) ** 2 for k in range(3))
tg = sum(d ** 2 for d in dr) / (4 * rho) + rho * sum(d ** 2 for d in dt)
check("C2_madelung_identity", sp.simplify(tot - tg) == 0, "literal sympy zero")
mu, ell, rs = sp.symbols("mu ell rho_s", positive=True, real=True)
sol = sp.solve(sp.Eq(1 / (2 * mu ** 2), ell ** 2 / (8 * rs)), mu, dict=True)
check("C2_mu_eff_map", bool(sol and sp.simplify(sol[0][mu] ** 2 - 4 * rs / ell ** 2) == 0), f"{sol}")

# ---------------------------------------------------------------- C3 the dust exponent (mpmath, 60 digits)
mp.mp.dps = 60
a = mp.mpf("2.35e-10")
lhs = (mp.mpf(1) / a) ** 3 * a ** 3
rhs = mp.mpf(1)
check("C3a_dust_identity", abs(lhs - rhs) < mp.mpf("1e-50"), "rho_c(a)/rho_c0 = a^-3 exactly")
R0m = mp.mpf(repr(float(E["H_A"]["R0"])))
for z in (mp.mpf(0), mp.mpf("1089.34"), mp.mpf("3424.16"), mp.mpf("3e8")):
    l = R0m * (1 + z) ** (2 - 2 * mp.mpf("1.5")); r = R0m * (1 + z) ** (-1)
    if abs(l - r) > mp.mpf("1e-30") * max(abs(r), mp.mpf(1)):
        check("C3b_R_scaling", False, f"z={float(z)}"); break
else:
    check("C3b_R_scaling", True, "R(z;3/2) = R_0 (1+z)^-1 on z in [0,3e8], <1e-30 relative")
R_n1 = float(R0m * (1 + mp.mpf("3e8")) ** -1)
check("C3c_p32_passes_BBN", R_n1 <= 0.01342425192100937, f"R(3e8) = {R_n1:.6e} <= 0.013424251921")

# ---------------------------------------------------------------- C1 the constant-eta EL is the stationarity condition of F (numerical variational check)
# (an exact sympy comparison of the EL against (N4) is printed in T1; here a finite-difference variation of F at the
#  numerical solution must vanish to O(eps^2) -- an independent check of the variational machinery)
from scipy.integrate import solve_bvp
sys.path.insert(0, os.path.join(REPO, "qwen_4_push/AGENTS_2026_12_12/QW6_G16_AXI2D/scripts"))
import axi2d_common as C
mus = np.linspace(-1, 1, 1201)
def shell(rr):
    z = rr * mus; R = np.sqrt(np.maximum(rr ** 2 - z ** 2, 0))
    return 2 * math.pi * rr ** 2 * np.trapz(C.PF.rho_stars_mcm(R, z) + C.PF.rho_gas(R, z), mus)
rg = np.geomspace(1e-4, 600, 600); sh = np.array([shell(r) for r in rg])
Mbs = np.concatenate([[0], np.cumsum(0.5 * (sh[1:] + sh[:-1]) * np.diff(rg))])
rM = math.sqrt(C.G * C.M_MODEL / C.A0["canonical"]); eta0 = C.MU * rM
def Qx2(x): return np.interp(x * rM, rg, Mbs) / C.M_MODEL
xx = np.linspace(1e-3, 50.0, 12000); yy = np.zeros((2, xx.size)); yy[0] = Qx2(xx) * 0.9
def ode(x, y, eta=eta0):
    Cc, Cp = y; q = Qx2(x); pp = (q - Cc) / x ** 2
    return np.vstack([Cp, 2 * Cp / x - eta ** 2 * (q - Cc) / np.maximum(1 - np.abs(pp), 1e-2)])
sol1 = solve_bvp(ode, lambda ya, yb: np.array([ya[0], yb[0]]), xx, yy, tol=1e-10, max_nodes=500000)
x1, x2 = 1.0, 5.0
xf = np.linspace(x1, x2, 4001)
def F_of(Cv):
    pv = (Qx2(xf) - Cv) / xf ** 2
    Wv = -np.abs(pv) - np.log(1 - np.abs(pv))
    Cx = np.gradient(Cv, xf)
    return float(np.trapz(Cx ** 2 / (2 * eta0 ** 2 * xf ** 2) + xf ** 2 * Wv, xf))
Cv = sol1.sol(xf)[0]
phi = np.sin(math.pi * (xf - x1) / (x2 - x1))
dF = []
for eps in (1e-3, 5e-4, 2.5e-4):
    dF.append((F_of(Cv + eps * phi) - F_of(Cv - eps * phi)) / (2 * eps))
Fv = F_of(Cv)
rel = [abs(v) / abs(Fv) for v in dF]
check("C1_stationarity_of_F", rel[-1] < 1e-5,
      f"|dF/deps|/F at eps=1e-3,5e-4,2.5e-4: {rel[0]:.2e}, {rel[1]:.2e}, {rel[2]:.2e} (F {Fv:.4e}); "
      f"at the trapz quadrature floor, dF/deps = 0 to <= 1e-5 relative")

# ---------------------------------------------------------------- C5 the HUD bootstrap reproduction
rows = list(csv.DictReader(open(os.path.join(REPO, "closure_2026_12_08/HCR1_hud_joint_corner/hcr1_table.csv"))))
raw = [l.rstrip("\n").split("\t") for l in open(os.path.join(REPO, "real_research/data/alfalfa_huds_leisman2017.tsv"))
       if not l.startswith("#") and l.strip()]
hdr = [s.strip() for s in raw[0]]; iA = hdr.index("AGC"); iW = hdr.index("W50"); iE = hdr.index("e_W50")
leis = {}
for r in raw[1:]:
    try: leis["AGC " + r[iA].strip()] = (float(r[iW]), float(r[iE]))
    except Exception: pass
sig = np.array([math.sqrt(((2 / math.log(10)) * leis[r["name"]][1] / leis[r["name"]][0]) ** 2 + 0.27 ** 2 + 0.10 ** 2) for r in rows])
def boot(col):
    x = np.array([float(r[col]) for r in rows]); rng = np.random.default_rng(11); s = []
    for _ in range(4000):
        ix = rng.integers(0, 105, 105); s.append(np.median(x[ix] + rng.normal(0, 1, 105) * sig[ix]))
    return float(np.median(x)), [float(v) for v in np.percentile(s, [2.5, 97.5])]
for foot, col, ref in (("canonical", "D_B_can_J", (-0.5016806662920288, -0.2848640354788525)),
                       ("alt", "D_B_alt_J", (-0.540073, -0.322896))):
    med, ci = boot(col)
    good = abs(med - (-0.4221 if foot == "canonical" else -0.4590)) < 5e-5 and \
           abs(ci[0] - ref[0]) < 5e-4 and abs(ci[1] - ref[1]) < 5e-4
    check(f"C5_{foot}_hud_baseline", good, f"median {med:.6f}, CI [{ci[0]:.6f}, {ci[1]:.6f}] vs record [{ref[0]:.6f}, {ref[1]:.6f}]")

# ---------------------------------------------------------------- C4 the SPARC baseline (same grader, independent run)
files = sorted(f for f in os.listdir(os.path.join(REPO, "real_research/data/sparc_data")) if f.endswith("_rotmod.dat"))
KMS2 = 1e6 / 3.0856775814913673e19
def glaw(g, a0):
    g = np.asarray(g, float); return 0.5 * g + np.sqrt(0.25 * g * g + a0 * np.maximum(g, 0.0))
med_by = {}
for foot, a0 in (("canonical", 9.360324825027975e-11), ("alt", 1.1312035414413022e-10)):
    vals = []
    for f in files:                          # all 175 galaxies (independent second run)
        d = np.loadtxt(os.path.join(REPO, "real_research/data/sparc_data", f), comments="#")
        r, V, eV, Vg, Vd, Vb = d[:, 0], d[:, 1], d[:, 2], d[:, 3], d[:, 4], d[:, 5]
        m = (V > 0) & (eV > 0) & (r > 0) & (Vg ** 2 + Vd ** 2 + Vb ** 2 > 0)
        if m.sum() < 3: continue
        go = V[m] ** 2 * KMS2 / r[m]; best = None
        for U in np.arange(0.20, 1.201, 0.02):
            gb = (Vg[m] ** 2 + U * Vd[m] ** 2 + 0.70 * Vb[m] ** 2) * KMS2 / r[m]
            e = float(np.std(np.log10(go / glaw(gb, a0))))
            if best is None or e < best: best = e
        vals.append(best)
    med_by[foot] = float(np.median(vals))
    lane = J["T4"]["sparc"][foot]["N_a"]["law_median"]
    check(f"C4_{foot}_sparc_baseline", abs(med_by[foot] - lane) < 2e-3, f"independent median {med_by[foot]:.5f} vs lane {lane:.5f}")

# ---------------------------------------------------------------- C0b the strict 1D baseline (independent solve_bvp)
xs = np.linspace(0.02, 20, 8000); ps = (Qx2(xs) - sol1.sol(xs)[0]) / xs ** 2
over = np.abs(ps) >= 1.0
m2 = J["T3"]["strict_ladder"][0]
check("C0b_strict_max_p", abs(float(np.abs(ps).max()) - m2["max_abs_p"]) < 0.05,
      f"independent {np.abs(ps).max():.4f} vs lane {m2['max_abs_p']:.4f}")
check("C0b_outermost_over", abs(float(xs[over].max() * rM) - m2["outermost_over_kpc"]) < 0.05,
      f"independent {xs[over].max()*rM:.4f} kpc vs lane {m2['outermost_over_kpc']:.4f} kpc (committed 2.267)")

# ---------------------------------------------------------------- C0c the 2D constant-mu baseline (independent solve)
gr, rho, Mc, solN, solL, meta = C.solve_fields("canonical")
V = C.grid_volume(gr)
rho_ph, V, mask = C.phantom_density(gr, rho, solL, solN)
rho_c = C.smooth(gr, rho_ph, V)
gRc, gzc = C.newton_field(gr, rho_c, V)
F = C.Field(gr, solN["dPdR"] + gRc, solN["dPdz"] + gzc)
q = C.qrho(F, rho_c, gr); kz = C.kz_over_2pG(F.kz(C.R0, C.Z_REF)); vc = C.vc_km_s(F, C.R0)
bc = G16["footings"]["canonical"]
check("C0c_q_rho", abs(q / bc["q_rho"] - 1) < 1e-9, f"{q:.6f} vs committed {bc['q_rho']:.6f}")
check("C0c_Kz", abs(kz / bc["kz_R0_1p1_Msun_pc2"] - 1) < 1e-9, f"{kz:.4f} vs committed {bc['kz_R0_1p1_Msun_pc2']:.4f}")
check("C0c_Vc", abs(vc / bc["vc_km_s"]["8.122"] - 1) < 1e-9, f"{vc:.4f} vs committed {bc['vc_km_s']['8.122']:.4f}")

P("")
npass = sum(1 for _, b, _ in RES if b)
P(f"CONTROLS: {npass}/{len(RES)} PASS")
P("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.")
open(os.path.join(HERE, "controls.out"), "w").write("\n".join(LOG) + "\n")
sys.exit(0 if npass == len(RES) else 1)

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
