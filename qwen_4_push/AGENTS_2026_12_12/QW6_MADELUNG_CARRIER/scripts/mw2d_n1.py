#!/usr/bin/env python3
"""QW6_MADELUNG_CARRIER T3: the MW 2D re-test with mu_eff.

Frozen criteria: FROZEN_CRITERIA.md (commit 912110c16f).
Run: python3 -B scripts/mw2d_n1.py  ->  N1_T3_MW.out  (+ results JSON, T3 part)

Read-only imports: QW6_G16_AXI2D/scripts/axi2d_common.py (PSR1 McMillan baryons + solver + grades), the committed
QW6_G16_AXI2D_results.json (the constant-mu baseline control C0c), astra_63_push/THEORY.md (N1)-(N5).
M1-N1 is N3's linearised low-pass with N1's local stiffness (a reading, not the record's EL: T1b settles that).
No network. Footings never pooled. No fabricated number.
qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
"""
import json, math, os, sys, time
sys.dont_write_bytecode = True
import numpy as np
from scipy import sparse
from scipy.sparse.linalg import splu

HERE = os.path.dirname(os.path.abspath(__file__)); LANE = os.path.dirname(HERE)
REPO = os.path.abspath(os.path.join(LANE, "..", "..", ".."))
sys.path.insert(0, os.path.join(REPO, "qwen_4_push/AGENTS_2026_12_12/QW6_G16_AXI2D/scripts"))
import axi2d_common as C

LOG = []
def P(*a):
    s = " ".join(str(x) for x in a); LOG.append(s); print(s, flush=True)
def banner(t): return "=" * 108 + "\n" + t + "\n" + "=" * 108
def ok(b): return "PASS" if b else "FAIL"

T0 = time.time()
MU0 = C.MU                                   # 1/kpc
H = 0.6740783101172539
OM_C = 0.26616765406123577
MPC_KPC = 3.0856775814913673e19
G_SI = 6.67430e-11                        # SI (axi2d_common.G is PSR1's kpc/Msun constant, NOT SI)
H0_SI = 100 * H * 1e3 / 3.0856775814913673e22
RHO_C0 = OM_C * 3 * H0_SI ** 2 / (8 * math.pi * G_SI)   # kg/m^3 (SI, for cross-checks with T1/T2)
RHO_C0_CODE = None                        # Msun/kpc^3, set after axi2d_common is imported (the grid's own units)
P(banner("QW6_MADELUNG_CARRIER T3: the MW 2D re-test with mu_eff^2 = mu0^2 rho_c/rho_*"))
P("frozen criteria: FROZEN_CRITERIA.md, commit 912110c16f")
P(f"mu0 = 198/Mpc = {MU0!r} 1/kpc (lambda0 = {1/MU0:.5f} kpc); rho_c0 = {RHO_C0!r} kg/m^3; R_sun = {C.R0} kpc")
P("footings never pooled: canonical / alt a0 printed separately")
P("")

# ---------------------------------------------------------------- the M1-N1 fixed point
def smooth_var(gr, rho_ph, V, m2):
    """(-lap + m2[cell]) rho_c = m2[cell] rho_ph, finite volume, Neumann symmetry, Dirichlet outer faces."""
    oneR = np.ones_like(gr.AR); oneZ = np.ones_like(gr.AZ)
    A, bR, bZ = gr.matrix(oneR, oneZ, np.ones(gr.nz), np.ones(gr.nR))
    D = sparse.diags((m2 * V).ravel()) - A
    rhs = (m2 * V * rho_ph).ravel()
    return splu(D.tocsc()).solve(rhs).reshape(gr.nR, gr.nz)

def fixed_point(gr, rho_ph, V, rho_star, nmax=40, tol=1e-6):
    """mu_eff^2[rho] = mu0^2 rho/rho_* ; start from rho_c = rho_ph."""
    rho = rho_ph.copy()
    hist = []
    m2 = (MU0 ** 2) * rho / rho_star
    for it in range(1, nmax + 1):
        rho_new = smooth_var(gr, rho_ph, V, m2)
        d = float(np.max(np.abs(rho_new - rho)) / np.max(np.abs(rho_new)))
        hist.append(d)
        rho = rho_new
        m2 = (MU0 ** 2) * rho / rho_star
        if d < tol:
            break
    return rho, m2, hist

def grade(gr, rho_ph, rho_c, solN, kzrows, foot):
    gRc, gzc = C.newton_field(gr, rho_c, V)
    F = C.Field(gr, solN["dPdR"] + gRc, solN["dPdz"] + gzc)
    q = C.qrho(F, rho_c, gr)
    kz11 = F.kz(C.R0, C.Z_REF)
    kg = C.kz_grade(F, kzrows)
    vcs = {str(r): C.vc_km_s(F, r) for r in (8.122, 20, 30, 40, 50, 60)}
    dg = C.desi_grade(F, foot)
    return dict(q_rho=float(q), kz_R0_1p1_ms2=float(kz11),
                kz_R0_1p1_Msun_pc2=float(C.kz_over_2pG(kz11)),
                kz_errors=float(abs(C.kz_over_2pG(kz11) - 66.4) / 2.2),
                kz_curve={str(z): float(F.kz(C.R0, z)) for z in (0.2, 0.5, 1.0, 1.1, 1.5, 2.0)},
                kz_grade=kg, vc_km_s=vcs,
                M80_over_1e11=float(dg["M80"] / 1e11), M80_sigma=float(dg["M80_sigma"]),
                A_star=float(dg["A_star"]), chi2dof=float(dg["chi2dof"])), F

def gate_row(g):
    band = C.LFL1_BANDS[foot_cur][8.122]
    g3d = (band[0] - 5.0) <= g["vc_km_s"]["8.122"] <= (band[1] + 5.0)
    return dict(G1_q_rho_ge_0p70=bool(g["q_rho"] >= 0.70), G1_band=bool(0.80 <= g["q_rho"] <= 1.00),
                G2_kz_within_2=bool(g["kz_errors"] <= 2.0), G3d_vc_in_band=bool(g3d),
                K3_kill_q_rho=bool(g["q_rho"] < 0.70), K2_kill_vc=bool(not g3d))

# ---------------------------------------------------------------- load the fields
gr, rho, Mc, solN, solLc, meta = C.solve_fields("canonical")
V = C.grid_volume(gr)
rho_ph0, V, mask = C.phantom_density(gr, rho, solLc, solN)
kzrows = C.load_kz()
iR = int(np.searchsorted(gr.Re, C.R0)) - 1
jR = int(np.searchsorted(gr.ze, C.R0)) - 1
dR0 = float(gr.dR[iR]); dz11 = float(gr.dz[int(np.searchsorted(gr.ze, 1.1)) - 1])
P(f"grid f=2.0: {gr.nR} x {gr.nz} cells; dR at R0 {dR0:.4f} kpc; dz at z=1.1 {dz11:.4f} kpc; "
  f"outer faces {gr.Re[-1]:.0f}/{gr.ze[-1]:.0f} kpc")
MSUN_SI = 1.98892e30; KPC_M = 3.0856775814913673e19
RHO_C0_CODE = RHO_C0 / (MSUN_SI / KPC_M ** 3)   # Msun/kpc^3, exact conversion of the SI rho_c0 (grid units)
P(f"the grid's density unit is Msun/kpc^3 (PSR1's units: kpc, Msun, km/s); rho_c0 = {RHO_C0_CODE!r} Msun/kpc^3")
P(f"  (1 Msun/kpc^3 = {MSUN_SI/KPC_M**3:.6e} kg/m^3 => {RHO_C0_CODE*MSUN_SI/KPC_M**3:.6e} kg/m^3, "
  f"the T1/T2 value {RHO_C0:.6e}; PSR1's own RHO_CRIT x Omega_c = {OM_C*C.PF.RHO_CRIT:.4f} Msun/kpc^3, same to its H0)")
P(f"K_z table: {len(kzrows)} Bovy & Rix rows")
P("")

res = json.load(open(os.path.join(LANE, "QW6_MADELUNG_CARRIER_results.json")))
base_committed = json.load(open(os.path.join(REPO, "qwen_4_push/AGENTS_2026_12_12/QW6_G16_AXI2D/QW6_G16_AXI2D_results.json")))

# ---------------------------------------------------------------- A. baseline constant mu (control C0c)
P(banner("A · control C0c: the constant-mu0 M1 baseline (the committed lane's numbers must COMPILE)"))
base = {}
for foot in ("canonical", "alt"):
    foot_cur = foot
    solLf = C.PF.solve(gr, Mc, a0=C.A0[foot])
    rho_ph, _, _ = C.phantom_density(gr, rho, solLf, solN)
    rho_c = C.smooth(gr, rho_ph, V)
    g, F = grade(gr, rho_ph, rho_c, solN, kzrows, foot)
    bc = base_committed["footings"][foot]
    d = dict(q=abs(g["q_rho"] / bc["q_rho"] - 1),
             kz=abs(g["kz_R0_1p1_Msun_pc2"] / bc["kz_R0_1p1_Msun_pc2"] - 1),
             vc=abs(g["vc_km_s"]["8.122"] / bc["vc_km_s"]["8.122"] - 1))
    base[foot] = dict(graded=g, dev=d, compiled=bool(max(d.values()) < 0.02))
    P(f"[{foot}] q_rho {g['q_rho']:.4f} (committed {bc['q_rho']:.4f}, dev {d['q']:.2e}); "
      f"K_z(1.1) {g['kz_R0_1p1_Msun_pc2']:.2f} (committed {bc['kz_R0_1p1_Msun_pc2']:.2f}, dev {d['kz']:.2e}); "
      f"V_c(R0) {g['vc_km_s']['8.122']:.1f} (committed {bc['vc_km_s']['8.122']:.1f}, dev {d['vc']:.2e}) => "
      f"COMPILES {ok(max(d.values()) < 0.02)}")
res["T3"] = dict(constants=dict(mu0_per_kpc=MU0, rho_c0=RHO_C0, grid=f"{gr.nR}x{gr.nz}", dR0_kpc=dR0, dz11_kpc=dz11),
                 control_C0c={f: dict(graded=base[f]["graded"], dev=base[f]["dev"], compiled=base[f]["compiled"])
                              for f in base})
P("")

# ---------------------------------------------------------------- B. N1 with rho_* = rho_c0 (N-a, primary)
P(banner("B · N1 N-a (rho_* = rho_c0, the cosmic-mean normalisation, no new scale)"))
na = {}
for foot in ("canonical", "alt"):
    foot_cur = foot
    solLf = C.PF.solve(gr, Mc, a0=C.A0[foot])
    rho_ph, _, _ = C.phantom_density(gr, rho, solLf, solN)
    t = time.time()
    rho_c, m2, hist = fixed_point(gr, rho_ph, V, RHO_C0_CODE)
    mu_ratio = math.sqrt(float(np.median(rho_c[3:-3, 3:-3])) / RHO_C0_CODE)
    lam_eff = 1.0 / (MU0 * mu_ratio)
    g, F = grade(gr, rho_ph, rho_c, solN, kzrows, foot)
    row = gate_row(g)
    na[foot] = dict(graded=g, gates=row, iterations=len(hist), final_resid=hist[-1],
                    mu_eff_over_mu0_Rsun=float(math.sqrt(float(rho_c[iR, 3]) / RHO_C0_CODE)),
                    mu_eff_over_mu0_2p3=float(math.sqrt(float(rho_c[int(np.searchsorted(gr.Re, 2.3)) - 1, 3]) / RHO_C0_CODE)),
                    lambda_eff_kpc_Rsun=float(1.0 / (MU0 * math.sqrt(float(rho_c[iR, 3]) / RHO_C0_CODE))),
                    seconds=round(time.time() - t, 1))
    P(f"[{foot}] fixed point: {len(hist)} iters, final rel change {hist[-1]:.2e}; "
      f"mu_eff/mu0 at (R_sun,0) {na[foot]['mu_eff_over_mu0_Rsun']:.1f} -> lambda_eff {na[foot]['lambda_eff_kpc_Rsun']:.4f} kpc "
      f"(grid dR {dR0:.4f}, dz {dz11:.4f} kpc)")
    P(f"        q_rho {g['q_rho']:.4f} (kill <0.70 {row['K3_kill_q_rho']}); V_c(R0) {g['vc_km_s']['8.122']:.1f} "
      f"(in band {row['G3d_vc_in_band']}); K_z(1.1) {g['kz_R0_1p1_Msun_pc2']:.2f} ({g['kz_errors']:.2f} errors); "
      f"chi2 E1 {g['kz_grade']['chi2_E1']:.1f}; M80 {g['M80_over_1e11']:.3f}e11 ({g['M80_sigma']:+.2f}s); A* {g['A_star']:.4f}")
    P(f"        T3 gates: q_rho>=0.70 {ok(row['G1_q_rho_ge_0p70'])}; K_z<=2err {ok(row['G2_kz_within_2'])}; "
      f"V_c in band {ok(row['G3d_vc_in_band'])}; {na[foot]['seconds']} s")
res["T3"]["N_a"] = na
P("")

# ---------------------------------------------------------------- C. N1 with rho_* = rho_c(R_sun) (N-b, diagnostic)
P(banner("C · N1 N-b (rho_* = rho_c(R_sun), the solar-circle re-calibration; DIAGNOSTIC, no word)"))
nb = {}
for foot in ("canonical", "alt"):
    foot_cur = foot
    solLf = C.PF.solve(gr, Mc, a0=C.A0[foot])
    rho_ph, _, _ = C.phantom_density(gr, rho, solLf, solN)
    rho_star = float(rho_ph[iR, 3])          # start: the phantom at the solar circle
    outer = []
    for k in range(6):
        rho_c, m2, hist = fixed_point(gr, rho_ph, V, rho_star)
        new = float(rho_c[iR, 3])
        outer.append(dict(rho_star=rho_star, rho_c_Rsun=new, iters=len(hist), resid=hist[-1]))
        if abs(new / rho_star - 1) < 1e-4:
            break
        rho_star = new
    g, F = grade(gr, rho_ph, rho_c, solN, kzrows, foot)
    row = gate_row(g)
    nb[foot] = dict(graded=g, gates=row, outer=outer, rho_star=rho_star,
                    rho_star_SI=rho_star * MSUN_SI / KPC_M ** 3,
                    mu_eff_over_mu0_Rsun=float(math.sqrt(float(rho_c[iR, 3]) / rho_star)),
                    rho_star_over_rho_c0=float(rho_star / RHO_C0_CODE))
    P(f"[{foot}] rho_* settles at {rho_star:.4e} Msun/kpc^3 = {rho_star/RHO_C0_CODE:.3e} rho_c0 after {len(outer)} outer steps; "
      f"mu_eff/mu0(R_sun) = {nb[foot]['mu_eff_over_mu0_Rsun']:.3f}")
    P(f"        q_rho {g['q_rho']:.4f} (kill {row['K3_kill_q_rho']}); V_c(R0) {g['vc_km_s']['8.122']:.1f} "
      f"(in band {row['G3d_vc_in_band']}); K_z(1.1) {g['kz_R0_1p1_Msun_pc2']:.2f} ({g['kz_errors']:.2f} errors)")
    P(f"        mu_eff/mu0 at 2.3 kpc = {math.sqrt(float(rho_c[int(np.searchsorted(gr.Re, 2.3)) - 1, 3]) / rho_star):.2f} "
      f"(the inner-MW boost the law delivers)")
res["T3"]["N_b"] = nb
P("")

# ---------------------------------------------------------------- D. the mu_eff ladder (canonical) and the required intervals
P(banner("D · the mu_eff ladder (constant mu_eff, canonical): which mu_eff does each MW demand need?"))
foot_cur = "canonical"
solLf = C.PF.solve(gr, Mc, a0=C.A0[foot_cur])
rho_ph, _, _ = C.phantom_density(gr, rho, solLf, solN)
ladder = []
for mult in (0.3, 0.5, 0.7, 1.0, 1.4, 2.0, 3.0, 5.0, 10.0, 30.0):
    rho_c = C.smooth(gr, rho_ph, V, mu=MU0 * mult)
    g, F = grade(gr, rho_ph, rho_c, solN, kzrows, foot_cur)
    row = gate_row(g)
    ladder.append(dict(mu_eff_over_mu0=mult, graded=g, gates=row))
    P(f"  mu_eff/mu0 {mult:<5.2f}  q_rho {g['q_rho']:.4f}  V_c(R0) {g['vc_km_s']['8.122']:6.1f}  "
      f"K_z(1.1) {g['kz_R0_1p1_Msun_pc2']:6.2f} ({g['kz_errors']:5.2f} err)  chi2E1 {g['kz_grade']['chi2_E1']:6.1f}  "
      f"M80 {g['M80_over_1e11']:.3f}  A* {g['A_star']:.3f}  | q_rho>=0.70 {row['G1_q_rho_ge_0p70']} "
      f"Kz {row['G2_kz_within_2']} Vc {row['G3d_vc_in_band']}")
def interval(key, thr):
    hit = [r["mu_eff_over_mu0"] for r in ladder if r["gates"][key] == thr]
    return [min(hit), max(hit)] if hit else None
iv_q = [r["mu_eff_over_mu0"] for r in ladder if r["gates"]["G1_q_rho_ge_0p70"]]
iv_kz = [r["mu_eff_over_mu0"] for r in ladder if r["gates"]["G2_kz_within_2"]]
iv_vc = [r["mu_eff_over_mu0"] for r in ladder if r["gates"]["G3d_vc_in_band"]]
P("")
P(f"  required mu_eff/mu0 intervals (the ladder's own grid): q_rho >= 0.70: {iv_q if iv_q else 'NONE ON THE GRID'}")
P(f"                                                        K_z <= 2 errors: {iv_kz if iv_kz else 'NONE'}")
P(f"                                                        V_c in band +-5: {iv_vc if iv_vc else 'NONE'}")
P("  the N1 law gives ONE mu_eff at the solar-circle carrier density (the q_rho points differ by <= 1.5 in rho_c, i.e.")
P("  a factor <= 1.22 in mu_eff). The three demands are read against that single value below.")
res["T3"]["ladder"] = ladder
res["T3"]["ladder_intervals"] = dict(q_rho=iv_q, kz=iv_kz, vc=iv_vc)
P("")

# ---------------------------------------------------------------- E. the strict 1D admissibility ladder
P(banner("E · M2: the strict 1D EL, (N4) with eta -> eta_eff, a constant-mu ladder (which mu_eff would admissibility need?)"))
mus = np.linspace(-1, 1, 1201)
def shell(rr):
    z = rr * mus; R = np.sqrt(np.maximum(rr ** 2 - z ** 2, 0))
    return 2 * math.pi * rr ** 2 * np.trapz(C.PF.rho_stars_mcm(R, z) + C.PF.rho_gas(R, z), mus)
rg = np.geomspace(1e-4, 600, 600); sh = np.array([shell(r) for r in rg])
Mbs = np.concatenate([[0], np.cumsum(0.5 * (sh[1:] + sh[:-1]) * np.diff(rg))])
rM = math.sqrt(C.G * C.M_MODEL / C.A0["canonical"])
def Qx2(x): return np.interp(x * rM, rg, Mbs) / C.M_MODEL
from scipy.integrate import solve_bvp
xx = np.linspace(1e-3, 50.0, 12000)
strict = []
for mult in (1.0, 2.0, 5.0, 10.0, 30.0, 100.0):
    eta = MU0 * mult * rM
    yy = np.zeros((2, xx.size)); yy[0] = Qx2(xx) * 0.9
    def ode1(x, y, eta=eta):
        Cc, Cp = y; q = Qx2(x); pp = (q - Cc) / x ** 2
        return np.vstack([Cp, 2 * Cp / x - eta ** 2 * (q - Cc) / np.maximum(1 - np.abs(pp), 1e-2)])
    sol1 = solve_bvp(ode1, lambda ya, yb: np.array([ya[0], yb[0]]), xx, yy, tol=1e-8, max_nodes=500000)
    xs = np.linspace(0.02, 20, 8000); Cs = sol1.sol(xs)[0]; ps = (Qx2(xs) - Cs) / xs ** 2
    over = np.abs(ps) >= 1.0
    strict.append(dict(mu_eff_over_mu0=mult, status=int(sol1.status),
                       max_abs_p=float(np.abs(ps).max()),
                       n_over=int(over.sum()), n_nodes=int(xs.size),
                       outermost_over_x=float(xs[over].max()) if over.any() else None,
                       outermost_over_kpc=float(xs[over].max() * rM) if over.any() else None))
    s = strict[-1]
    P(f"  mu_eff/mu0 {mult:<5.1f}  solve status {s['status']}  |p|max {s['max_abs_p']:8.3f}  "
      f"|p|>=1 at {s['n_over']:4d}/{s['n_nodes']} nodes  outermost {s['outermost_over_kpc']} kpc => "
      f"admissible {ok(s['max_abs_p'] < 1.0)}")
P("  the N1 EL itself is degenerate (T1b: p = 0 forced), so admissibility under the literal N1 functional is trivially")
P("  satisfied -- with no dark mass. The ladder above is the record's (N4)/(N5) form with eta -> eta_eff, i.e. reading B.")
res["T3"]["strict_ladder"] = strict
P("")

# ---------------------------------------------------------------- F. the degenerate branch's V_c (baryons only)
P(banner("F · the degenerate N1 branch (p = 0, rho_c = rho_b): the baryon-only V_c at R_sun"))
Fb = C.Field(gr, solN["dPdR"], solN["dPdz"])
vb = {str(r): C.vc_km_s(Fb, r) for r in (8.122, 20, 30, 40, 50, 60)}
P("  V_c from the baryons alone (km/s): " + " / ".join(f"{r} {v:.1f}" for r, v in vb.items()))
P(f"  against the LFL1 canonical band {C.LFL1_BANDS['canonical'][8.122]} at R0 -> the degenerate branch is "
  f"{C.LFL1_BANDS['canonical'][8.122][0]-vb['8.122']:.1f} km/s below the band floor")
res["T3"]["degenerate_branch_vc_baryons_only"] = vb
P("")

# ---------------------------------------------------------------- verdict rows
P(banner("T3 · verdict rows (per footing, never pooled)"))
def t3_word(row, extra_kill=None):
    kills = [k for k in ("K1_kill_p", "K2_kill_vc", "K3_kill_q_rho") if row.get(k)]
    if extra_kill: kills.append(extra_kill)
    fails = [k for k in ("G1_q_rho_ge_0p70", "G2_kz_within_2", "G3d_vc_in_band") if not row[k]]
    if kills: return "NO-GO", kills
    if fails: return "FAIL", fails
    return "PASS", []
def strict_at(mult):
    """the strict reading-B ladder row nearest the realised mu_eff (|p|max is monotone in mu_eff)"""
    row = min(strict, key=lambda r: abs(r["mu_eff_over_mu0"] - mult))
    return row
for foot in ("canonical", "alt"):
    for tag, d in (("N-a", na[foot]), ("N-b", nb[foot])):
        mu_rs = d["mu_eff_over_mu0_Rsun"]
        st = strict_at(mu_rs)
        d["gates"]["K1_kill_p"] = bool(tag == "N-b" and st["max_abs_p"] >= 1.0)
        d["strict_at_Rsun"] = dict(mu_eff_over_mu0=st["mu_eff_over_mu0"], max_abs_p=st["max_abs_p"],
                                   outermost_over_kpc=st["outermost_over_kpc"], K1=bool(d["gates"]["K1_kill_p"]))
        w, why = t3_word(d["gates"])
        P(f"  [{foot}] {tag}: q_rho {d['graded']['q_rho']:.4f}; V_c(R0) {d['graded']['vc_km_s']['8.122']:.1f}; "
          f"K_z(1.1) {d['graded']['kz_R0_1p1_Msun_pc2']:.2f} ({d['graded']['kz_errors']:.2f} err); "
          f"strict |p|max at mu_eff/mu0 {st['mu_eff_over_mu0']:.2f} = {st['max_abs_p']:.2f} => {w} {why}")
        d["word"] = w; d["why"] = why
kz1 = strict[0]
P(f"  strict reading B at mu_eff = mu0: |p|max {kz1['max_abs_p']:.3f}, outermost |p|>=1 {kz1['outermost_over_kpc']} kpc "
  f"(the committed lane's 2.267 kpc / 12.67 reproduced => control C0b {ok(abs(kz1['outermost_over_kpc']-2.267)<0.05 and abs(kz1['max_abs_p']-12.67)/12.67<0.02)})")
res["T3"]["control_C0b"] = dict(max_abs_p=kz1["max_abs_p"], outermost_kpc=kz1["outermost_over_kpc"],
                                reproduced=bool(abs(kz1["outermost_over_kpc"] - 2.267) < 0.05 and
                                                abs(kz1["max_abs_p"] - 12.67) / 12.67 < 0.02))
res["T3"]["seconds"] = round(time.time() - T0, 1)
out["termination"] = "qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word."
open(os.path.join(LANE, "QW6_MADELUNG_CARRIER_results.json"), "w").write(json.dumps(res, indent=1, default=float) + "\n")
P("")
P(f"written QW6_MADELUNG_CARRIER_results.json (T3 part); {time.time()-T0:.1f} s")
P("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.")
open(os.path.join(LANE, "N1_T3_MW.out"), "w").write("\n".join(LOG) + "\n")

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
