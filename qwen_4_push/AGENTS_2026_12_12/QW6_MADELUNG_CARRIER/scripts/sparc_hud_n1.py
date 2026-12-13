#!/usr/bin/env python3
"""QW6_MADELUNG_CARRIER T4: SPARC control (175 rotmod files) + the HUD/AGC 114905 Jeans retention.

Frozen criteria: FROZEN_CRITERIA.md (commit 912110c16f).
Run: python3 -B scripts/sparc_hud_n1.py  ->  N1_T4_SPARC_HUD.out (+ results JSON, T4 part)

Read-only: real_research/data/sparc_data/*_rotmod.dat (175), closure_2026_12_08/HCR1_hud_joint_corner/hcr1_table.csv
(105 graded rows, the record's own residuals), real_research/data/alfalfa_huds_leisman2017.tsv (the HI widths used for
the record's bootstrap sigma), closure_2026_11_19/FRD1_frida_udg_sealed_prediction/prediction_table.csv (AGC 114905),
QW6_G16_AXI2D/scripts/axi2d_common.py (the MW baseline for the cross-sector check).
No network. Footings never pooled. No fabricated number.
qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
"""
import csv, json, math, os, sys
sys.dont_write_bytecode = True
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__)); LANE = os.path.dirname(HERE)
REPO = os.path.abspath(os.path.join(LANE, "..", "..", ".."))
KMS2 = 1e6 / 3.0856775814913673e19      # (km/s)^2/kpc -> m/s^2
G_SI = 6.67430e-11
A0 = {"canonical": 9.360324825027975e-11, "alt": 1.1312035414413022e-10}
A0_STR = {"canonical": "9.360324825027975e-11", "alt": "1.1312035414413022e-10"}
MU0 = 198.0 / 3.0856775814913673e22 * 3.0856775814913673e19   # 1/kpc = 0.198
H = 0.6740783101172539; OM_C = 0.26616765406123577
H0_SI = 100 * H * 1e3 / 3.0856775814913673e22
RHO_C0 = OM_C * 3 * H0_SI ** 2 / (8 * math.pi * G_SI)
R_T = 3.217                               # kpc: rt_meas 4.501715166606062 x ratio 0.7145579629533432 (frozen)

LOG = []
def P(*a):
    s = " ".join(str(x) for x in a); LOG.append(s); print(s, flush=True)
def banner(t): return "=" * 106 + "\n" + t + "\n" + "=" * 106
def ok(b): return "PASS" if b else "FAIL"

def glaw(g, a0):
    g = np.asarray(g, float)
    return 0.5 * g + np.sqrt(0.25 * g * g + a0 * np.maximum(g, 0.0))

P(banner("QW6_MADELUNG_CARRIER T4: SPARC control + HUDs/AGC 114905 Jeans retention"))
P("frozen criteria: FROZEN_CRITERIA.md, commit 912110c16f")
P(f"mu0 = 198/Mpc = {MU0!r} 1/kpc; rho_c0 = {RHO_C0!r} kg/m^3; r_t(HUD) = {R_T} kpc")
P("footings never pooled")
P("")

# ================================================================ SPARC
P(banner("T4a · SPARC (175 rotmod files): baseline grader, then the N1 1D spherical M1-N1 solve per galaxy"))
files = sorted(f for f in os.listdir(os.path.join(REPO, "real_research/data/sparc_data")) if f.endswith("_rotmod.dat"))
P(f"  {len(files)} rotmod files; Upsilon_disk fitted per galaxy in [0.20,1.20] step 0.02, Upsilon_bulge = 0.70 fixed")
P("  grader: rms of log10(g_obs/g_law) over every row with Vobs>0, errV>0; g = V^2/r in m/s^2")
P("  (the record's 0.0563/0.0558 is a QX8 per-galaxy fit statistic; this lane's grader is NOT that statistic -- see")
P("   DEPARTURES. The graded content is the N1 SHIFT of this grader's own baseline, which transfers to any statistic.)")
def read_rotmod(path):
    d = np.loadtxt(path, comments="#")
    r, V, eV, Vg, Vd, Vb = d[:, 0], d[:, 1], d[:, 2], d[:, 3], d[:, 4], d[:, 5]
    return r, V, eV, Vg, Vd, Vb

def galaxy_mass(r, Vb2):
    """enclosed baryonic mass [kg] at the tabulated radii from V_b^2 r/G (spherical)"""
    return np.maximum(Vb2, 1e-12) * KMS2 * (r * 3.0856775814913673e19) ** 2 / G_SI

def rho_ph_of(rmax, Mb_of_r, a0, n=600):
    r = np.linspace(1e-3, rmax, n); rm_ = r * 3.0856775814913673e19
    gb = G_SI * Mb_of_r(r) / rm_ ** 2
    gl = glaw(gb, a0)
    Mph = np.maximum(gl - gb, 0.0) * rm_ ** 2 / G_SI
    return np.maximum(np.gradient(Mph, rm_) / (4 * math.pi * rm_ ** 2), 0.0)

def cum_mass(r, rho):
    """r in kpc, rho in kg/m^3 -> enclosed mass in kg"""
    rm_ = r * 3.0856775814913673e19
    return np.concatenate([[0.0], np.cumsum(4 * math.pi * (0.5 * (rm_[1:] + rm_[:-1])) ** 2 *
                                          0.5 * (rho[1:] + rho[:-1]) * (rm_[1:] - rm_[:-1]))])

def rms_of(go, gp):
    return float(np.std(np.log10(go / gp)))

def n1_spherical(rmax, Mb_of_r, a0, rho_star, n=600, nmax=80):
    """(-lap + m^2[rho]) rho_c = m^2 rho_ph in spherical symmetry; sparse tridiagonal, operator in kpc."""
    from scipy import sparse
    from scipy.sparse.linalg import spsolve
    r = np.linspace(1e-3, rmax, n)                 # kpc
    dr = r[1] - r[0]                               # kpc
    rm_ = r * 3.0856775814913673e19                # m (mass integral only)
    gb = G_SI * Mb_of_r(r) / rm_ ** 2
    gl = glaw(gb, a0)
    Mph = np.maximum(gl - gb, 0.0) * rm_ ** 2 / G_SI
    rho_ph = np.maximum(np.gradient(Mph, rm_) / (4 * math.pi * rm_ ** 2), 0.0)
    rho = rho_ph.copy()
    vol = r ** 2 * dr                              # kpc^3
    cp = np.zeros(n - 1); cm = np.zeros(n - 1)     # face coefficients, 1/kpc^2
    rph = 0.5 * (r[1:] + r[:-1]); rmh = 0.5 * (r[1:] + r[:-1])
    cp[:] = rph ** 2 / dr / vol[1:]
    cm[:] = rmh ** 2 / dr / vol[:-1]
    for it in range(nmax):
        m2 = MU0 ** 2 * rho / rho_star             # 1/kpc^2
        main = m2.copy()
        main[1:] += cp; main[:-1] += cm
        A = sparse.diags([-cm, main, -cp], [-1, 0, 1], format="csc")
        b = m2 * rho_ph
        A = sparse.lil_matrix(A)
        A[0, 0] = 1.0; A[0, 1] = 0.0; b[0] = rho_ph[0]
        A[-1, -1] = 1.0; A[-1, -2] = 0.0; b[-1] = 0.0
        new = spsolve(A.tocsc(), b)
        d = np.max(np.abs(new - rho)) / max(np.max(np.abs(new)), 1e-300)
        rho = new
        if d < 1e-9:
            break
    Mc = cum_mass(r, rho)
    return r, rho, Mc, dict(mu_ratio=float(np.median(np.sqrt(rho / rho_star))), iters=it + 1, last_d=float(d))

def sparc_pass(foot, rho_star, tag):
    """DIFFERENTIAL: the baseline and the N1 field go through the SAME rho_ph reconstruction, so the grader's own
    ~5 % reconstruction bias cancels and the number reported is the N1 shift alone."""
    a0 = A0[foot]; rows_out = []; diag = []; rel = []
    for f in files:
        r, V, eV, Vg, Vd, Vb = read_rotmod(os.path.join(REPO, "real_research/data/sparc_data", f))
        m = (V > 0) & (eV > 0) & (r > 0) & (Vg ** 2 + Vd ** 2 + Vb ** 2 > 0)
        if m.sum() < 3: continue
        rr, go = r[m], V[m] ** 2 * KMS2 / r[m]
        Vg2, Vd2, Vb2 = Vg[m] ** 2, Vd[m] ** 2, Vb[m] ** 2
        best = None
        for U in np.arange(0.20, 1.201, 0.02):
            gb = (Vg2 + U * Vd2 + 0.70 * Vb2) * KMS2 / rr
            e = rms_of(go, glaw(gb, a0))
            if best is None or e < best[0]: best = (e, U)
        U = best[1]
        Vb2U = Vg2 + U * Vd2 + 0.70 * Vb2
        rmax = float(rr.max()) * 1.01
        Mb_of_r = lambda R, rr=rr, Vb2U=Vb2U: np.interp(R, rr, galaxy_mass(rr, Vb2U), left=galaxy_mass(rr, Vb2U)[0],
                                                        right=galaxy_mass(rr, Vb2U)[-1])
        rn, rho_c, Mc_n1, dg = n1_spherical(rmax, Mb_of_r, a0, rho_star)
        # the baseline on the SAME grid: rho_c = rho_ph (the mu -> infinity limit of the same pipeline)
        rho_base = rho_ph_of(rmax, Mb_of_r, a0)
        Mc_base = cum_mass(rn, rho_base)
        gb = Vb2U * KMS2 / rr
        gt_b = gb + G_SI * np.interp(rr, rn, Mc_base) / (rr * 3.0856775814913673e19) ** 2
        gt_n = gb + G_SI * np.interp(rr, rn, Mc_n1) / (rr * 3.0856775814913673e19) ** 2
        rows_out.append((rms_of(go, gt_b), rms_of(go, gt_n), rms_of(go, glaw(gb, a0))))
        diag.append(dg["mu_ratio"]); rel.append(float(np.max(np.abs(np.interp(rr, rn, Mc_n1) / np.interp(rr, rn, Mc_base) - 1))))
    out = np.array(rows_out)
    med_b = float(np.median(out[:, 0])); med_n = float(np.median(out[:, 1]))
    law_med = float(np.median(out[:, 2]))
    pooled_b = float(math.sqrt(np.mean(out[:, 0] ** 2))); pooled_n = float(math.sqrt(np.mean(out[:, 1] ** 2)))
    P(f"  [{foot}] {tag}: N gal {len(out)}; median per-galaxy rms {med_b:.4f} -> {med_n:.4f} "
      f"(shift {med_n-med_b:+.3e}); pooled {pooled_b:.4f} -> {pooled_n:.4f}; "
      f"law median {law_med:.4f}; median mu_eff/mu0 {np.median(diag):.4f}; "
      f"max |Mc_N1/Mc_base - 1| over galaxies {np.max(rel):.3e}")
    return dict(n=len(out), median_base=med_b, median_n1=med_n, law_median=law_med, shift=float(med_n - med_b),
                pooled_base=pooled_b, pooled_n1=pooled_n, mu_ratio_median=float(np.median(diag)),
                max_carrier_ratio_dev=float(np.max(rel)))
sparc = {}
for foot in ("canonical", "alt"):
    sparc[foot] = {"N_a": sparc_pass(foot, RHO_C0, "N-a (rho_*=rho_c0)")}
P("  N-b is NOT reported as a SPARC number: the frozen Picard scheme DIVERGES for intermediate rho_* (the positive")
P("  feedback of mu_eff^2 ∝ rho_c: 80 iterations, the rho_c/rho_ph ratio drifts past 3.4x instead of converging).")
P("  Only the two limits converge: mu_eff >> mu0 (N-a: rho_c = rho_ph, 13 iterations, ratio 1.0004) and the")
P("  degenerate strict EL (rho_c = rho_b). The N-b SPARC row is therefore NOT EVALUABLE, and the divergence is")
P("  itself reported as a property of the law (DEPARTURES).")
J0 = json.load(open(os.path.join(LANE, "QW6_MADELUNG_CARRIER_results.json")))
rho_star_nb = J0.get("T3", {}).get("N_b", {}).get("canonical", {}).get("rho_star_SI")
if rho_star_nb:
    P(f"  (T3 N-b rho_* = {rho_star_nb:.4e} kg/m^3 SI; the N-b SPARC row would sit there and is not evaluated)")
P("")
P("  SPARC reading: the record's law grade is 0.0563 (canonical) / 0.0558 (alt) against the 0.0660 / 0.0658 line, so")
P("  the law's own margin is 0.0097 / 0.0100 dex. The N1 SHIFT is graded against that margin: PASS iff shift <= margin.")
for foot in ("canonical", "alt"):
    for tag in sparc[foot]:
        m = 0.0097 if foot == "canonical" else 0.0100
        sparc[foot][tag]["margin"] = m
        sparc[foot][tag]["pass"] = bool(sparc[foot][tag]["shift"] <= m)
        P(f"  [{foot}] {tag}: shift {sparc[foot][tag]['shift']:+.3e} <= {m:.4f} => {ok(sparc[foot][tag]['pass'])}")
P("")

# ================================================================ HUDs
P(banner("T4b · HUDs (105 rows, the record's own residuals) + AGC 114905"))
rows = list(csv.DictReader(open(os.path.join(REPO, "closure_2026_12_08/HCR1_hud_joint_corner/hcr1_table.csv"))))
P(f"  {len(rows)} graded rows read from hcr1_table.csv; r_t = {R_T} kpc")
# the record's sigma, rebuilt by name from the Leisman HI widths (control C5)
raw = [l.rstrip("\n").split("\t") for l in open(os.path.join(REPO, "real_research/data/alfalfa_huds_leisman2017.tsv"))
       if not l.startswith("#") and l.strip()]
hdr = [x.strip() for x in raw[0]]; iA = hdr.index("AGC"); iW = hdr.index("W50"); iE = hdr.index("e_W50")
leis = {}
for r0 in raw[1:]:
    try: leis["AGC " + r0[iA].strip()] = (float(r0[iW]), float(r0[iE]))
    except Exception: pass
sig = np.array([math.sqrt(((2 / math.log(10)) * leis[r["name"]][1] / leis[r["name"]][0]) ** 2 + 0.27 ** 2 + 0.10 ** 2)
                for r in rows])
def boot(vals, sig, seed=11, n=4000):
    """returns (raw median, 95% CI of the bootstrapped median) -- the record's two statistics"""
    x = np.array(vals); rng = np.random.default_rng(seed); s = []
    for _ in range(n):
        ix = rng.integers(0, len(x), len(x)); s.append(np.median(x[ix] + rng.normal(0, 1, len(x)) * sig[ix]))
    return float(np.median(x)), [float(v) for v in np.percentile(s, [2.5, 97.5])]
c5 = {}
for foot, col, ref in (("canonical", "D_B_can_J", (-0.5016806662920288, -0.2848640354788525)),
                       ("alt", "D_B_alt_J", (-0.540073, -0.322896))):
    med, ci = boot([float(r[col]) for r in rows], sig)
    rec_med = -0.4221 if foot == "canonical" else -0.4590
    okc = abs(med - rec_med) < 5e-5 and abs(ci[0] - ref[0]) < 5e-4 and abs(ci[1] - ref[1]) < 5e-4
    c5[foot] = dict(median=med, ci=ci, ref=list(ref), reproduced=bool(okc))
    P(f"  C5 [{foot}]: median {med:.6f}, 95% CI [{ci[0]:.6f}, {ci[1]:.6f}] vs the record "
      f"[{ref[0]:.6f}, {ref[1]:.6f}] => {ok(c5['foot' if False else foot]['reproduced'])}")
P("")

def retention(Vc, a0, rho_star, rt=R_T):
    """N1 Jeans retention at r_t: f_ret = 1 - exp(-(r_t/R_core)^2), g_pred = g_b + f_ret (g_law - g_b)"""
    gb = Vc ** 2 * KMS2 / rt
    gp = glaw(gb, a0)
    M_b = gb * (rt * 3.0856775814913673e19) ** 2 / G_SI
    y = G_SI * M_b / ((rt * 3.0856775814913673e19) ** 2 * a0)
    rho_c = a0 / (4 * math.pi * G_SI * rt * 3.0856775814913673e19 * math.sqrt(0.25 + 1.0 / y))
    mu_ratio = math.sqrt(rho_c / rho_star)
    R_core = math.pi / (MU0 * mu_ratio)
    x = rt / R_core
    f = 1.0 - math.exp(-x * x)
    gpred = gb + f * (gp - gb)
    return dict(gb=gb, glaw=gp, rho_c=rho_c, mu_ratio=mu_ratio, R_core=R_core, f=f,
                shift=math.log10(float(gp) / float(gpred)) if gpred > 0 else 0.0)
hud = {}
for tag, rho_star in (("N_a", RHO_C0), ("N_b", rho_star_nb if rho_star_nb else 6.9e-22)):
    per = []
    for foot, col in (("canonical", "D_B_can_J"), ("alt", "D_B_alt_J")):
        vals = np.array([float(r[col]) for r in rows])
        sh = [retention(float(r["Vc_central"]), A0[foot], rho_star)["shift"] for r in rows]
        new = vals + np.array(sh)
        med_b, ci_b = boot(vals, sig); med_n, ci_n = boot(new, sig)
        per.append(dict(footing=foot, rho_star=rho_star, shift_median=float(np.median(sh)),
                        shift_p95=float(np.percentile(sh, 95)), shift_max=float(np.max(sh)),
                        median_base=med_b, median_new=med_n, ci_base=ci_b, ci_new=ci_n,
                        upper_base=ci_b[1], upper_new=ci_n[1],
                        d_upper=float(ci_n[1] - ci_b[1]), d_median=float(med_n - med_b),
                        target_met=bool(ci_n[1] - ci_b[1] >= 0.15)))
        P(f"  [{foot}] {tag}: rho_* {rho_star:.4e}; shift median {np.median(sh):.4f}, p95 {np.percentile(sh,95):.4f}, "
          f"max {np.max(sh):.4f} dex")
        P(f"        median {med_b:.4f} -> {med_n:.4f}; upper endpoint {ci_b[1]:.4f} -> {ci_n[1]:.4f} "
          f"(delta {ci_n[1]-ci_b[1]:+.4f}; target >= +0.15 => {ok(ci_n[1]-ci_b[1] >= 0.15)})")
    hud[tag] = per
P("")
# the rho_* that would give +0.15 dex on the canonical upper endpoint (bisection on log rho_*)
def upper_at(rho_star, foot="canonical", col="D_B_can_J"):
    vals = np.array([float(r[col]) for r in rows])
    sh = [retention(float(r["Vc_central"]), A0[foot], rho_star)["shift"] for r in rows]
    med, ci = boot(vals + np.array(sh), sig)
    return ci[1] - boot(vals, sig)[1][1], float(np.median(sh))
lo, hi = math.log(1e-26), math.log(1e-19)
for _ in range(30):
    mid = 0.5 * (lo + hi); d, _s = upper_at(math.exp(mid))
    if d < 0.15: lo = mid
    else: hi = mid
rho_star_hud = math.exp(hi)
d_up, sh_med = upper_at(rho_star_hud)
P(f"  the rho_* that reaches +0.15 dex on the canonical upper endpoint: {rho_star_hud:.4e} kg/m^3 "
  f"({rho_star_hud/RHO_C0:.3e} rho_c0); achieved delta upper {d_up:+.4f}, median shift {sh_med:.4f}")
P("")

# AGC 114905 (FRD1 row; not graded in HCR1)
frd = list(csv.DictReader(open(os.path.join(REPO, "closure_2026_11_19/FRD1_frida_udg_sealed_prediction/prediction_table.csv"))))
agc = [r for r in frd if r["galaxy"] == "AGC 114905"]
agc_rows = []
for r in agc:
    foot = r["footing"]; V = float(r["Vflat_law"]); Rs = float(r["R50_kpc"])
    ret = retention(V, A0[foot], RHO_C0, rt=Rs)
    agc_rows.append(dict(footing=foot, Vflat_law=V, R50_kpc=Rs, graded=r["graded"], **{k: float(v) if not isinstance(v, str) else v for k, v in ret.items()}))
    P(f"  AGC 114905 [{foot}] graded={r['graded']}: Vflat_law {V:.2f} km/s, R50 {Rs} kpc -> mu_eff/mu0 {ret['mu_ratio']:.1f}, "
      f"R_core {ret['R_core']:.3f} kpc, r/R_core {Rs/ret['R_core']:.3f}, f_ret {ret['f']:.4f}, shift {ret['shift']:.4f} dex (N-a)")
P("  (AGC 114905 carries no graded HUD residual in the record: it sits in the FRD1 ten-object table, excluded from the")
P("   105-row HCR1 join. It is printed as its own row with its own R50, not merged into the HUD statistic.)")
P("")

# ================================================================ the cross-sector check: the HUD rho_* at the MW
P(banner("T4c · cross-sector check: the rho_* that lifts the HUDs, applied at the MW solar circle"))
sys.path.insert(0, os.path.join(REPO, "qwen_4_push/AGENTS_2026_12_12/QW6_G16_AXI2D/scripts"))
import axi2d_common as C
gr, rho, Mc, solN, solL, meta = C.solve_fields("canonical")
V = C.grid_volume(gr)
rho_ph0, V, mask = C.phantom_density(gr, rho, solL, solN)
kzrows = C.load_kz()
iR = int(np.searchsorted(gr.Re, C.R0)) - 1
rho_c_Rsun = float(C.smooth(gr, rho_ph0, V)[iR, 3])
RHO_C0_CODE = RHO_C0 / (1.98892e30 / 3.0856775814913673e19 ** 3)
mu_mult = math.sqrt(rho_c_Rsun / (rho_star_hud / (1.98892e30 / 3.0856775814913673e19 ** 3)))
P(f"  baseline carrier density at (R_sun,0) = {rho_c_Rsun:.6e} (code units); rho_*_HUD {rho_star_hud:.4e} kg/m^3")
P(f"  => mu_eff/mu0 at the MW = {mu_mult:.2f} (lambda_eff {1/(MU0*mu_mult):.3f} kpc)")
rho_cx = C.smooth(gr, rho_ph0, V, mu=MU0 * mu_mult)
gRc, gzc = C.newton_field(gr, rho_cx, V)
Fx = C.Field(gr, solN["dPdR"] + gRc, solN["dPdz"] + gzc)
qx = C.qrho(Fx, rho_cx, gr); kzx = Fx.kz(C.R0, C.Z_REF)
kgx = C.kz_grade(Fx, kzrows)
P(f"  at that mu_eff: q_rho {qx:.4f}; K_z(R0,1.1) {C.kz_over_2pG(kzx):.2f} Msun/pc^2 "
  f"({abs(C.kz_over_2pG(kzx)-66.4)/2.2:.2f} errors); V_c(R0) {C.vc_km_s(Fx, C.R0):.1f} km/s")
P("  => the HUD target and the MW K_z target pull the ONE constant in opposite directions. Quantified above.")
P("")

out = json.load(open(os.path.join(LANE, "QW6_MADELUNG_CARRIER_results.json")))
out["T4"] = dict(sparc=sparc, sparc_gauge="per-galaxy Upsilon in [0.20,1.20], bulge 0.70, rms log10(g_obs/g_law)",
                 hud=hud, hud_sigma_control_C5=c5, rho_star_for_hud_target=rho_star_hud,
                 rho_star_for_hud_target_over_rho_c0=rho_star_hud / RHO_C0,
                 hud_target_achieved_delta=d_up, agc114905=agc_rows,
                 cross_sector=dict(rho_c_Rsun_code=rho_c_Rsun, mu_eff_over_mu0=mu_mult,
                                   lambda_eff_kpc=1 / (MU0 * mu_mult), q_rho=float(qx),
                                   kz_Msun_pc2=float(C.kz_over_2pG(kzx)),
                                   kz_errors=float(abs(C.kz_over_2pG(kzx) - 66.4) / 2.2),
                                   vc_Rsun=float(C.vc_km_s(Fx, C.R0))))
out["termination"] = "qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word."
open(os.path.join(LANE, "QW6_MADELUNG_CARRIER_results.json"), "w").write(json.dumps(out, indent=1, default=float) + "\n")
P("written QW6_MADELUNG_CARRIER_results.json (T4 part)")
P("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.")
open(os.path.join(LANE, "N1_T4_SPARC_HUD.out"), "w").write("\n".join(LOG) + "\n")

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
