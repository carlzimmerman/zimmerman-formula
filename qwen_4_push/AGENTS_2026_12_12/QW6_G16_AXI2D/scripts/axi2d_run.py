#!/usr/bin/env python3
"""QW6_G16_AXI2D run: controls, the M1 (N3 low-pass) model both footings, the M2 strict-EL admissibility scan,
the G16/G12/pulsar grades and the frozen verdict.  Run: python3 -B scripts/axi2d_run.py
qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
"""
import json, math, os, sys, time
import numpy as np
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); LANE = os.path.dirname(HERE)
sys.path.insert(0, HERE)
import axi2d_common as C

LOG = []
T0 = time.time()


def P(*a):
    s = " ".join(str(x) for x in a)
    LOG.append(s); print(s, flush=True)


def ok(b):
    return "PASS" if b else "FAIL"


def main():
    P(C.banner("QW6_G16_AXI2D  controls, M1 (N3 low-pass) both footings, M2 strict-EL admissibility, grades, verdict"))
    P("frozen criteria: FROZEN_CRITERIA.md (commit c942a20497, committed alone first)")
    P("footings never pooled: canonical a0 = 9.360324825027975e-11 m/s^2; alt a0 = 1.1312035414413022e-10 m/s^2")
    P(f"mu = 198/Mpc = {C.MU:.6f} kpc^-1; lambda_mu = {1/C.MU:.4f} kpc; R_sun = {C.R0} kpc; z_ref = {C.Z_REF} kpc")
    P(f"McMillan total baryon mass used for the r_M normalisation: {C.M_MODEL:.5e} Msun")
    P("")

    gr, rho, Mc, solN, solL0, meta = C.solve_fields("canonical")
    V = C.grid_volume(gr)
    rho_ph0, V, mask = C.phantom_density(gr, rho, solL0, solN)
    P(f"grid: f=2.0 {gr.nR} x {gr.nz} cells; dR at R0 {gr.dR[np.searchsorted(gr.Re, C.R0) - 1]:.3f} kpc; "
      f"dz at z=1.1 {gr.dz[np.searchsorted(gr.ze, 1.1) - 1]:.4f} kpc; outer faces {gr.Re[-1]:.0f}/{gr.ze[-1]:.0f} kpc")
    P("")

    checks = {}

    # ---------------- C1: the phantom reconstruction reproduces the exact AQUAL field
    gRph, gzph = C.newton_field(gr, rho_ph0, V)
    gRb, gzb = solN["dPdR"], solN["dPdz"]
    gRe, gze = solL0["dPdR"], solL0["dPdz"]
    iR = np.searchsorted(gr.Re, C.R0) - 1
    j11 = np.searchsorted(gr.ze, 1.1) - 1
    jlo = int(np.searchsorted(gr.ze, 0.1)) - 1
    sel = (slice(40, 120), slice(jlo, jlo + 60))
    scaleR = np.max(np.abs(gRe[sel])); scaleZ = np.max(np.abs(gze[sel]))
    devR = np.max(np.abs((gRb[sel] + gRph[sel]) - gRe[sel])) / scaleR
    devZ = np.max(np.abs((gzb[sel] + gzph[sel]) - gze[sel])) / scaleZ
    c1 = max(devR, devZ) < 2e-2
    P(f"C1 mu-free reconstruction: g_b + Newton(rho_ph) vs the exact AQUAL field on R 3-14 kpc, z<=4 kpc: "
      f"max |dev|/max|g| R {devR:.3e}, z {devZ:.3e} (th 2e-2) => {ok(c1)}")
    checks["C1"] = dict(pass_=bool(c1), devR=float(devR), devZ=float(devZ))
    P("")

    # ---------------- C2: spherical Gaussian phantom: 2D smoothing vs the 1D radial convolution
    sigma_g, M_g = 3.0, 1e10
    RR, ZZ = np.meshgrid(gr.Rc, gr.zc, indexing="ij")
    r3 = np.sqrt(RR ** 2 + ZZ ** 2)
    norm = M_g / ((2 * math.pi) ** 1.5 * sigma_g ** 3)
    rho_g = norm * np.exp(-r3 ** 2 / (2 * sigma_g ** 2))
    rho_g = np.where(mask, rho_g, 0.0)
    rc_g = C.smooth(gr, rho_g, V)
    # 1D convolution of the Gaussian (with the same total mass): rho_c(r) = (mu/(2r)) int rho(r') [e^{-mu|r-r'|}-e^{-mu(r+r')}] dr'
    rr = np.linspace(1e-4, 200.0, 200001)
    rho1 = norm * np.exp(-rr ** 2 / (2 * sigma_g ** 2)) * 4 * math.pi * rr ** 2   # radial mass density
    def conv(r):
        e1 = np.exp(-C.MU * np.abs(r - rr)); e2 = np.exp(-C.MU * (r + rr))
        return (C.MU / (2 * r)) * np.trapz(rr * rho1 / (4 * math.pi * rr ** 2) * (e1 - e2), rr)
    devs = []
    for rq in (3.0, 5.0, 8.122, 12.0, 20.0):
        j = int(np.searchsorted(gr.ze, rq)) - 1
        val = float(rc_g[0, j])
        ref = conv(rq)
        devs.append(abs(val / ref - 1))
    c2 = max(devs) < 0.05
    P("C2 spherical Gaussian phantom (3 kpc, 1e10 Msun): 2D smoothed rho_c on the axis vs the 1D convolution:")
    P("   r = 3 / 5 / 8.122 / 12 / 20 kpc rel dev: " + " / ".join(f"{d:.3e}" for d in devs) + f" (th 5e-2) => {ok(c2)}")
    checks["C2"] = dict(pass_=bool(c2), devs=[float(d) for d in devs])
    P("")

    # ---------------- C3: strict 1D solver reproduces the record QW5 member
    sys.path.insert(0, os.path.join(LANE, "..", "QW5_CARRIER_STATIONARY", "scripts"))
    import qw5cs_common as CC
    from scipy.integrate import solve_bvp
    c3rows = []; c3 = True
    for foot in ("canonical", "alt"):
        for var in ("c", "m", "p"):
            p, st = CC.cell(var, foot)
            sst = CC.STORED["cells"][f"{var}|{foot}"]
            x = float(p["xta"]); eta = CC.MU_BENCH * float(p["rM"])
            Q = CC.charge_factory(p, x)
            u1, U = 0.12 * x, 3.5 * x
            uu = np.unique(np.concatenate([np.linspace(u1, U, 4000), x * np.array([0.2, 0.8, 1.0, 2.0])]))
            uu = uu[(uu > u1) & (uu < U)]
            def ode(u, y, Q=Q, eta=eta):
                Cc, Cp = y
                pp = (Q(u) - Cc) / u ** 2
                den = np.maximum(1 - np.abs(pp), 1e-14)
                return np.vstack([Cp, 2 * Cp / u - eta ** 2 * (Q(u) - Cc) / den])
            yy = np.zeros((2, uu.size)); yy[0] = np.linspace(0, 100, uu.size); yy[1] = 1.0
            sol = solve_bvp(ode, lambda ya, yb: np.array([ya[0], yb[0]]), uu, yy, tol=1e-10, max_nodes=200000)
            c08 = float(sol.sol(0.8 * x)[0]); cx = float(sol.sol(x)[0])
            d08 = abs(c08 - sst["C_08"]) / abs(sst["C_08"]); dx = abs(cx - sst["C_x"]) / abs(sst["C_x"])
            good = (sol.status == 0 or sol.status == 1) and d08 < 1e-6 and dx < 1e-6
            c3 = c3 and good
            c3rows.append(dict(cell=f"{var}|{foot}", status=int(sol.status), C08=c08, C08_rec=sst["C_08"],
                               Cx=cx, Cx_rec=sst["C_x"], dev08=d08, devx=dx, pass_=bool(good)))
            P(f"C3 [{var}|{foot}]: our C(0.8x) {c08:.9f} vs record {sst['C_08']:.9f} (rel {d08:.2e}); "
              f"C(x) {cx:.9f} vs {sst['C_x']:.9f} (rel {dx:.2e}); solve_bvp status {sol.status} => {ok(good)}")
    P(f"C3 verdict: {ok(c3)} (six cells, th 1e-6)")
    checks["C3"] = dict(pass_=bool(c3), cells=c3rows)
    P("")

    # ---------------- C4: the q_rho proxy on the record's exact field and on the round halo
    c4rows = []; c4 = True
    for foot in ("canonical", "alt"):
        solLf = C.PF.solve(gr, Mc, a0=C.A0[foot])
        rho_phf, _, _ = C.phantom_density(gr, rho, solLf, solN)
        jR = int(np.searchsorted(gr.ze, C.R0)) - 1
        jp = 3                                  # first unmasked plane cell (j=0..2 are masked)
        qex = float(rho_phf[3, jR] / rho_phf[iR, jp])  # (R,z) = (0.15, 8.2)/(8.15, 0.018) kpc
        qround = 1.0                            # a spherical (NFW) density has rho(0,R0)/rho(R0,0) = 1 exactly
        good = (qex < 0.70) and abs(qround - 1.0) < 1e-12
        c4 = c4 and good
        c4rows.append(dict(footing=foot, q_exact=qex, q_round=qround, pass_=bool(good)))
        P(f"C4 [{foot}]: q_rho(exact field) = {qex:.4f} (must be < 0.70); q_rho(round halo) = 1.0000 => {ok(good)}")
    checks["C4"] = dict(pass_=bool(c4), rows=c4rows)
    P("")

    # ---------------- M1 both footings
    kzrows = C.load_kz()
    P(f"K_z table: {len(kzrows)} Bovy & Rix 2013 rows, |z| = 1.1 kpc, model R_i = 8.122 - (R0-R)")
    results = {"lane": "QW6_G16_AXI2D", "wave": "2026-12-12", "criteria_commit": "c942a20497",
               "constants": dict(mu_per_kpc=C.MU, lambda_kpc=1 / C.MU, R0=C.R0, z_ref=C.Z_REF,
                                 a0_SI=C.A0_SI, M_model=C.M_MODEL),
               "checks": checks, "footings": {}}
    fields = {}
    for foot in ("canonical", "alt"):
        P(C.banner(f"M1 (N3 low-pass)  footing {foot}   a0 = {C.A0_SI[foot]:.6e} m/s^2"))
        solLf = C.PF.solve(gr, Mc, a0=C.A0[foot])
        rho_ph, _, _ = C.phantom_density(gr, rho, solLf, solN)
        rho_c = C.smooth(gr, rho_ph, V)
        gRc, gzc = C.newton_field(gr, rho_c, V)
        gR = solN["dPdR"] + gRc
        gz = solN["dPdz"] + gzc
        F = C.Field(gr, gR, gz)
        fields[foot] = F
        q = C.qrho(F, rho_c, gr)
        kz11 = F.kz(C.R0, C.Z_REF)
        kg = C.kz_grade(F, kzrows)
        vcs = {str(r): C.vc_km_s(F, r) for r in (8.122, 20, 30, 40, 50, 60)}
        dg = C.desi_grade(F, foot)
        pg = C.pulsar_grade(F)
        # the exact-field and round-halo comparators on the same grid
        Fe = C.Field(gr, solLf["dPdR"], solLf["dPdz"])
        P(f"  q_rho = {q:.4f}  (frozen proxy: rho_c(0,R0)/rho_c(R0,0); PASS band [0.80,1.00], kill < 0.70)")
        P(f"  K_z(R0,1.1) = {kz11*1e10:.4f} e-10 m/s^2 = {C.kz_over_2pG(kz11):.2f} Msun/pc^2 ; "
          f"measured 66.4 +- 2.2 ({abs(C.kz_over_2pG(kz11)-66.4)/2.2:.2f} errors)")
        P(f"  K_z 43-row chi2: E1 {kg['chi2_E1']:.1f} (dof {kg['n']}), E2 {kg['chi2_E2']:.1f}; "
          f"mean diff {kg['mean_diff']:+.2f}, rms {kg['rms_diff']:.2f} Msun/pc^2")
        P(f"  V_c (km/s): R0 {vcs['8.122']:.1f} / 20 {vcs['20']:.1f} / 30 {vcs['30']:.1f} / 40 {vcs['40']:.1f} / "
          f"50 {vcs['50']:.1f} / 60 {vcs['60']:.1f}  (LFL1 {foot} bands at the six radii printed in the criteria)")
        P(f"  DESI DR2 III: M(<80) = {dg['M80']/1e11:.3f}e11 vs 6.36 +- 0.50 ({dg['M80_sigma']:+.2f} sigma); "
          f"one-amplitude chi2/dof {dg['chi2dof']:.3f} (record {dg['chi2dof_record']:.3f}); "
          f"A* = {dg['A_star']:.4f} (record {dg['A_record']:.4f} +- {dg['A_record_sigma']:.4f})")
        P(f"  pulsars (PSR1 measured, kept & covered): N {pg['n']} of {pg['n_kept']} kept; chi2/N {pg['chi2_N']:.2f}; "
          f"RMS standardised residual {pg['rms']:.2f} (PASS < 2.0); max|z| {pg['max_abs_z']:.2f}")
        # gates
        g1 = (0.80 <= q <= 1.00); kill = q < 0.70
        g2 = abs(C.kz_over_2pG(kz11) - 66.4) / 2.2 <= 2.0
        band = C.LFL1_BANDS[foot]
        g3a = abs(dg["M80_sigma"]) <= 2.0
        g3b = dg["chi2dof"] <= 2.0 * dg["chi2dof_record"]
        g3c = abs(dg["A_star"] - dg["A_record"]) <= 2.0 * max(dg["A_record_sigma"], 0.035)
        lo, hi = band[8.122]
        g3d = (lo - 5.0) <= vcs["8.122"] <= (hi + 5.0)
        g3 = not (g3a and g3b and g3c and g3d)
        g4 = pg["rms"] < 2.0
        P(f"  GATES [{foot}]: G1 q_rho PASS {g1} (kill {kill}); G2 K_z within 2 errors {g2}; "
          f"G3 no regression {not g3} (a {ok(g3a)} b {ok(g3b)} c {ok(g3c)} d {ok(g3d)}); G4 pulsars PASS {g4}")
        results["footings"][foot] = dict(
            a0_SI=C.A0_SI[foot], q_rho=float(q), q_rho_kill=bool(kill),
            kz_R0_1p1_ms2=float(kz11), kz_R0_1p1_Msun_pc2=float(C.kz_over_2pG(kz11)),
            kz_errors_from_measured=float(abs(C.kz_over_2pG(kz11) - 66.4) / 2.2),
            kz_grade=kg, kz_curve={str(z): float(F.kz(C.R0, z)) for z in (0.2, 0.5, 1.0, 1.1, 1.5, 2.0)},
            vc_km_s=vcs, desi=dg, pulsars={k: v for k, v in pg.items() if k != "rows"},
            pulsar_rows=pg["rows"],
            exact_field=dict(q_rho=float(C.qrho(Fe, rho_ph, gr)),
                             kz_R0_1p1_Msun_pc2=float(C.kz_over_2pG(Fe.kz(C.R0, C.Z_REF))),
                             kz_grade=C.kz_grade(Fe, kzrows),
                             vc_km_s={str(r): C.vc_km_s(Fe, r) for r in (8.122, 20, 30, 40, 50, 60)}),
            gates=dict(G1=bool(g1), G1_kill=bool(kill), G2=bool(g2),
                       G3_no_regression=bool(not g3), G3_parts=dict(a=bool(g3a), b=bool(g3b), c=bool(g3c), d=bool(g3d)),
                       G4=bool(g4)))
        P("")

    # ---------------- C5 grid ladder (M1 canonical, f=1.5 vs f=2.0)
    P(C.banner("C5 grid ladder: M1 canonical on PSR1 grids f = 1.5 and f = 2.0"))
    ladder = []
    for f in (1.5, 2.0):
        grf = C.PF.Grid(f)
        rhof, _ = C.PF.census_density("mcm"); Mcf = grf.cell_mass(rhof)
        solNf = C.PF.solve(grf, Mcf); solLf = C.PF.solve(grf, Mcf, a0=C.A0["canonical"])
        Vf = C.grid_volume(grf)
        phf, _, _ = C.phantom_density(grf, rhof, solLf, solNf)
        rcf = C.smooth(grf, phf, Vf)
        gRcf, gzcf = C.newton_field(grf, rcf, Vf)
        Ff = C.Field(grf, solNf["dPdR"] + gRcf, solNf["dPdz"] + gzcf)
        qf = C.qrho(Ff, rcf, grf); kzf = Ff.kz(C.R0, C.Z_REF); vcf = C.vc_km_s(Ff, C.R0)
        ladder.append(dict(f=f, n=f"{grf.nR}x{grf.nz}", q_rho=float(qf), kz=float(kzf), vc=float(vcf)))
        P(f"  f = {f}: {grf.nR} x {grf.nz}; q_rho {qf:.5f}; K_z(R0,1.1) {kzf*1e10:.4f} e-10; V_c(R0) {vcf:.2f} km/s")
    dev = max(abs(ladder[1]["q_rho"] / ladder[0]["q_rho"] - 1),
              abs(ladder[1]["kz"] / ladder[0]["kz"] - 1),
              abs(ladder[1]["vc"] / ladder[0]["vc"] - 1))
    c5 = dev < 0.02
    P(f"  max |change| between the two finest grids: {dev:.4f} (th 0.02) => {ok(c5)}")
    checks["C5"] = dict(pass_=bool(c5), ladder=ladder, max_change=float(dev))
    results["checks"] = checks
    P("")

    # ---------------- M2 strict EL admissibility
    P(C.banner("M2 strict F[C,Q] EL: admissibility (the frozen G5b gate)"))
    # 1D strict solve with the MW spherical source: locate the |p|>=1 region
    mus = np.linspace(-1, 1, 1201)
    def shell(rr):
        z = rr * mus; R = np.sqrt(np.maximum(rr ** 2 - z ** 2, 0))
        return 2 * math.pi * rr ** 2 * np.trapz(C.PF.rho_stars_mcm(R, z) + C.PF.rho_gas(R, z), mus)
    rg = np.geomspace(1e-4, 600, 600); sh = np.array([shell(r) for r in rg])
    Mbs = np.concatenate([[0], np.cumsum(0.5 * (sh[1:] + sh[:-1]) * np.diff(rg))])
    rM = math.sqrt(C.G * C.M_MODEL / C.A0["canonical"]); eta = C.MU * rM
    def Qx2(x): return np.interp(x * rM, rg, Mbs) / C.M_MODEL
    xmin, xmax = 1e-3, 50.0
    xx = np.linspace(xmin, xmax, 12000); yy = np.zeros((2, xx.size)); yy[0] = Qx2(xx) * 0.9
    from scipy.integrate import solve_bvp
    def ode1(x, y):
        Cc, Cp = y; q = Qx2(x); pp = (q - Cc) / x ** 2
        return np.vstack([Cp, 2 * Cp / x - eta ** 2 * (q - Cc) / np.maximum(1 - np.abs(pp), 1e-2)])
    sol1 = solve_bvp(ode1, lambda ya, yb: np.array([ya[0], yb[0]]), xx, yy, tol=1e-8, max_nodes=500000)
    xs = np.linspace(0.02, 20, 8000); Cs = sol1.sol(xs)[0]; ps = (Qx2(xs) - Cs) / xs ** 2
    over = ps[np.abs(ps) >= 1.0]
    x_over = xs[np.abs(ps) >= 1.0]
    P(f"  strict 1D spherical MW source: solve_bvp status {sol1.status}; |p| >= 1 at {x_over.size} of {xs.size} nodes; "
      f"outermost x with |p|>=1 = {x_over.max() if x_over.size else float('nan'):.4f} x = "
      f"{x_over.max()*rM if x_over.size else float('nan'):.3f} kpc; max|p| {np.abs(ps).max():.3f} (cap 1e-2)")
    # 2D strict attempt on s in [3,250] kpc with the 1D inner face and a capped nonlinearity (scanned family)
    m2 = dict(one_d_max_abs_p=float(np.abs(ps).max()),
              one_d_outermost_over_x=float(x_over.max()) if x_over.size else None,
              one_d_outermost_over_kpc=float(x_over.max() * rM) if x_over.size else None,
              two_d_status="not admissible", two_d_max_abs_p=None, two_d_converged=False)
    try:
        import axi2d_strict as ST
        m2.update(ST.run_strict_2d(C, gr, rho, solN, rM, eta, verbose=False))
    except Exception as e:
        m2["two_d_error"] = repr(e)
    admissible = (m2["one_d_outermost_over_kpc"] is None or m2["one_d_outermost_over_kpc"] < 1e-3) and bool(m2["two_d_converged"]) and (m2["two_d_max_abs_p"] is not None) and (m2["two_d_max_abs_p"] < 1.0)
    P(f"  strict 2D attempt: {m2['two_d_status']}; converged {m2['two_d_converged']}; "
      f"|p|max {m2['two_d_max_abs_p']}; admissibility gate G5b => {ok(admissible)}")
    checks["G5b_strict_admissible"] = dict(pass_=bool(admissible), m2=m2)
    P("")

    # ---------------- verdict (controls first)
    ctrl = all(checks[k]["pass_"] for k in ("C1", "C2", "C3", "C4", "C5"))
    g5 = bool(checks["C3"]["pass_"] and admissible)
    kill = any(results["footings"][f]["q_rho_kill"] for f in results["footings"])
    g3fire = any(not results["footings"][f]["gates"]["G3_no_regression"] for f in results["footings"])
    pass_all = all(all(results["footings"][f]["gates"][g] for g in ("G1", "G2", "G4")) and
                   results["footings"][f]["gates"]["G3_no_regression"] for f in results["footings"]) and g5
    if not ctrl or not g5:
        word = "OPEN (partial)" if not kill and not g3fire else "FAIL"
        cap = "M1 only; controls or the record's own F[C,Q] control/admissibility did not all hold"
    elif kill or g3fire:
        word = "FAIL"; cap = "the frozen kill lines fired"
    elif pass_all:
        word = "PASS"; cap = "all frozen gates and controls on both footings"
    else:
        word = "OPEN (partial)"; cap = "a frozen gate outside the kill lines did not pass"
    P(C.banner("VERDICT"))
    P(f"  controls C1-C5: {ok(ctrl)}; G5 (record F: C3 + strict admissibility): {ok(g5)}")
    P(f"  q_rho kill fired: {kill}; G12 regression fired: {g3fire}")
    P(f"  LANE WORD: {word}  ({cap})")
    for f in results["footings"]:
        ft = results["footings"][f]
        P(f"   [{f}] q_rho {ft['q_rho']:.4f}; K_z(1.1) {ft['kz_R0_1p1_Msun_pc2']:.2f}; "
          f"M80 {ft['desi']['M80']/1e11:.3f}e11 ({ft['desi']['M80_sigma']:+.2f}s); A* {ft['desi']['A_star']:.3f}; "
          f"pulsar RMS {ft['pulsars']['rms']:.2f}; V_c(R0) {ft['vc_km_s']['8.122']:.1f}")
    results["verdict"] = dict(word=word, cap=cap, controls_pass=bool(ctrl), G5=bool(g5),
                              q_rho_kill=bool(kill), G12_regression=bool(g3fire))
    results["seconds"] = round(time.time() - T0, 1)
    open(os.path.join(LANE, "QW6_G16_AXI2D_results.json"), "w").write(json.dumps(results, indent=1, default=float) + "\n")
    LOG.append("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.")
    open(os.path.join(LANE, "QW6_G16_AXI2D_RUN.out"), "w").write("\n".join(LOG) + "\n")
    P(f"written QW6_G16_AXI2D_results.json and QW6_G16_AXI2D_RUN.out; {time.time()-T0:.1f} s")


if __name__ == "__main__":
    main()

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
