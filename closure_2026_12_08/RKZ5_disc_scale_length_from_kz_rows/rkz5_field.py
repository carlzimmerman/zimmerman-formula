#!/usr/bin/env python3
"""RKZ5 field tables (RKZ5_CRITERIA.md section 2; controls C1, C2, C3 of section 4, and the halo route test of section 2).

Census family: MWH1's shape E (single exponential disc, Lian vertical profile), local stellar column Sigma0 = MWH1's
33.0628551 Msun/pc^2, R_d in 1.6 .. 3.2 kpc (8 values), two bulges never pooled: V = corner H3's Mb (Valenti),
Li = corner H1's Mb (Lian). Gas = McMillan 2017 (psr1_field.rho_gas). Amplitude A by MWH1's own rule per variant:
A = s1 x norm, s1 = M / 5.43e10, M = disc_mass("E", Sigma0, R_d) + Mb (mwh1_census.corner: M = M_disc + Mb_eff),
norm = Mg_mcm / Mg_shape on CFG514's grid (mwc1_common hook). The bulge mass is held at the corner's value for every
R_d (criteria section 2); MWH1's Valenti overlap subtraction is NOT recomputed per R_d (see README).

Fields per variant: Newton (N) and the exact AQUAL field (mu = x/(1+x), canonical and alt a0) through PSR1's solver on
Grid(2.0), extracted by RKZ3's extract() (same extent and file format as RKZ3). The predicted halo (LFL1 cautun20, four
M200) is built only if the density-derived baryon profile reproduces RKZ3's stored H tables on H3 at s = 1 within 0.5 %
in K_z(R, 1.1 kpc) at R = 4.5, 5, 6, 7, 8, 8.122, 9 kpc.

Blind: no K_z at z = 1.1 kpc is computed for any new variant beyond C1 (V_rd264 = H3 s = 1, at R0) and the halo test
(H3 s = 1). No chi-squared is computed. The rows file and RKZ4's folder are not opened.

  nice python3 -I -B rkz5_field.py      writes rkz5_fields/*.npz, rkz5_fields/manifest.json, rkz5_field.out
Single thread. kappa = 1/2 FITTED. Adopts nothing. A halo is a comparison model only.
"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[_v] = "1"
import sys
sys.dont_write_bytecode = True
import hashlib, importlib.util, json, time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
RKZ3_DIR = os.path.join(ROOT, "closure_2026_12_07", "RKZ3_vertical_bracket_settled_census")
MWH1_RUN = os.path.join(ROOT, "closure_2026_12_07", "MWH1_halo_free_mw_census", "run")
OUTD = os.path.join(HERE, "rkz5_fields")
LOG = []
T0 = time.time()


def P(*a):
    s = " ".join(str(x) for x in a)
    print(s, flush=True); LOG.append(s)


def load(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec); sys.modules[name] = mod; spec.loader.exec_module(mod)
    return mod


R3 = load("rkz3_field", os.path.join(RKZ3_DIR, "rkz3_field.py"))   # read-only; its main() is not called
PF, SH, MC = R3.PF, R3.SH, R3.MC
HIN = json.load(open(os.path.join(MWH1_RUN, "mwh1_inputs.json")))["census"]
SIGMA0 = HIN["H3"]["spec"]["Sigma0"]
assert SIGMA0 == HIN["H1"]["spec"]["Sigma0"] and HIN["H3"]["spec"]["disc"] == "E"
BULGES = (("V", "H3", "Valenti (corner H3)"), ("Li", "H1", "Lian (corner H1)"))
RDS = (1.6, 1.8, 2.0, 2.2, 2.4, 2.64, 2.9, 3.2)
PROD = 2.0
HALO_R = (4.5, 5.0, 6.0, 7.0, 8.0, 8.122, 9.0)
HALO_TOL = 0.005
CHECKS = []


def check(ok, msg):
    CHECKS.append((bool(ok), msg)); P(f"[{'PASS' if ok else 'FAIL'}] {msg}")


def tag_of(b, rd):
    return f"{b}_rd{int(round(rd * 100)):03d}"


def variant_density(Mb, rd):
    """MWH1's rule at R_d: f = make_comp("E", Sigma0, Mb, R_d); M = disc_mass("E", Sigma0, R_d) + Mb; s1 = M / 5.43e10;
    norm = Mg_mcm / Mg_shape (CFG514 grid); stars = s1 x norm x f; rho = stars + McMillan gas."""
    f = SH.make_comp("E", SIGMA0, Mb, rd)
    Md = SH.disc_mass("E", SIGMA0, Rd=rd)
    M = Md + Mb
    s1 = M / PF.MCM
    Mg_mcm = PF.cfg_grid_mass(PF.rho_stars_mcm); Mg_shape = PF.cfg_grid_mass(f)
    A = s1 * Mg_mcm / Mg_shape
    stars = lambda R, z, A=A, f=f: A * f(R, z)
    rho = lambda R, z, st=stars: st(R, z) + PF.rho_gas(R, z)
    return rho, stars, dict(A=A, s1=s1, norm=Mg_mcm / Mg_shape, Mg_mcm=Mg_mcm, Mg_shape=Mg_shape, M=M, M_disc=Md, Mb=Mb)


def density_baryon_profile(gr, solN):
    """The same baryon profile psr1_field.baryon_profile forms from an MWH1 tab, but from this variant's own Newton solve:
    the tab route is Vb^2(R) = Vc_P2(R)^2 - G M_NFW(R)/R on P2_R = 5..27 kpc, where Vc_P2 is CFG553's Pred.vc (in-plane
    circular speed at the first z cell centre); its baryon part is the Newtonian in-plane circular speed of the baryons.
    Here Vb^2 = R x (-g_R) of the Newton solve at the first z cell centre, linear in R to P2_R; then the identical
    accumulate / interpolate / r^3 core of baryon_profile (psr1_field.py lines 290-295)."""
    R2 = np.arange(5.0, 27.0 + 1e-9, 1.0)
    gR0 = solN["dPdR"][:, 0]                        # (km/s)^2/kpc: dPhi/dR, positive = pull toward the centre
    Vb2 = R2 * np.interp(R2, gr.Rc, gR0)
    Mb = np.maximum.accumulate(np.maximum(R2 * Vb2 / PF.G, 0.0))
    fun = lambda r: np.interp(np.asarray(r), R2, Mb, left=0.0, right=Mb[-1]) * np.where(np.asarray(r) < R2[0], (np.asarray(r) / R2[0]) ** 3, 1.0)
    return fun, R2, Vb2


def main():
    os.makedirs(OUTD, exist_ok=True)
    P("=" * 110)
    P("RKZ5 field tables: shape E census family (R_d x bulge), N and exact AQUAL (mu = x/(1+x)) both footings; halo only if its route test passes")
    P("kappa = 1/2 FITTED; footings never pooled; adopts nothing; blind: no K_z(R, 1.1 kpc) of a new variant, no chi-squared")
    P(f"Sigma0 = {SIGMA0!r} Msun/pc^2 (mwh1_inputs.json census H3/H1 spec); R0 {PF.R0} kpc; a0 canonical {PF.A0_SI['canonical']!r} / alt {PF.A0_SI['alt']!r} m/s^2")
    for b, c, lab in BULGES:
        P(f"bulge {b}: {lab}, Mb = {HIN[c]['spec']['Mb']!r} Msun (held for every R_d)")
    gr = PF.Grid(PROD)
    P("grid " + gr.desc())
    P(f"saved extent: R {gr.Rc[0]:.3f} .. first centre >= {R3.RHI} kpc; |z| {gr.zc[0]:.4f} .. first centre >= {R3.ZHI} kpc (RKZ3's extract)")
    P("=" * 110)
    man, TIMES, INFO = {}, [], {}

    def save(name, R, z, gR, gz, meta):
        path = os.path.join(OUTD, name)
        np.savez(path, R=R, z=z, g_R=gR, g_z=gz, meta=json.dumps(meta, default=float))
        man[name] = hashlib.sha256(open(path, "rb").read()).hexdigest()
        P(f"    wrote {name:<28} {gR.shape[0]} x {gR.shape[1]}  R {R[0]:.3f}..{R[-1]:.3f}  z {z[0]:.3f}..{z[-1]:.3f}  sha256 {man[name][:16]}")

    base_meta = dict(R0_kpc=PF.R0, z_sun_kpc=0.0, grid_level=PROD, Sigma0_Msun_pc2=SIGMA0, disc_shape="E (MWH1 mwh1_shapes.make_comp)",
                     units="R, z kpc; g_R, g_z m/s^2 signed (negative = toward centre / toward plane for z > 0)",
                     solver="psr1_field.py (PSR1 lane) Grid(2.0) / solve, imported read-only via rkz3_field.py",
                     gas="McMillan 2017 HI + H2 (psr1_field.rho_gas)")

    def solve_all(rho):
        Mc = gr.cell_mass(rho); out = {}
        t1 = time.time(); solN = PF.solve(gr, Mc); tN = time.time() - t1
        out["N"] = (R3.extract(gr, solN), dict(it=1, change=0.0, Mtot=solN["Mtot"]))
        tL = {}
        for foot in ("canonical", "alt"):
            t1 = time.time(); sol = PF.solve(gr, Mc, a0=PF.A0[foot]); tL[foot] = time.time() - t1
            out["L_" + foot] = (R3.extract(gr, sol), dict(it=sol["it"], change=sol["change"], Mtot=sol["Mtot"]))
            P(f"    [{foot}] AQUAL Picard it {sol['it']}, last change {sol['change']:.1e}, {tL[foot]:.1f} s; M_tot {sol['Mtot']:.4e}")
        P(f"    Newton {tN:.1f} s")
        TIMES.append((tN, tL["canonical"], tL["alt"]))
        return out, solN

    # ------------------------------------------------ variants
    RESULTS = {}
    _, _, cmH3 = R3.corner_density("H3", 1.0)
    for b, c, lab in BULGES:
        Mb = HIN[c]["spec"]["Mb"]
        for rd in RDS:
            v = tag_of(b, rd)
            rho, stars, cm = variant_density(Mb, rd)
            P(f"\n  variant {v}: R_d {rd} kpc, bulge {lab} Mb {Mb:.6e}; M = M_disc {cm['M_disc']:.6e} + Mb = {cm['M']:.6e}; "
              f"A = s1 x norm = {cm['s1']:.6f} x {cm['norm']:.6f} = {cm['A']:.6f}")
            if v == "V_rd264":
                check(abs(cm["A"] / cmH3["A"] - 1) < 1e-12 and abs(cm["M"] / HIN["H3"]["M"] - 1) < 1e-12,
                      f"V_rd264 amplitude A {cm['A']:.9f} vs RKZ3 corner H3 {cmH3['A']:.9f} ({cm['A'] / cmH3['A'] - 1:+.1e}); "
                      f"M {cm['M']:.6e} vs MWH1 H3 M {HIN['H3']['M']:.6e} ({cm['M'] / HIN['H3']['M'] - 1:+.1e})")
            if v == "Li_rd264":
                P(f"    (information) Li_rd264 M {cm['M']:.6e}: MWH1's H1 is shape L, M {HIN['H1']['M']:.6e}; Li_rd264 is a new variant, not a corner")
            col = R3.column_R0(stars)
            mstar = PF.cfg_grid_mass(stars)
            check(abs(col / SIGMA0 - 1) <= 0.01, f"C2 [{v}] stellar column at R0 (all z, stars incl. bulge) {col:.4f} vs {SIGMA0:.4f} ({col / SIGMA0 - 1:+.3e})")
            P(f"    stellar grid mass (CFG514 grid) {mstar:.6e} (= s1 x Mg_mcm {cm['s1'] * cm['Mg_mcm']:.6e})")
            out, solN = solve_all(rho)
            RESULTS[v] = dict(out=out, solN=solN, cm=cm, rd=rd, b=b, lab=lab, col=col, mstar=mstar)
            INFO[v] = dict(R_d=rd, bulge=b, Mb=Mb, A=cm["A"], s1=cm["s1"], norm=cm["norm"], M_stars=cm["M"], M_disc=cm["M_disc"],
                           stellar_grid_mass=mstar, stellar_column_R0=col)
            meta0 = dict(base_meta, census=v, R_d_kpc=rd, bulge=b, bulge_source=lab, bulge_Mb=Mb, amplitude_A=cm["A"], s1=cm["s1"],
                         norm=cm["norm"], stellar_mass_M=cm["M"], disc_mass=cm["M_disc"], stellar_grid_mass=mstar,
                         stellar_column_R0=col)
            (R, z, gRN, gzN), picN = out["N"]
            save(f"N__{v}.npz", R, z, gRN, gzN, dict(meta0, model="N", footing=None, a0_SI=None, picard=picN))
            for foot in ("canonical", "alt"):
                (R, z, gR, gz), pic = out["L_" + foot]
                save(f"L_{foot}__{v}.npz", R, z, gR, gz, dict(meta0, model="L", footing=foot, a0_SI=PF.A0_SI[foot], picard=pic))

    # ------------------------------------------------ C1
    P("\n--- C1: V_rd264 vs RKZ3's stored H3_s0 tables, g_z at R0, z 0.2 / 0.5 / 1.0 / 1.1 (line 1e-6 relative)")
    out = RESULTS["V_rd264"]["out"]
    for key in ("N", "L_canonical", "L_alt"):
        (R, z, gR, gz), _ = out[key]
        C = np.load(os.path.join(RKZ3_DIR, "rkz3_fields", f"{key}__H3_s0.npz"))
        worst, parts = 0.0, []
        for zq in (0.2, 0.5, 1.0, 1.1):
            a = R3.at(R, z, gR, gz, PF.R0, zq)[1]; bb = R3.at(C["R"], C["z"], C["g_R"], C["g_z"], PF.R0, zq)[1]
            d = a / bb - 1; worst = max(worst, abs(d)); parts.append(f"z {zq}: {d:+.2e}")
        check(worst <= 1e-6, f"C1 {key:<11} V_rd264 vs H3_s0: " + "; ".join(parts) + f" (max {worst:.2e})")

    # ------------------------------------------------ C3
    P("\n--- C3: psr1_grade.k0f's K0(f) (5 boxes, 3 loops; rkz3_field.flux_circ) on every L table (line 1 %)")
    for v, r in RESULTS.items():
        (R, z, gRN, gzN), _ = r["out"]["N"]
        for foot in ("canonical", "alt"):
            (_, _, gRL, gzL), _ = r["out"]["L_" + foot]
            fl, ci = R3.flux_circ(R, z, gRL, gzL, gRN, gzN, PF.A0_SI[foot])
            ok = max(abs(x) for x in fl) <= 0.01 and max(abs(x) for x in ci) < 0.01
            check(ok, f"C3 L {foot:9s} {v:8s} flux - 1: " + " ".join(f"{x * 100:+.3f}%" for x in fl)
                  + " | circ: " + " ".join(f"{x * 100:+.3f}%" for x in ci))

    # ------------------------------------------------ halo route test on H3 at s = 1 (= V_rd264, by C1)
    P("\n--- HALO ROUTE TEST: baryon profile from the variant's own Newton solve (density route) on H3 s = 1 (V_rd264),")
    P("    four H tables vs RKZ3's stored H_M*__H3_s0, K_z = -g_z at z = 1.1 kpc, R " + ", ".join(str(x) for x in HALO_R) + f" (line {HALO_TOL * 100:.1f} %)")
    r = RESULTS["V_rd264"]; (R, z, gRN, gzN), _ = r["out"]["N"]
    Mb_den, R2, Vb2 = density_baryon_profile(gr, r["solN"])
    dtab = json.load(open(os.path.join(MWH1_RUN, "tab_H3.json")))
    Mb_tab = PF.baryon_profile(dtab, "B1_s1")
    rr = np.array([1.0, 3.0, 5.0, 8.0, 10.0, 15.0, 20.0, 27.0])
    P("    (information) baryon profile M_b(<r) density route / tab route - 1 at r " + ", ".join(f"{x:g}" for x in rr) + ": "
      + " ".join(f"{a / bb - 1:+.4f}" for a, bb in zip(Mb_den(rr), Mb_tab(rr))))
    worst, rows = 0.0, []
    for M in PF.MASSES:
        name = f"H_M{M / 1e10:03.0f}"
        gRh, gzh = PF.add_sph(R, z, gRN, gzN, lambda q, M=M: PF.cautun_dm(M, PF.c200(M), Mb_den, q))
        C = np.load(os.path.join(RKZ3_DIR, "rkz3_fields", f"{name}__H3_s0.npz"))
        ds = []
        for Rq in HALO_R:
            a = -R3.at(R, z, gRh, gzh, Rq, 1.1)[1]; bb = -R3.at(C["R"], C["z"], C["g_R"], C["g_z"], Rq, 1.1)[1]
            ds.append(a / bb - 1)
        worst = max(worst, max(abs(x) for x in ds))
        rows.append(f"{name}: " + " ".join(f"{x * 100:+.3f}%" for x in ds))
        P(f"    {name}: K_z(R, 1.1) density route / stored - 1: " + " ".join(f"{x * 100:+.3f}%" for x in ds))
    halo_ok = worst <= HALO_TOL
    check(halo_ok, f"HALO route test on H3 s = 1: max |rel diff| in K_z(R, 1.1) over 4 M200 x 7 R = {worst * 100:.3f} % (line 0.5 %) -> "
          + ("halo tables BUILT for all sixteen variants" if halo_ok else "NO halo table built"))
    if halo_ok:
        P("\n--- halo tables (LFL1 cautun20 contracted NFW, dark mass from each variant's own density-route baryon profile)")
        for v, r in RESULTS.items():
            (R, z, gRN, gzN), _ = r["out"]["N"]
            Mb_v, _, _ = density_baryon_profile(gr, r["solN"])
            meta0 = dict(base_meta, census=v, R_d_kpc=r["rd"], bulge=r["b"], bulge_Mb=r["cm"]["Mb"], amplitude_A=r["cm"]["A"],
                         stellar_mass_M=r["cm"]["M"], stellar_grid_mass=r["mstar"], stellar_column_R0=r["col"])
            for M in PF.MASSES:
                name = f"H_M{M / 1e10:03.0f}"
                gRh, gzh = PF.add_sph(R, z, gRN, gzN, lambda q, M=M: PF.cautun_dm(M, PF.c200(M), Mb_v, q))
                save(f"{name}__{v}.npz", R, z, gRh, gzh, dict(meta0, model=name, footing=None, a0_SI=None, M200=M, picard=None,
                     halo="LFL1 cautun20 contracted NFW; baryon profile from this variant's own Newton solve (rkz5_field.density_baryon_profile)"))

    # ------------------------------------------------ information: in-plane circular speed at R0 (Newton, exact field)
    P("\n--- information (no word): in-plane circular speed at R0 (z = first cell), km/s: Newton / exact canonical / exact alt")
    for v, r in RESULTS.items():
        vs = []
        for key in ("N", "L_canonical", "L_alt"):
            (R, z, gR, gz), _ = r["out"][key]
            vs.append(np.sqrt(max(-R3.at(R, z, gR, gz, PF.R0, 0.0)[0], 0.0) * PF.R0 * PF.KPC_M) / 1e3)
        INFO[v]["Vc_R0_N_Lcan_Lalt_kms"] = vs
        P(f"    {v:8s} " + " / ".join(f"{x:.2f}" for x in vs))

    json.dump(dict(files=man, grid=gr.desc(), extent=dict(R_min=float(gr.Rc[0]), R_rule=f"first centre >= {R3.RHI}",
                                                           z_rule=f"first centre >= {R3.ZHI}, mirrored"),
                   Sigma0=SIGMA0, R_d_grid=RDS, bulges={b: HIN[c]["spec"]["Mb"] for b, c, _ in BULGES},
                   masses=PF.MASSES if halo_ok else None, halo_built=halo_ok, variants=INFO),
              open(os.path.join(OUTD, "manifest.json"), "w"), indent=1, default=float)
    tN = np.mean([x[0] for x in TIMES]); tc = np.mean([x[1] for x in TIMES]); ta = np.mean([x[2] for x in TIMES])
    P(f"\nper-solve time (mean of {len(TIMES)}): Newton {tN:.1f} s, AQUAL canonical {tc:.1f} s, alt {ta:.1f} s")
    nok = sum(c[0] for c in CHECKS)
    P(f"controls: {nok} / {len(CHECKS)} pass" + ("" if nok == len(CHECKS) else "; FAILED: " + " | ".join(c[1][:100] for c in CHECKS if not c[0])))
    P(f"{len(man)} tables written; run time {time.time() - T0:.0f} s")
    open(os.path.join(HERE, "rkz5_field.out"), "w").write("\n".join(LOG) + "\n")


if __name__ == "__main__":
    main()
