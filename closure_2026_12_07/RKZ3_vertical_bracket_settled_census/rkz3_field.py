#!/usr/bin/env python3
"""RKZ3 field tables (RKZ3_CRITERIA.md sections 2 and 4). Newton and the exact AQUAL field (mu = x/(1+x), both footings,
never pooled) on MWH1's three corners H1, H2, H3, each at three local stellar columns (disc stars x s, s = 1 - 2.10/33.06,
1, 1 + 2.10/33.06; bulge and gas unchanged), plus LFL1's predicted halo (four M200) on each variant's baryons with the
dark mass built from the corner's own s = 1 tab; plus PSR1's McMillan row `mcm` (N, L) at the same extent (for C4).

Solver, grid, density pieces and halo functions: PSR1's psr1_field.py, imported read-only (production grid f = 2).
Blind: no vertical force at z = 1.1 kpc at the solar radius is computed or printed for the new variants.

  nice python3 -I -B rkz3_field.py      writes rkz3_fields/*.npz, rkz3_fields/manifest.json, rkz3_field.out
Single thread. kappa = 1/2 FITTED. Adopts nothing. A halo is a comparison model only.
"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[_v] = "1"
import sys
sys.dont_write_bytecode = True
import hashlib, importlib.util, json, math, time
import numpy as np
from scipy.interpolate import RegularGridInterpolator

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
PSR1 = os.path.join(ROOT, "closure_2026_12_07", "PSR1_pulsar_line_of_sight_accelerations")
MWH1_RUN = os.path.join(ROOT, "closure_2026_12_07", "MWH1_halo_free_mw_census", "run")
OUTD = os.path.join(HERE, "rkz3_fields")
LOG = []
T0 = time.time()


def P(*a):
    s = " ".join(str(x) for x in a)
    print(s, flush=True); LOG.append(s)


def load(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec); sys.modules[name] = mod; spec.loader.exec_module(mod)
    return mod


PF = load("psr1_field", os.path.join(PSR1, "psr1_field.py"))          # read-only; main() not called
SH = load("mwh1_shapes", os.path.join(MWH1_RUN, "mwh1_shapes.py"))     # adds shape E to mwc1_common's make_comp, in memory
MC = PF.MC
assert SH.M is MC, "mwh1_shapes must extend the same mwc1_common module psr1_field imported"

HIN = json.load(open(os.path.join(MWH1_RUN, "mwh1_inputs.json")))["census"]
CORNERS = ("H1", "H2", "H3")
DSIG = 2.10 / 33.06
SVALS = (("sm", 1 - DSIG), ("s0", 1.0), ("sp", 1 + DSIG))
PROD = 2.0
RHI, ZHI = 17.5, 18.0
CHECKS = []


def check(ok, msg):
    CHECKS.append((bool(ok), msg)); P(f"[{'PASS' if ok else 'FAIL'}] {msg}")


def extract(gr, sol, Rhi=RHI, zhi=ZHI):
    """signed fields (m/s^2) on cell centres from the innermost R cell up to and including the first centre >= Rhi, and
    z from the first cell up to and including the first centre >= zhi, mirrored to z < 0 (as psr1_field.out_arrays,
    which keeps only centres <= its limits, so the limits themselves would fall outside the interpolation range)."""
    nR = int(np.searchsorted(gr.Rc, Rhi)) + 1; nz = int(np.searchsorted(gr.zc, zhi)) + 1
    R = gr.Rc[:nR]; zp = gr.zc[:nz]
    gR = -sol["dPdR"][:nR, :nz] * PF.ACC; gz = -sol["dPdz"][:nR, :nz] * PF.ACC
    z = np.concatenate([-zp[::-1], zp])
    return R, z, np.concatenate([gR[:, ::-1], gR], axis=1), np.concatenate([-gz[:, ::-1], gz], axis=1)


def at(R, z, gR, gz, Rq, zq):
    p = np.array([[Rq, zq]])
    return (float(RegularGridInterpolator((R, z), gR)(p)[0]), float(RegularGridInterpolator((R, z), gz)(p)[0]))


def corner_density(tag, s):
    """MWH1 corner density, as MWH1 builds it (mwh1_run.py lines 22-31 -> mwc1_common.hook line 149-160 via CFG553's
    patched rho_b1 line, mwc1_common.py line 166-168): s1 * norm * f + gas, f = make_comp(disc, Sigma0, Mb)
    (mwh1_shapes.py line 18 / mwc1_common.py line 111), norm = Mg_mcm / Mg_shape on CFG514's grid, s1 = M / 5.43e10
    (the tab's s_list[2]). The same as mwh1_grade.py line 97 (want = s1 * MGM / mg(f) * ...). Variant: the disc's
    Sigma0 times s with the corner's own amplitude A = s1 * norm held fixed, bulge mass and gas unchanged."""
    c = HIN[tag]; sp = c["spec"]; assert sp["kind"] == "comp"
    f1 = MC.make_comp(sp["disc"], sp["Sigma0"], sp["Mb"])
    s1 = c["M"] / PF.MCM
    Mg_mcm = PF.cfg_grid_mass(PF.rho_stars_mcm); Mg_shape = PF.cfg_grid_mass(f1)
    A = s1 * Mg_mcm / Mg_shape
    fs = MC.make_comp(sp["disc"], sp["Sigma0"] * s, sp["Mb"])
    stars = lambda R, z, A=A, fs=fs: A * fs(R, z)
    rho = lambda R, z, st=stars: st(R, z) + PF.rho_gas(R, z)
    return rho, stars, dict(A=A, s1=s1, norm=Mg_mcm / Mg_shape, Mg_mcm=Mg_mcm, Mg_shape=Mg_shape, spec=sp, M=c["M"])


def column_R0(stars):
    """stellar column at R0, all z, Msun/pc^2."""
    z = np.concatenate([np.linspace(0, 2.0, 40001), np.geomspace(2.0, 200.0, 20001)[1:]])
    return float(2 * np.trapz(stars(np.full_like(z, PF.R0), z), z) / 1e6)


def flux_circ(R, z, gRL, gzL, gRN, gzN, a0):
    """psr1_grade.k0f's K0(f) check (lines 53-93), same boxes, loops and formulas, applied to one table pair."""
    boxes = [(7.05, 9.05, 0.3), (7.05, 9.05, 1.0), (6.05, 10.05, 3.0), (4.05, 12.05, 1.0), (0.55, 16.05, 5.0)]
    loops = [(7.05, 9.05, 0.1, 1.0), (5.05, 11.05, 0.3, 3.0), (2.05, 15.05, 0.05, 5.0)]
    mu = np.hypot(gRL, gzL) / a0; mu = mu / (1.0 + mu)
    FRL, FzL = mu * gRL, mu * gzL
    fl_d, ci_d = [], []
    for (R1, R2, z1) in boxes:
        i1, i2 = int(np.argmin(abs(R - R1))), int(np.argmin(abs(R - R2)))
        jp = int(np.argmin(abs(z - z1))); jm = int(np.argmin(abs(z + z[jp])))

        def flux(FR, Fz):
            top = np.trapz(2 * np.pi * R[i1:i2 + 1] * Fz[i1:i2 + 1, jp], R[i1:i2 + 1])
            bot = -np.trapz(2 * np.pi * R[i1:i2 + 1] * Fz[i1:i2 + 1, jm], R[i1:i2 + 1])
            so = 2 * np.pi * R[i2] * np.trapz(FR[i2, jm:jp + 1], z[jm:jp + 1])
            si = -2 * np.pi * R[i1] * np.trapz(FR[i1, jm:jp + 1], z[jm:jp + 1])
            return top + bot + so + si
        fl_d.append(flux(FRL, FzL) / flux(gRN, gzN) - 1.0)
    for (R1, R2, za, zb) in loops:
        i1, i2 = int(np.argmin(abs(R - R1))), int(np.argmin(abs(R - R2)))
        ja, jb = int(np.argmin(abs(z - za))), int(np.argmin(abs(z - zb)))
        s1 = np.trapz(gRL[i1:i2 + 1, ja], R[i1:i2 + 1]); s3 = np.trapz(gRL[i1:i2 + 1, jb], R[i1:i2 + 1])
        s2 = np.trapz(gzL[i2, ja:jb + 1], z[ja:jb + 1]); s4 = np.trapz(gzL[i1, ja:jb + 1], z[ja:jb + 1])
        ci_d.append((s1 + s2 - s3 - s4) / (abs(s1) + abs(s2) + abs(s3) + abs(s4)))
    return fl_d, ci_d


def main():
    os.makedirs(OUTD, exist_ok=True)
    P("=" * 110)
    P("RKZ3 field tables: N, L (exact AQUAL, mu = x/(1+x)) both footings, H (LFL1 predicted halo, 4 M200) on MWH1's corners x 3 columns")
    P("kappa = 1/2 FITTED; footings never pooled; adopts nothing; blind: no K_z(R0, 1.1 kpc) of a new variant is computed")
    P(f"a0 canonical {PF.A0_SI['canonical']!r} / alt {PF.A0_SI['alt']!r} m/s^2; R0 {PF.R0} kpc (MWH1 tabs: settings.R0_kpc "
      + " / ".join(str(json.load(open(os.path.join(MWH1_RUN, f'tab_{t}.json')))['settings']['R0_kpc']) for t in CORNERS) + ")")
    for t in CORNERS:
        assert json.load(open(os.path.join(MWH1_RUN, f"tab_{t}.json")))["settings"]["R0_kpc"] == PF.R0
    gr = PF.Grid(PROD)
    P("grid " + gr.desc())
    P(f"saved extent: R {gr.Rc[0]:.3f} .. first centre >= {RHI} kpc; |z| {gr.zc[0]:.4f} .. first centre >= {ZHI} kpc")
    P("=" * 110)
    man, TIMES = {}, []

    def save(name, R, z, gR, gz, meta):
        path = os.path.join(OUTD, name)
        np.savez(path, R=R, z=z, g_R=gR, g_z=gz, meta=json.dumps(meta, default=float))
        man[name] = hashlib.sha256(open(path, "rb").read()).hexdigest()
        P(f"    wrote {name:<34} {gR.shape[0]} x {gR.shape[1]}  R {R[0]:.3f}..{R[-1]:.3f}  z {z[0]:.3f}..{z[-1]:.3f}  sha256 {man[name][:16]}")

    base_meta = dict(R0_kpc=PF.R0, z_sun_kpc=0.0, grid_level=PROD,
                     units="R, z kpc; g_R, g_z m/s^2 signed (negative = toward centre / toward plane for z > 0)",
                     solver="psr1_field.py (PSR1 lane) Grid(2.0) / solve, imported read-only")

    def solve_all(rho):
        Mc = gr.cell_mass(rho); out = {}
        t1 = time.time(); solN = PF.solve(gr, Mc); out["N"] = (extract(gr, solN), dict(it=1, change=0.0, Mtot=solN["Mtot"]))
        tN = time.time() - t1
        tL = {}
        for foot in ("canonical", "alt"):
            t1 = time.time(); sol = PF.solve(gr, Mc, a0=PF.A0[foot]); tL[foot] = time.time() - t1
            out["L_" + foot] = (extract(gr, sol), dict(it=sol["it"], change=sol["change"], Mtot=sol["Mtot"]))
            P(f"    [{foot}] AQUAL Picard it {sol['it']}, last change {sol['change']:.1e}, {tL[foot]:.1f} s; M_tot {sol['Mtot']:.4e}")
        P(f"    Newton {tN:.1f} s")
        TIMES.append((tN, tL["canonical"], tL["alt"]))
        return out

    # ---------------- C1: re-solve PSR1's R_APO_L_Lia (and, for C4, mcm) and compare with the committed tables
    P("\n--- C1: PSR1 row R_APO_L_Lia re-solved through this code path vs committed psr1_fields tables, R0, z 0.2/0.5/1.0")
    C3ROWS = []
    for tag in ("R_APO_L_Lia", "mcm"):
        rho, cm = PF.census_density(tag)
        P(f"  {tag}: s {cm['s']:.6f}, hook norm {cm['norm']:.6f}")
        out = solve_all(rho)
        worst = 0.0; parts = []
        for key in ("N", "L_canonical") + (("L_alt",) if tag == "mcm" else ()):
            (R, z, gR, gz), _ = out[key]
            C = np.load(os.path.join(PSR1, "psr1_fields", f"{key}__{tag}.npz"))
            for zq in (0.2, 0.5, 1.0):
                a = at(R, z, gR, gz, PF.R0, zq); b = at(C["R"], C["z"], C["g_R"], C["g_z"], PF.R0, zq)
                dr, dz = a[0] / b[0] - 1, a[1] / b[1] - 1; worst = max(worst, abs(dr), abs(dz))
                parts.append(f"{key} z {zq}: g_R {dr:+.2e} g_z {dz:+.2e}")
        P("    " + "; ".join(parts))
        if tag == "R_APO_L_Lia":
            check(worst <= 1e-3, f"C1 R_APO_L_Lia (N, L_canonical) vs committed PSR1 tables: max |rel diff| {worst:.2e} (line 1e-3)")
        else:
            check(worst <= 1e-3, f"mcm consistency (N, L_canonical, L_alt) vs committed PSR1 tables: max |rel diff| {worst:.2e} (line 1e-3)")
            for key in ("N", "L_canonical", "L_alt"):
                (R, z, gR, gz), pic = out[key]
                foot = None if key == "N" else key[2:]
                save(f"{key}__mcm.npz", R, z, gR, gz, dict(base_meta, model=key.split("_")[0], footing=foot, census="mcm",
                     census_source="PSR1 psr1_field.census_density('mcm') (MWC1 mwc1_inputs.json, McMillan 2017)",
                     a0_SI=PF.A0_SI.get(foot), picard=pic))
            C3ROWS.append(("mcm", out))

    # ---------------- the nine variants
    P("\n--- MWH1 corners (mwh1_inputs.json census) and variants")
    logs = {}
    for t in CORNERS:
        txt = open(os.path.join(MWH1_RUN, "logs", f"tab_{t}.txt")).read().splitlines()[-1]
        logs[t] = dict(norm=float(txt.split("norm ")[1].split(";")[0]), Mg_shape=float(txt.split("Mg_shape ")[1].split(";")[0]))
    for t in CORNERS:
        tabf = os.path.join(MWH1_RUN, f"tab_{t}.json")
        dtab = json.load(open(tabf)); tsha = hashlib.sha256(open(tabf, "rb").read()).hexdigest()
        Mb_lfl = PF.baryon_profile(dtab, "B1_s1")
        for lab, s in SVALS:
            v = f"{t}_{lab}"
            rho, stars, cm = corner_density(t, s)
            P(f"\n  variant {v}: spec {json.dumps(cm['spec'])}, s {s:.6f} (disc Sigma0 x s = {cm['spec']['Sigma0'] * s:.4f}); "
              f"A = s1 x norm = {cm['s1']:.6f} x {cm['norm']:.6f} = {cm['A']:.6f}")
            # C2
            col = column_R0(stars); want = 33.0628551 * s
            mstar = PF.cfg_grid_mass(stars); mtot = PF.cfg_grid_mass(rho)
            P(f"    C2 stellar column at R0 (all z, stars incl. bulge) {col:.5f} vs 33.0628551 x s = {want:.5f} ({col / want - 1:+.3e})")
            check(abs(col / want - 1) <= 0.01, f"C2 [{v}] stellar column {col:.4f} = 33.0628551 x {s:.5f} within 1 %")
            P(f"    C2 grid masses (CFG514 grid, mwc1_common._grid_mass): stars {mstar:.6e}; stars + gas {mtot:.6e}")
            if s == 1.0:
                mb_tab = dtab["baryon_variants"]["B1_s1"]["Mb_grid"]
                P(f"    C2 norm {cm['norm']:.12f} vs MWH1 log {logs[t]['norm']:.12f}; Mg_shape {cm['Mg_shape']:.6e} vs log {logs[t]['Mg_shape']:.6e}; "
                  f"tab s1 {dtab['settings']['s_list'][2]:.12f} vs M/5.43e10 {cm['s1']:.12f}")
                check(abs(mtot / mb_tab - 1) < 1e-6, f"C2 [{t}] stars + gas grid mass {mtot:.6e} reproduces MWH1 tab B1_s1 Mb_grid {mb_tab:.6e} ({mtot / mb_tab - 1:+.2e})")
                check(abs(cm["norm"] / logs[t]["norm"] - 1) < 1e-6, f"C2 [{t}] hook norm reproduces MWH1's logged norm ({cm['norm'] / logs[t]['norm'] - 1:+.2e})")
                d = mstar / cm["M"] - 1
                P(f"    C2 stellar grid mass {mstar:.6e} vs MWH1 stored M {cm['M']:.6e}: {d:+.3e}  [by MWH1's construction the stellar grid "
                  f"mass is s1 x Mg_mcm = M x Mg_mcm/5.43e10, Mg_mcm = {cm['Mg_mcm']:.6e}; expected ratio {cm['Mg_mcm'] / PF.MCM - 1:+.3e}]")
                check(abs(d) < 1e-6 or abs(mstar / (cm["s1"] * cm["Mg_mcm"]) - 1) < 1e-9,
                      f"C2 [{t}] stellar grid mass equals MWH1's own s1 x Mg_mcm ({mstar / (cm['s1'] * cm['Mg_mcm']) - 1:+.2e}); vs stored M {d:+.3e} "
                      + ("(within 1e-6)" if abs(d) < 1e-6 else "(NOT within 1e-6: MWH1 rescales to McMillan's GRID mass, see README)"))
            out = solve_all(rho)
            (R, z, gRN, gzN), picN = out["N"]
            meta0 = dict(base_meta, census=v, corner=t, s=s, disc_Sigma0_times_s=cm["spec"]["Sigma0"] * s, bulge_Mb=cm["spec"]["Mb"],
                         amplitude_A=cm["A"], mwh1_spec=cm["spec"], mwh1_M=cm["M"], mwh1_tab_sha256=tsha,
                         stellar_column_R0=col, stellar_grid_mass=mstar)
            save(f"N__{v}.npz", R, z, gRN, gzN, dict(meta0, model="N", footing=None, a0_SI=None, picard=picN))
            for foot in ("canonical", "alt"):
                (R, z, gR, gz), pic = out["L_" + foot]
                save(f"L_{foot}__{v}.npz", R, z, gR, gz, dict(meta0, model="L", footing=foot, a0_SI=PF.A0_SI[foot], picard=pic))
            for M in PF.MASSES:
                gRh, gzh = PF.add_sph(R, z, gRN, gzN, lambda r, M=M: PF.cautun_dm(M, PF.c200(M), Mb_lfl, r))
                save(f"H_M{M / 1e10:03.0f}__{v}.npz", R, z, gRh, gzh,
                     dict(meta0, model=f"H_M{M / 1e10:03.0f}", footing=None, a0_SI=None, M200=M,
                          halo="LFL1 cautun20 contracted NFW, dark mass from MWH1 tab_%s.json B1_s1 (s = 1) baryon profile; "
                               "held fixed across s (RKZ3 criteria section 2)" % t))
            C3ROWS.append((v, out))

    # ---------------- C3
    P("\n--- C3: psr1_grade.k0f's K0(f) (5 boxes, 3 loops) on every L table")
    for v, out in C3ROWS:
        (R, z, gRN, gzN), _ = out["N"]
        for foot in ("canonical", "alt"):
            (_, _, gRL, gzL), _ = out["L_" + foot]
            fl, ci = flux_circ(R, z, gRL, gzL, gRN, gzN, PF.A0_SI[foot])
            ok = max(abs(x) for x in fl) <= 0.01 and max(abs(x) for x in ci) < 0.01
            check(ok, f"C3 L {foot:9s} {v:7s} flux(mu g_L)/flux(g_N) - 1: " + " ".join(f"{x * 100:+.3f}%" for x in fl)
                  + " | circulation: " + " ".join(f"{x * 100:+.3f}%" for x in ci))

    json.dump(dict(files=man, grid=gr.desc(), extent=dict(R_min=float(gr.Rc[0]), R_rule=f"first centre >= {RHI}",
                                                           z_rule=f"first centre >= {ZHI}, mirrored"),
                   masses=PF.MASSES, s_values={k: s for k, s in SVALS}),
              open(os.path.join(OUTD, "manifest.json"), "w"), indent=1, default=float)
    tN = np.mean([x[0] for x in TIMES]); tc = np.mean([x[1] for x in TIMES]); ta = np.mean([x[2] for x in TIMES])
    P(f"\nper-solve time (mean of {len(TIMES)}): Newton {tN:.1f} s, AQUAL canonical {tc:.1f} s, alt {ta:.1f} s")
    nok = sum(c[0] for c in CHECKS)
    P(f"controls: {nok} / {len(CHECKS)} pass" + ("" if nok == len(CHECKS) else "; FAILED: " + " | ".join(c[1][:100] for c in CHECKS if not c[0])))
    P(f"{len(man)} tables written; run time {time.time() - T0:.0f} s")
    open(os.path.join(HERE, "rkz3_field.out"), "w").write("\n".join(LOG) + "\n")


if __name__ == "__main__":
    main()
