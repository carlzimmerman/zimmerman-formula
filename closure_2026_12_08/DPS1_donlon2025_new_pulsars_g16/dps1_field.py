#!/usr/bin/env python3
"""DPS1 field build (criteria section 4): RM-phi on PSR1's four halo-free rows, first build on pulsars; RM-v's cold mass
beside it. Reads no pulsar measurement.

  nice python3 -I -B dps1_field.py      writes dps1_fields/*.npz, dps1_cold_mass.json (the RM-phi / RM-v field file),
                                        dps1_field_manifest.json, dps1_field.out

- N and L (exact AQUAL, mu = x/(1+x), both footings) re-solved with PSR1's psr1_field.py (Grid 2.0, imported read-only;
  main() not run) on each row and extracted to |z| = 18 kpc as RKZ3's rkz3_field.extract (copied below).
- RM-phi (RKZ3 rkz3.py flux_mass / masses, copied): M_c(<r) = [flux of L through the sphere r] / 4 pi G - [flux of N].
- RM-v (RKZ2 rkz2.py rmv_mc, copied): M_c(<r) = r^2 g_law(|g_R,N(r, 0)|) / G - M_b(<r), M_b by density integration.
- Both on r = RS (0.5 .. 17.5 kpc, 341 points, RKZ2's grid). The reading's field = PSR1's N table + G M_c(<r)/r^2 inward.
Controls here: K0 (c) extended tables vs PSR1's committed tables; K0 (d) the RM-phi code on RKZ3's committed mcm tables
reproduces RKZ3's K(1.1) 70.86 / 72.17. kappa = 1/2 FITTED. Adopts nothing.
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
RKZ3 = os.path.join(ROOT, "closure_2026_12_07", "RKZ3_vertical_bracket_settled_census")
OUTD = os.path.join(HERE, "dps1_fields")
LOG = []; CHECKS = []


def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); LOG.append(s)


def check(ok, msg):
    CHECKS.append((bool(ok), msg)); P(f"[{'PASS' if ok else 'FAIL'}] {msg}")


def load(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec); sys.modules[name] = mod; spec.loader.exec_module(mod)
    return mod


PF = load("psr1_field", os.path.join(PSR1, "psr1_field.py"))
G, ACC, A0_SI, R0, KZ_UNIT = PF.G, PF.ACC, PF.A0_SI, PF.R0, PF.KZ_UNIT
ROWS = [("low", "R_Lian_F_Lia"), ("middle lower", "R_Lian_F_Val"), ("middle upper", "R_APO_L_Lia"), ("high", "R_APO_L_Val")]
FOOT = ("canonical", "alt")
RHI, ZHI = 17.5, 18.0


def extract(gr, sol, Rhi=RHI, zhi=ZHI):                  # rkz3_field.py lines 60-68, verbatim logic
    nR = int(np.searchsorted(gr.Rc, Rhi)) + 1; nz = int(np.searchsorted(gr.zc, zhi)) + 1
    R = gr.Rc[:nR]; zp = gr.zc[:nz]
    gR = -sol["dPdR"][:nR, :nz] * PF.ACC; gz = -sol["dPdz"][:nR, :nz] * PF.ACC
    z = np.concatenate([-zp[::-1], zp])
    return R, z, np.concatenate([gR[:, ::-1], gR], axis=1), np.concatenate([-gz[:, ::-1], gz], axis=1)


def mk(R, z, gR, gz):
    return dict(R=R, z=z, iR=RegularGridInterpolator((R, z), gR, bounds_error=True),
                iz=RegularGridInterpolator((R, z), gz, bounds_error=True))


_GLX, _GLW = np.polynomial.legendre.leggauss(400)
_U = 0.5 * (_GLX + 1.0); _W = 0.5 * _GLW


def flux_mass(T, r):                                     # rkz3.py lines 59-68, verbatim
    Rq = np.maximum(r * np.sqrt(1 - _U ** 2), T["R"][0]); zq = r * _U
    p = np.column_stack([Rq, zq])
    gr = (T["iR"](p) * r * np.sqrt(1 - _U ** 2) + T["iz"](p) * zq) / r
    return float(-(r ** 2) * np.sum(_W * gr) / ACC / G)


def law_g(gN, a0):
    return 0.5 * (gN + np.sqrt(gN * gN + 4 * gN * a0))


# RKZ2's density integration for M_b(<r) (rkz2.py lines 50-66, verbatim)
_RE = np.linspace(0.0, 18.0, 3601); _RC = 0.5 * (_RE[:-1] + _RE[1:]); _DR = np.diff(_RE)
_dz = 0.001 * 1.02 ** np.arange(400); _ZE = np.concatenate([[0.0], np.cumsum(_dz)]); _ZE = _ZE[_ZE <= 18.5]
_ZC = 0.5 * (_ZE[:-1] + _ZE[1:]); _DZ = np.diff(_ZE)
_RR, _ZZ = np.meshgrid(_RC, _ZC, indexing="ij")
_DV = 4 * math.pi * _RR * _DR[:, None] * _DZ[None, :]
_SR = np.sqrt(_RR ** 2 + _ZZ ** 2).ravel(); _ORD = np.argsort(_SR); _SRS = _SR[_ORD]


def psr1_tab(name):
    z = np.load(os.path.join(PSR1, "psr1_fields", name + ".npz"))
    return mk(z["R"], z["z"], z["g_R"], z["g_z"])


def main():
    t0 = time.time()
    os.makedirs(OUTD, exist_ok=True)
    P("DPS1 field build: RM-phi (first build on pulsars) and RM-v cold masses on PSR1's four halo-free rows. kappa = 1/2 FITTED. Adopts nothing.")
    P("Blind: reads no pulsar measurement; no pulsar position is used here.")
    gN0 = psr1_tab("N__R_Lian_F_Lia")["iR"].grid[0]
    RS = np.linspace(float(gN0[0]), float(gN0[-1]), 341)
    P(f"RS: {RS[0]:.3f} .. {RS[-1]:.3f} kpc, 341 points (RKZ2's grid: the PSR1 tables' own radial range)")

    # K0 (d): RM-phi code on RKZ3's committed mcm tables
    P("\n--- K0 (d): this lane's RM-phi code on RKZ3's committed mcm tables vs RKZ3's printed K(1.1) on mcm")
    want = {"canonical": 70.86, "alt": 72.17}
    Nm = (lambda z: mk(z["R"], z["z"], z["g_R"], z["g_z"]))(np.load(os.path.join(RKZ3, "rkz3_fields", "N__mcm.npz")))
    RSk = np.linspace(1.0, 10.0, 91)
    dev = []
    for foot in FOOT:
        Lm = (lambda z: mk(z["R"], z["z"], z["g_R"], z["g_z"]))(np.load(os.path.join(RKZ3, "rkz3_fields", f"L_{foot}__mcm.npz")))
        Mc = np.array([flux_mass(Lm, r) for r in RSk]) - np.array([flux_mass(Nm, r) for r in RSk])
        z = 1.1; r = math.hypot(R0, z)
        gz = float(Nm["iz"](np.array([[R0, z]]))[0]) - G * float(np.interp(r, RSk, Mc)) / r ** 2 * ACC * z / r
        K = -gz / KZ_UNIT; dev.append(K / want[foot] - 1)
        P(f"    {foot:<9} K(1.1) RM-phi on mcm {K:.3f} | RKZ3 {want[foot]:.2f} | {dev[-1]:+.4%}")
    check(max(abs(d) for d in dev) <= 0.001 + 0.005 / 70, f"K0 (d) RM-phi code reproduces RKZ3's mcm K(1.1) within 0.1 % (+ print rounding): max {max(abs(d) for d in dev):.4%}")

    gr = PF.Grid(2.0)
    P("\ngrid " + gr.desc())
    man = {}; cold = dict(r_kpc=RS.tolist(), rows={}, note="M_c(<r) in Msun; reading field = PSR1 N table + G M_c(<r)/r^2 toward the centre")
    for lab, tag in ROWS:
        rho, cm = PF.census_density(tag)
        Mcell = gr.cell_mass(rho)
        solN = PF.solve(gr, Mcell)
        tabs = {"N": extract(gr, solN)}
        for foot in FOOT:
            sol = PF.solve(gr, Mcell, a0=PF.A0[foot])
            P(f"  {tag} [{foot}] AQUAL Picard it {sol['it']}, last change {sol['change']:.1e}")
            tabs["L_" + foot] = extract(gr, sol)
        # K0 (c): extended tables vs PSR1's committed tables
        worst = 0.0
        for key, (R, z, gR, gz) in tabs.items():
            T = mk(R, z, gR, gz); C = psr1_tab(f"{key}__{tag}")
            for zq in (0.2, 0.5, 1.0):
                p = np.array([[R0, zq]])
                for comp in ("iR", "iz"):
                    worst = max(worst, abs(float(T[comp](p)[0]) / float(C[comp](p)[0]) - 1))
            fn = f"{key}__{tag}_ext.npz"; path = os.path.join(OUTD, fn)
            np.savez(path, R=R, z=z, g_R=gR, g_z=gz, meta=json.dumps(dict(model=key, census=tag, solver="psr1_field.py Grid(2.0), read-only",
                                                                       extent="R to first centre >= 17.5, |z| to first centre >= 18 kpc")))
            man[fn] = hashlib.sha256(open(path, "rb").read()).hexdigest()
        check(worst <= 1e-3, f"K0 (c) {tag}: extended N, L_canonical, L_alt vs PSR1 committed tables at R0, z 0.2/0.5/1.0: max |rel diff| {worst:.2e}")
        TN = mk(*tabs["N"])
        MbF = np.array([flux_mass(TN, r) for r in RS])
        # RM-v: RKZ2's density integration and PSR1's committed N table (RKZ2's exact construction)
        dm = rho(_RR, _ZZ) * _DV; Mb_dens = np.interp(RS, _SRS, np.cumsum(dm.ravel()[_ORD]))
        gNp = np.abs(psr1_tab(f"N__{tag}")["iR"](np.column_stack([RS, np.zeros_like(RS)])))
        row = dict(Mb_flux=MbF.tolist(), Mb_density=Mb_dens.tolist())
        for foot in FOOT:
            TL = mk(*tabs["L_" + foot])
            Mt = np.array([flux_mass(TL, r) for r in RS])
            row[f"Mc_phi_{foot}"] = (Mt - MbF).tolist()
            row[f"Mc_v_{foot}"] = (RS ** 2 * (law_g(gNp, A0_SI[foot]) / ACC) / G - Mb_dens).tolist()
            i = int(np.argmin(abs(RS - R0)))
            P(f"    {lab:<13} {foot:<9} at r = {RS[i]:.2f}: M_b flux {MbF[i] / 1e10:.3f} | density {Mb_dens[i] / 1e10:.3f} | M_c RM-v {row[f'Mc_v_{foot}'][i] / 1e10:.3f} | RM-phi {row[f'Mc_phi_{foot}'][i] / 1e10:.3f} (1e10 Msun)")
        dmb = float(np.max(np.abs(MbF[RS >= 2] / Mb_dens[RS >= 2] - 1)))
        check(dmb <= 0.02, f"{tag}: M_b by flux of N vs by density integration, r >= 2 kpc: max |rel diff| {dmb:.2%} (line 2 %)")
        cold["rows"][tag] = row
    path = os.path.join(HERE, "dps1_cold_mass.json")
    json.dump(cold, open(path, "w"), indent=0)
    man["dps1_cold_mass.json"] = hashlib.sha256(open(path, "rb").read()).hexdigest()
    json.dump(man, open(os.path.join(HERE, "dps1_field_manifest.json"), "w"), indent=1)
    P("\nsha256:")
    for k, v in man.items():
        P(f"  {v}  {k}")
    P(f"\n{sum(c[0] for c in CHECKS)} / {len(CHECKS)} checks pass; {time.time() - t0:.0f} s")
    open(os.path.join(HERE, "dps1_field.out"), "w").write("\n".join(LOG) + "\n")
    return 0 if all(c[0] for c in CHECKS) else 1


if __name__ == "__main__":
    sys.exit(main())
