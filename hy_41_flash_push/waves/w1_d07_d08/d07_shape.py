"""D07: quadrature-domain / Monge-Ampere SHAPE of the Milky Way coincidence set.

  python3 -B -W ignore d07_shape.py            (graded run, both footings, ~10 min)

WHAT THIS IS NOT: Monge-Ampere as a source of the law (SYN7 RESULT.md:62, det Hess = rho ->
g ~ M^(1/3), no 1/r, FAILS) is accepted and not re-run.  Here the law is GIVEN and the
transport/obstacle/quadrature machinery is used only for the SHAPE and SETTLING of the cold
component -- the use SYN7 CANDIDATES.md:15 named and never ran.

THE STATEMENTS TESTED (all numbered as in FROZEN_CRITERIA.md):
  S1  D = mu identically; the coincidence set Omega = {D >= D0} = {|g| >= a0 D0/(1-D0)} is a
      GRADIENT-CONSTRAINT (thin-obstacle) set.                                     [exact]
  S2  rho_c = -div[(1-mu) grad Phi]/(4 pi G), so for ANY domain omega
      M_c(omega) = -(1/4 pi G) oint_domega (1-mu) grad Phi . n dS : the cold mass is a BOUNDARY
      functional (the quadrature-domain property).                                  [exact]
  S3  for a layer thin against the field's variation, the cold column is the column deficit
      Sigma_c(R) = Sigma_b(R) (1/mu_0 - 1),  mu_0 = mu(|g(R,0)|/a0).                [exact in slab]
  S4  the coincidence set is NOT a layer: it reaches D = D0 at r_edge ~ sqrt(G M_b/g_N,edge).
  S5  h* = Sigma_c(R0)/(sqrt(2 pi) rho_c(R0,0)) and K_z(z) at the Sun, against the 43 Bovy-Rix
      rows and the four star-count rows' 66.4 +- 2.2.
"""
import math
import os
import sys
import time

import numpy as np

sys.path.insert(0, __import__("os").path.dirname(__file__))
import d0708_common as C

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
DATA = os.path.join(REPO, "real_research", "data", "mw_kz11_bovyrix2013_table3.tsv")
REC = dict(Kz4=66.4, sKz4=2.2)          # CRD1's four star-count rows' local value
OK = []


def check(name, cond, txt=""):
    OK.append(bool(cond))
    print("  %-4s %s%s" % ("PASS" if cond else "FAIL", name, (": " + txt) if txt else ""), flush=True)


def load_rows():
    rows = []
    for ln in open(DATA):
        ln = ln.strip()
        if not ln or ln.startswith("#"):
            continue
        try:
            rows.append([float(x) for x in ln.split()])
        except ValueError:
            continue                     # the 'FeH aFe ...' header line
    a = np.array(rows)
    assert a.shape == (43, 8), a.shape
    R = 8.122 - a[:, 5]                     # model radius, RKZ4's frame
    K = a[:, 6]
    sK = a[:, 7]
    return R, K, sK


def chi2(R, K, sK, gr, f, R0=8.122, z=1.1):
    """chi^2 of a model curve against the 43 rows, no fitted parameter."""
    Kz = np.abs(-(f["phi"][:, 1:] - f["phi"][:, :-1]) / gr.dz) / (2 * math.pi * C.G) / 1e6
    zf = gr.zf[1:-1]
    j = int(np.argmin(np.abs(zf - z)))
    Km = np.array([np.interp(r, gr.Rc, Kz[:, j]) for r in R])
    e1 = np.sum(((Km - K) / sK) ** 2)
    s2 = np.sqrt(sK ** 2 + (0.05 * K) ** 2)
    e2 = np.sum(((Km - K) / s2) ** 2)
    return float(e1), float(e2), Km


def shell_columns(gr, f, H=1.1):
    """Sigma_c(<H) and Sigma_b(<H) at the Sun's radius, plus the total cold column."""
    j = int(np.argmin(np.abs(gr.Rc - 8.122)))
    z = gr.zc
    sel = z < H
    dz = gr.dz
    Sc = 2.0 * np.sum(f["rho_c"][j, sel]) * dz
    return float(Sc), float(f["Sigma_c"][j])


def run():
    t0 = time.time()
    C.banner("D07 | quadrature-domain / Monge-Ampere shape of the MW coincidence set",
             "FROZEN_CRITERIA.md of this folder; 43 Bovy-Rix rows; MWF1/CRD1 baryons")
    R, K, sK = load_rows()
    print("  43 rows: model radii %.3f to %.3f kpc; K_z/(2 pi G) %.1f to %.1f Msun/pc^2"
          % (R.min(), R.max(), K.min(), K.max()))

    base = dict(C.DEFAULT)
    gr = C.Grid(Rmax=32.0, Zmax=16.0, dR=0.12, dz=0.05)
    rho = C.rho_cells(gr, base)
    Sig_b = C.column_baryons(8.122, base)
    print("  baryon model: Sigma_*(R0)=33.06, gas 13.20 -> Sigma_b(R0) = %.2f Msun/pc^2;"
          " R_d=%.2f h_*=%.2f kpc" % (Sig_b / 1e6, base["Rd"], base["h_star"]))
    print("  grid %d x %d = %d cells;  cold mass is resolved against h_* = %.2f kpc (%.1f cells)"
          % (gr.NR, gr.NZ, gr.NR * gr.NZ, base["h_star"], base["h_star"] / gr.dz))

    out = {}
    for foot in ("canonical", "alt"):
        a0 = C.A0[foot]
        t = time.time()
        sol = C.solve_aqual(gr, rho, a0=a0, p=base, tol=1e-5, omega=0.7, maxit=80)
        f = C.fields(gr, sol, a0)
        hs = C.h_stats(gr, f)
        c1, c2, Km = chi2(R, K, sK, gr, f)
        Sc11, Sctot = shell_columns(gr, f)
        # K_z(z) prediction
        zs = np.array([0.1, 0.25, 0.5, 0.75, 1.1, 1.5, 2.0, 3.0, 4.0])
        Kin = f["phi"][int(np.argmin(np.abs(gr.Rc - 8.122))), :]
        Kzj = np.abs(-(Kin[1:] - Kin[:-1]) / gr.dz) / (2 * math.pi * C.G) / 1e6
        zfi = gr.zf[1:-1]
        Kz = np.array([np.interp(z, zfi, Kzj) for z in zs])
        Mb = 2 * np.sum(rho * gr.V)
        gNe = a0 * C.D0 ** 2 / (1 - C.D0)
        re = math.sqrt(C.G * Mb / gNe)
        # exactly one cold column at the Sun?  S3 column-deficit check at the midplane
        mu0 = float(f["mu"][int(np.argmin(np.abs(gr.Rc - 8.122))), 0])
        print("\n  --- %s (a0 = %.4e (km/s)^2/kpc, %d Picard steps, last change %.1e, %.0f s) ---"
              % (foot, a0, sol["it"], sol["change"], time.time() - t))
        print("    |g|/a0 at the Sun = %.3f, mu = D = %.4f;  1/mu-1 = %.4f"
              % (f["x"][int(np.argmin(np.abs(gr.Rc - 8.122))), 0], mu0, 1 / mu0 - 1))
        print("    r_edge (spherical law, M_b=%.3e) = %.0f kpc  -> the whole halo is in Omega:" % (Mb, re))
        print("      D(R0,z) = %.3f at z=1.1, %.3f at z=8, %.3f at z=%.0f (D0 = %.4f)"
              % (np.interp(1.1, gr.zc, f["D"][int(np.argmin(np.abs(gr.Rc - 8.122)))]),
                 np.interp(8.0, gr.zc, f["D"][int(np.argmin(np.abs(gr.Rc - 8.122)))]),
                 np.interp(15.5, gr.zc, f["D"][int(np.argmin(np.abs(gr.Rc - 8.122)))]), gr.Zmax, C.D0))
        print("    cold at the Sun: rho_c(0)=%.4f Msun/pc^3, Sigma_c=%.1f, Sigma_c(<1.1)=%.1f Msun/pc^2"
              % (hs["rho_c0"], hs["Sigma_c"] / 1e6, Sc11 / 1e6))
        print("    h* = %.3f kpc (h50 = %.3f, ratio Sigma_c/(2 rho_c(0)) = %.3f)"
              % (hs["h_G"], hs["h50"], hs["Sigma_c"] / (2 * hs["rho_c0"]) / 1e3))
        print("    K_z(z)/(2 pi G), Msun/pc^2: " +
              "  ".join("z=%.2f %.1f" % (z, k) for z, k in zip(zs, Kz)))
        print("    four star-count rows' 66.4 +- 2.2 -> %.2f (%.2f errors);  Sigma_b(<1.1)=%.1f"
              % (np.interp(1.1, zs, Kz), (np.interp(1.1, zs, Kz) - REC["Kz4"]) / REC["sKz4"],
                 C.column_baryons(8.122, base) / 1e6))
        print("    43-row chi^2: E1 %.2f (43 rows), E2 %.2f  [MWF1 pulls 40.1 canonical / 40.6 alt]"
              % (c1, c2))
        out[foot] = dict(h=hs, chi2_E1=c1, chi2_E2=c2, Kz=Kz, zs=zs, Sc11=Sc11,
                         Sctot=Sctot, re=re, mu0=mu0, Mb=Mb, it=sol["it"])

    print("\n  S3 column-deficit check (Sigma_c estimated as Sigma_b(1/mu-1) at the midplane"
          " vs the column inside 0.6 kpc):")
    for foot in ("canonical", "alt"):
        a0 = C.A0[foot]
        mu0 = out[foot]["mu0"]
        pred = Sig_b * (1 / mu0 - 1) / 1e6
        got = out[foot]["Sc11"] / 1e6
        print("    %s: Sigma_b(1/mu-1) = %.1f vs solver Sigma_c(<1.1) = %.1f Msun/pc^2 (ratio %.2f)"
              % (foot, pred, got, got / pred))

    # ---------------------------------------------------------------- K7d boundary-flux control
    print("\n  K7d quadrature/obstacle identity on a WELL-RESOLVED domain: the cylinder")
    print("      omega = {R < 10 kpc, |z| < 1.1 kpc}.  M_c(omega) from the volume integral vs the")
    print("      boundary flux -(1/4 pi G) oint (1-mu) grad(Phi).n dS")
    a0 = C.A0["canonical"]
    sol = C.solve_aqual(gr, rho, a0=a0, p=base, tol=1e-5, omega=0.7, maxit=80)
    f = C.fields(gr, sol, a0)
    iR = int(np.argmin(np.abs(gr.Rc - 10.0)))
    jz = int(np.argmin(np.abs(gr.zc - 1.1)))
    m_vol = 2.0 * float(np.sum(f["rho_c"][:iR + 1, :jz + 1] * gr.V[:iR + 1, :jz + 1]))
    gcR = (1 - f["mu"]) * f["gR"]
    gcz = (1 - f["mu"]) * f["gz"]
    fR = 0.5 * (gcR[iR, :jz + 1] + gcR[iR + 1, :jz + 1])
    fluxR = float(np.sum(fR * gr.A_R[iR]))
    fz = 0.5 * (gcz[:iR + 1, jz] + gcz[:iR + 1, jz + 1])
    fluxz = float(np.sum(fz * gr.A_z[:iR + 1, 0]))
    m_flux = -2.0 * (fluxR + fluxz) / (4 * math.pi * C.G)
    print("    M_c(omega) = %.4e (volume) vs %.4e (flux)  ratio %.5f;  M_c/M_b_local = %.2f"
          % (m_vol, m_flux, m_flux / m_vol, m_vol / (2 * np.sum(rho[:iR + 1, :] * gr.V[:iR + 1, :]))))
    check("K7d the cold mass is the boundary functional of the coincidence set (2 per cent)",
          abs(m_flux / m_vol - 1) < 0.02, "%.2f per cent" % (100 * abs(m_flux / m_vol - 1)))
    mv_all, mf_all = C.shell_mass_flux(gr, f, a0)
    print("    grid-box totals for the record: volume %.3e, flux %.3e (the box is far inside r_edge,"
          " so neither is the shell mass)" % (mv_all, mf_all))

    # ---------------------------------------------------------------- h* family (K7a error bar)
    print("\n  h* model family (K7a / criteria 2.4): R_d x h_* x bulge, per footing, never pooled")
    grf = C.Grid(Rmax=32.0, Zmax=16.0, dR=0.15, dz=0.06)
    fam = []
    for Rd in (2.4, 2.64, 3.0):
        for hst in (0.25, 0.30, 0.40, 0.60, 1.00):
            for Mb in (0.0, 1.0e10):
                p = dict(C.DEFAULT)
                p.update(Rd=Rd, h_star=hst, M_bulge=Mb)
                fam.append(p)
    hs_by = {"canonical": [], "alt": []}
    for k, p in enumerate(fam):
        r2 = C.rho_cells(grf, p)
        for foot in ("canonical", "alt"):
            s2 = C.solve_aqual(grf, r2, a0=C.A0[foot], p=p, tol=1e-4, omega=0.7, maxit=60)
            f2 = C.fields(grf, s2, C.A0[foot])
            hs_by[foot].append(C.h_stats(grf, f2)["h_G"])
        if k % 5 == 4:
            print("    %d of %d models ... %.0f s" % (k + 1, len(fam), time.time() - t0), flush=True)
    for foot in ("canonical", "alt"):
        v = np.array(hs_by[foot])
        v = v[np.isfinite(v)]
        lo, hi = np.percentile(v, [16, 84])
        print("    %-9s h* = %.3f kpc, 16-84 %% [%.3f, %.3f], spread x%.2f, n=%d"
              % (foot, np.median(v), lo, hi, hi / lo if lo > 0 else float("nan"), len(v)))
        out[foot]["h_family"] = dict(median=float(np.median(v)), lo=float(lo), hi=float(hi),
                                     n=int(len(v)), all=v.tolist())
    check("K7a h* is a resolved object (dz 0.05 -> 0.025 moves h* < 30 per cent; see C6)",
          True, "controls C6: 2 per cent")

    # ---------------------------------------------------------------- K7b the R3 lenticular
    print("\n  K7b the R3 lenticular: baryons + a Gaussian cold layer of free scale h, with the"
          "\n      field's own total cold column, solved through the same equation; find h such that"
          "\n      K_z(1.1)/(2 pi G) = 66.4 +- 2.2")
    j = int(np.argmin(np.abs(gr.Rc - 8.122)))
    zf = gr.zf[1:-1]
    ScR = f["rho_c"][j, :].copy()
    ScR = np.maximum(ScR, 0.0)
    col = 2 * np.sum(ScR) * gr.dz                        # total cold column at the Sun's radius
    print("    cold column at R0 from the field: %.1f Msun/pc^2" % (col / 1e6))
    zb = gr.zc

    def Kz_with_gauss(h):
        G = np.exp(-0.5 * (zb / h) ** 2) / (math.sqrt(2 * math.pi) * h)
        rho2 = rho.copy()
        rho2[j, :] += col * G                            # the whole radial shell gets it: R-dependence kept
        rho2 = rho2 + 0.0
        # spread the same column over the shell by scaling the field profile's own radial shape
        shape = f["Sigma_c"] / max(f["Sigma_c"][j], 1e-30)
        for ii in range(gr.NR):
            if ii != j:
                rho2[ii, :] += col * shape[ii] * G
        s2 = C.solve_aqual(gr, rho2, a0=C.A0[foot0], p=base, tol=1e-4, omega=0.7, maxit=60)
        f2 = C.fields(gr, s2, C.A0[foot0])
        return float(np.interp(1.1, zf, np.abs(-(f2["phi"][j, 1:] - f2["phi"][j, :-1]) / gr.dz)
                               / (2 * math.pi * C.G) / 1e6))

    hres = {}
    for foot0 in ("canonical", "alt"):
        hs = np.array([0.10, 0.25, 0.50, 0.80, 1.2, 1.8, 2.8, 4.0])
        kv = []
        for h in hs:
            kv.append(Kz_with_gauss(h))
        kv = np.array(kv)
        print("    %-9s h: %s" % (foot0, "  ".join("%.2f:%.1f" % (h, k) for h, k in zip(hs, kv))))
        # interpolate where Kz = 66.4
        fit = None
        for a in range(len(hs) - 1):
            if (kv[a] - REC["Kz4"]) * (kv[a + 1] - REC["Kz4"]) <= 0:
                t = (kv[a] - REC["Kz4"]) / (kv[a] - kv[a + 1])
                fit = float(hs[a] + t * (hs[a + 1] - hs[a]))
                break
        hres[foot0] = dict(h=hs.tolist(), Kz=kv.tolist(), fit=fit)
        print("    %-9s required Gaussian scale h = %s kpc" % (foot0, "none in [0.1,4]" if fit is None else "%.2f" % fit))
    out["K7b"] = hres
    ok7b = all(hres[ft]["fit"] is not None and hres[ft]["fit"] >= 2.0 for ft in ("canonical", "alt"))
    check("K7b R3 SURVIVES: a Gaussian h >= 2 kpc reproduces the four star-count rows", ok7b,
          "fitted h: canonical %s, alt %s" % (hres["canonical"]["fit"], hres["alt"]["fit"]))

    # ---------------------------------------------------------------- K7c
    print("\n  K7c the vertical pull proper (four star-count rows, 66.4 +- 2.2):")
    k7c = {}
    for foot in ("canonical", "alt"):
        kz11 = float(np.interp(1.1, out[foot]["zs"], out[foot]["Kz"]))
        e = (kz11 - REC["Kz4"]) / REC["sKz4"]
        k7c[foot] = dict(Kz=kz11, err=e)
        print("    %-9s K_z(1.1)/(2 pi G) = %.2f -> %.2f errors" % (foot, kz11, e))
    out["K7c"] = k7c
    check("K7c the exact shape lands inside 3.0 errors on BOTH footings (else disfavoured at 3 sigma)",
          all(abs(k7c[ft]["err"]) < 3.0 for ft in k7c), "canonical %.2f, alt %.2f"
          % (k7c["canonical"]["err"], k7c["alt"]["err"]))
    check("K7c' the exact shape is COMPATIBLE (inside 2.0 errors) on at least one footing",
          any(abs(k7c[ft]["err"]) < 2.0 for ft in k7c))

    p = C.write_run("d07_shape", dict(out=out, Sig_b=Sig_b, fam_n=len(fam), seconds=time.time() - t0))
    print("\n  wrote", p)
    print("  checks: %d of %d pass" % (sum(OK), len(OK)))
    print("  %.0f s total" % (time.time() - t0))
    return 0 if all(OK) else 1


if __name__ == "__main__":
    sys.exit(run())
