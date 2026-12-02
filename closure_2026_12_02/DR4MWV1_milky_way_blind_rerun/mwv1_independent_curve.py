#!/usr/bin/env python3
"""DR4MWV1 steps 3-4: an independent recomputation of SB1's DR4 velocities, written from the criteria's formulae.

Not the lane's code: no astropy coordinates, no Monte Carlo. Own ICRS -> Galactic matrix, own Galactocentric frame
(R0 8.178 kpc, z_sun 0.0208 kpc, v_sun (5.1, 247.3, 7.8) km/s, Sun at x = -R0), k = 4.74047 km/s per (mas/yr kpc),
measurement covariance by linear propagation of (pmra, pmdec, rho, parallax, rv) errors (numerical Jacobian).
Estimator (Ou+24 Eq. 5 as frozen): v_c^2 = <v_phi^2> - <v_R^2> (1 - R/3 - R/h), h from ln<v_R^2> = A R + B over bins.

  python3 -B mwv1_independent_curve.py CATALOGUE.fits PM.csv SB1_DR4.json SB1_DR3.json
Reads only; prints; no network. kappa = 1/2 FITTED; footings never pooled. Not a result about any theory.
"""
import csv, json, math, socket, sys
socket.socket.connect = socket.create_connection = lambda *a, **k: (_ for _ in ()).throw(RuntimeError("no network"))
import numpy as np
from astropy.io import fits      # file reading only

K = 4.74047
R0, ZS, VS = 8.178, 0.0208, np.array([5.1, 247.3, 7.8])
# ICRS -> Galactic (Hipparcos / ESA 1997 Vol 1 Eq. 1.5.11)
AG = np.array([[-0.0548755604162154, -0.8734370902348850, -0.4838350155487132],
               [+0.4941094278755837, -0.4448296299600112, +0.7469822444972189],
               [-0.8676661490190047, -0.1980763734312015, +0.4559837761750669]])
TH = math.asin(ZS / R0)
TILT = np.array([[math.cos(TH), 0, math.sin(TH)], [0, 1, 0], [-math.sin(TH), 0, math.cos(TH)]])


def galcen(ra, dec, plx, pmra, pmdec, rv):
    a, d = np.radians(ra), np.radians(dec); dist = 1.0 / plx
    n = np.array([np.cos(d) * np.cos(a), np.cos(d) * np.sin(a), np.sin(d)])
    ea = np.array([-np.sin(a), np.cos(a), np.zeros_like(a)])
    ed = np.array([-np.sin(d) * np.cos(a), -np.sin(d) * np.sin(a), np.cos(d)])
    vel = AG @ (n * rv + K * dist * (pmra * ea + pmdec * ed))
    # heliocentric Galactic (x toward l = 0, b = 0) -> shift by R0 -> tilt so the Sun sits at (-sqrt(R0^2 - z^2), 0, z_sun)
    p = AG @ (n * dist); p[0] = p[0] - R0
    p = TILT @ p
    v = TILT @ vel + VS[:, None]
    x, y, z = p; vx, vy, vz = v
    R = np.hypot(x, y)
    vR = (x * vx + y * vy) / R
    vphi = -(x * vy - y * vx) / R
    return R, np.arctan2(y, x), z, vR, vphi, vz


def load(cat):
    d = fits.open(cat, memmap=True)[1].data
    g = lambda c: np.asarray(d[c], dtype=np.float64)
    return dict(ra=g("ra_g3"), dec=g("dec_g3"), plx=g("spec_parallax"), eplx=g("spec_parallax_err"), pmra=g("GAIAEDR3_PMRA"),
                pmdec=g("GAIAEDR3_PMDEC"), epmra=g("GAIAEDR3_PMRA_ERROR"), epmdec=g("GAIAEDR3_PMDEC_ERROR"), rho=g("pmra_pmdec_corr"),
                rv=g("VHELIO_AVG"), erv=g("VERR"), alpha=g("ALPHA_M"), vr_ou=g("vr"), vphi_ou=g("vphi"), vz_ou=g("vz"),
                sid=np.asarray(d["GAIAEDR3_SOURCE_ID_x"]).astype(np.int64))


def with_dr4(D, pm):
    with open(pm, newline="", encoding="utf-8") as fh:
        r = csv.reader(fh); h = next(r); c = {k: i for i, k in enumerate(h)}
        rows = {int(x[c["source_id"]]): x for x in r if x}
    E = dict(D); out = {k: np.full(len(D["sid"]), np.nan) for k in ("pmra", "pmdec", "epmra", "epmdec", "rho", "ang", "dG")}
    for i, s in enumerate(D["sid"]):
        x = rows.get(int(s))
        if x is None: continue
        out["pmra"][i] = float(x[c["pmra"]]); out["pmdec"][i] = float(x[c["pmdec"]])
        out["epmra"][i] = float(x[c["pmra_error"]]); out["epmdec"][i] = float(x[c["pmdec_error"]])
        out["rho"][i] = float(x[c["pmra_pmdec_corr"]]); out["ang"][i] = float(x[c["ang_dist"]]); out["dG"][i] = float(x[c["mag_diff"]])
    E.update({k: out[k] for k in ("pmra", "pmdec", "epmra", "epmdec", "rho")}); E["ang"] = out["ang"]; E["dG"] = out["dG"]
    return E


def disc_mask(D, R, phi, z, vz):
    dphi = np.degrees(np.abs(np.angle(np.exp(1j * (phi - math.pi)))))
    good = np.isfinite(D["plx"]) & (D["plx"] > 0) & np.isfinite(D["pmra"]) & np.isfinite(D["pmdec"]) & np.isfinite(D["rv"]) & np.isfinite(D["alpha"])
    return good & (D["alpha"] < 0.12) & (np.abs(vz) < 100) & ((np.abs(z) < 1) | (np.abs(z) / R < math.tan(math.radians(6)))) & (dphi < 30) & (R > 6)


def lin_cov(D, m):
    """Variance of v_R and v_phi per star by linear propagation (pmra, pmdec correlated; parallax; rv)."""
    args = [D[k][m] for k in ("ra", "dec", "plx", "pmra", "pmdec", "rv")]
    base = galcen(*args)
    J = {}
    for j, (k, step) in enumerate((("plx", 1e-4), ("pmra", 1e-3), ("pmdec", 1e-3), ("rv", 1e-2))):
        idx = {"plx": 2, "pmra": 3, "pmdec": 4, "rv": 5}[k]
        a = list(args); a[idx] = a[idx] + step
        out = galcen(*a); J[k] = ((out[3] - base[3]) / step, (out[4] - base[4]) / step)
    sa, sd, rho, sp, sr = D["epmra"][m], D["epmdec"][m], D["rho"][m], D["eplx"][m], D["erv"][m]
    var = []
    for q in (0, 1):
        v = (J["pmra"][q] * sa) ** 2 + (J["pmdec"][q] * sd) ** 2 + 2 * rho * J["pmra"][q] * J["pmdec"][q] * sa * sd \
            + (J["plx"][q] * sp) ** 2 + (J["rv"][q] * sr) ** 2
        var.append(v)
    return var[0], var[1]


def moments(R, vR, vphi, CRR, Cpp, edges):
    out = []
    for a, b in edges:
        k = (R >= a) & (R < b)
        out.append((k.sum(), R[k].mean(), vphi[k].mean(), np.mean(vR[k] ** 2) - np.mean(CRR[k]), np.mean(vphi[k] ** 2) - np.mean(Cpp[k])))
    return np.array(out)


def vc_from(M, h):
    N, Rm, mphi, vR2, vp2 = M.T
    return np.sqrt(np.clip(vp2 - vR2 * (1 - Rm / 3.0 - (Rm / h if np.isfinite(h) else 0.0)), 0, None))


def fit_h(M, sel=None):
    N, Rm, mphi, vR2, vp2 = M.T
    ok = vR2 > 0 if sel is None else (vR2 > 0) & sel
    A = np.polyfit(Rm[ok], np.log(vR2[ok]), 1)[0]
    return -1 / A if A < 0 else float("inf"), A


def main():
    cat, pm, j4, j3 = sys.argv[1:5]
    D3 = load(cat)
    R, phi, z, vR, vphi, vz = galcen(D3["ra"], D3["dec"], D3["plx"], D3["pmra"], D3["pmdec"], D3["rv"])
    d3 = disc_mask(D3, R, phi, z, vz)
    print(f"[frame check, DR3 columns] own transform vs Ou's file on the DR3 disc sample ({d3.sum()} stars): median |diff| "
          f"vR {np.median(np.abs(vR[d3] - D3['vr_ou'][d3])):.3f}, vphi {np.median(np.abs(vphi[d3] + D3['vphi_ou'][d3])):.3f}, "
          f"vz {np.median(np.abs(vz[d3] - D3['vz_ou'][d3])):.3f} km/s")
    D4 = with_dr4(D3, pm)
    R4, phi4, z4, vR4, vphi4, vz4 = galcen(D4["ra"], D4["dec"], D4["plx"], D4["pmra"], D4["pmdec"], D4["rv"])
    d4 = disc_mask(D4, R4, phi4, z4, vz4)
    print(f"[disc sample] DR3 {d3.sum()}, DR4 {d4.sum()}; in DR4 only {int((d4 & ~d3).sum())}; in DR3 only {int((d3 & ~d4).sum())}")
    for tag, mm in (("in DR4 disc only", d4 & ~d3), ("in DR3 disc only", d3 & ~d4)):
        for i in np.where(mm)[0]:
            print(f"   {tag}: id {D3['sid'][i]} R {R4[i]:.2f} kpc z {z4[i]:+.2f}; vz DR3 {vz[i]:+.1f} -> DR4 {vz4[i]:+.1f}; vphi {vphi[i]:.1f} -> {vphi4[i]:.1f}; "
                  f"vR {vR[i]:+.1f} -> {vR4[i]:+.1f}; pm DR3 ({D3['pmra'][i]:.3f}, {D3['pmdec'][i]:.3f}) DR4 ({D4['pmra'][i]:.3f}, {D4['pmdec'][i]:.3f}); "
                  f"ang {D4['ang'][i]:.1f} mas, |dG| {D4['dG'][i]:.3f}; parallax {D3['plx'][i]:.4f} +- {D3['eplx'][i]:.4f} mas")
    S4 = json.load(open(j4)); S3 = json.load(open(j3))
    edges = [tuple(e) for e in S4["edges"]]
    m = d4
    CRR, Cpp = lin_cov(D4, m)
    M = moments(R4[m], vR4[m], vphi4[m], CRR, Cpp, edges)
    h_all, A_all = fit_h(M)
    sel = M[:, 1] < 34.5
    h_cut, A_cut = fit_h(M, sel)
    print(f"[scale length] own fit over all {len(edges)} DR4 bins: slope A {A_all:+.5f} /kpc -> h {h_all}; without the bin beyond 34.5 kpc: A {A_cut:+.5f} -> h {h_cut:.2f} kpc")
    print(f"[the outermost DR4 bin] {edges[-1]}: N {int(M[-1, 0])}, <R> {M[-1, 1]:.2f}, <v_R^2> {M[-1, 3]:.0f} (km/s)^2, <v_phi^2> {M[-1, 4]:.0f}; "
          f"previous bin <v_R^2> {M[-2, 3]:.0f}")
    vc_inf = vc_from(M, h_all); vc_cut = vc_from(M, h_cut)
    print("\n[three bins and more] own numbers vs the script's sb1_dr4.json (scored run, h as the script fitted it)")
    print("  bin            N    <R>    <v_phi>   own v_c(h=script's)  script v_c   diff    own v_c(h fitted R<34.5)  shift")
    hs = S4["h_vR2"]
    vc_s = vc_from(M, hs if hs is not None else float("inf"))
    for i, (a, b) in enumerate(edges):
        if not (7.5 <= a < 8.5 or 14.5 <= a < 15.5 or 19.5 <= a < 20.5 or a >= 27.5 or i % 6 == 0):
            continue
        print(f"  [{a:4.1f},{b:4.1f}) {int(M[i, 0]):5d} {M[i, 1]:6.2f} {M[i, 2]:8.2f}   {vc_s[i]:8.2f}            {S4['vc'][i]:8.2f}  {vc_s[i] - S4['vc'][i]:+6.2f}    {vc_cut[i]:8.2f}               {vc_cut[i] - vc_s[i]:+5.2f}")
    diff = vc_s - np.array(S4["vc"])
    print(f"  all {len(edges)} bins: max |own - script| {np.max(np.abs(diff)):.3f} km/s (bin {edges[int(np.argmax(np.abs(diff)))]}); "
          f"median |diff| {np.median(np.abs(diff)):.3f}")
    sh = vc_cut - vc_s
    inner = M[:, 1] <= 27.5
    print(f"  effect of h (inf -> {h_cut:.2f} kpc) on v_c for bins with R <= 27.5: min {sh[inner].min():+.2f}, max {sh[inner].max():+.2f}, "
          f"at ~8 kpc {sh[4]:+.2f}, ~15 kpc {sh[18]:+.2f}, ~20 kpc {sh[28]:+.2f}, ~26.9 kpc {sh[inner][-1]:+.2f} km/s")
    # DR3 for reference: own estimator on the DR3 gate run's own bins
    e3 = [tuple(e) for e in S3["edges"]]
    C3R, C3p = lin_cov(D3, d3)
    M3 = moments(R[d3], vR[d3], vphi[d3], C3R, C3p, e3); h3, A3 = fit_h(M3)
    v3 = vc_from(M3, h3)
    print(f"\n[DR3 reference] own fit h {h3:.2f} kpc (script's DR3 gate run {S3['h_vR2']:.2f}); max |own - script| v_c over {len(e3)} bins "
          f"{np.max(np.abs(v3 - np.array(S3['vc']))):.3f} km/s")


if __name__ == "__main__":
    main()
