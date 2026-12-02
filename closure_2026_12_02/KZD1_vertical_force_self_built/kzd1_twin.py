#!/usr/bin/env python3
"""KZD1 twins (criteria section 7): T1 recovery, T2 tilt, T3 bite (KZD1_MUTATE=1), plus K3 (frame vs astropy).

Truth: CFG553's NFW B1_s1 field (its sealed machinery, read-only). Tracer: two exponential discs (h_z 0.30 / 0.90 kpc,
85:15 at the plane, h_R 2.6 kpc), each in exact vertical Jeans equilibrium in the true K_z; sigma_R = 1.6 sigma_z.
Mock observables pass the same selection and code path as the data, with DR4-like errors.
Run: nice -n 10 python3 -B kzd1_twin.py [T1|T2|T3|all]
"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[_v] = "2"
import sys, io, json, math, contextlib, subprocess
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, HERE)
import kzd1_core as K

C553 = os.path.join(ROOT, "campaign_fresh_gravity", "CFG553_sealed_gaia_dr4_predictions")
src = open(os.path.join(C553, "cfg553_predict.py")).read()
head = src.split("\n# ------------------------------------------------------------------ controls\nP(")[0]
_LINE = "CR, CV, CE = parse_compilation(REVIEW_TEX)"
_PH = "CR, CV, CE = np.array([10.0, 20.0]), np.array([220.0, 200.0]), np.array([5.0, 5.0])  # KZD1 placeholder"
head = head.replace("src = open(SRC532).read()", "src = open(SRC532).read(); assert src.count(_LINE) == 1; src = src.replace(_LINE, _PH)")
NS = {"__file__": os.path.join(C553, "cfg553_predict.py"), "__name__": "cfg553_head", "_LINE": _LINE, "_PH": _PH}
os.environ.pop("CFG553_MUTATE", None)
with contextlib.redirect_stdout(io.StringIO()):
    exec(compile(head, "cfg553_head", "exec"), NS)
TRUTH = NS["Pred"]("NFW", "B1_s1", "canonical")
KZU = NS["KZ_UNIT"]
assert abs(KZU - K.TWO_PI_G) / KZU < 1e-12

R0m = K.R0_MODEL
HZ, FR, HR = (0.30, 0.90), (0.85, 0.15), 2.6
RG = np.round(np.arange(1.0, 21.0 + 1e-9, 0.1), 3)
ZG = np.round(np.arange(0.0, 10.0 + 1e-9, 0.01), 3)


def kz_true(R, z):      # model frame
    return TRUTH.Kz(np.asarray(R, float), np.asarray(z, float))


KZG = np.array([kz_true(np.full_like(ZG, R), ZG) for R in RG])            # (nR, nz), (km/s)^2/kpc


def cumint_from_top(f):
    """integral from z to the top of the grid along the last axis (trapezoid)."""
    dz = np.diff(ZG)
    seg = 0.5 * (f[..., 1:] + f[..., :-1]) * dz
    c = np.concatenate([np.cumsum(seg[..., ::-1], axis=-1)[..., ::-1], np.zeros(f.shape[:-1] + (1,))], axis=-1)
    return c


def sigma_tables(tilt):
    """sigma_z^2 and sigma_Rz (for z >= 0) per component on (RG, ZG), Jeans-consistent with K_z (and the tilt term)."""
    out = []
    for h, fr in zip(HZ, FR):
        nu = fr * np.exp(-RG[:, None] / HR) * np.exp(-ZG[None, :] / h)
        s2 = cumint_from_top(nu * KZG) / nu
        srz = np.zeros_like(s2)
        if tilt:
            for _ in range(3):
                srz = (2.56 - 1.0) * s2 * ZG[None, :] / RG[:, None]
                T = np.gradient(RG[:, None] * nu * srz, RG, axis=0) / RG[:, None]       # (1/R) d(R nu s_Rz)/dR
                s2 = cumint_from_top(nu * KZG + T) / nu
            srz = 1.56 * s2 * ZG[None, :] / RG[:, None]
        out.append((s2, srz))
    return out


def interp2(tab, R, z):
    iR = np.clip(np.searchsorted(RG, R) - 1, 0, len(RG) - 2); iz = np.clip(np.searchsorted(ZG, z) - 1, 0, len(ZG) - 2)
    tR = (R - RG[iR]) / (RG[iR + 1] - RG[iR]); tz = (z - ZG[iz]) / (ZG[iz + 1] - ZG[iz])
    return ((1 - tR) * (1 - tz) * tab[iR, iz] + tR * (1 - tz) * tab[iR + 1, iz] + (1 - tR) * tz * tab[iR, iz + 1] + tR * tz * tab[iR + 1, iz + 1])


def inverse_frame(x, y, z, vx, vy, vz, cfg):
    """Galactocentric -> heliocentric Galactic l, b, d, pm_l*, pm_b, rv (inverse of kzd1_core.galactocentric)."""
    R0, zs = cfg["R0"], cfg["zsun"]; th = math.asin(zs / R0); c, s = math.cos(th), math.sin(th)
    vs = cfg["vsun"]; vx, vy, vz = vx - vs[0], vy - vs[1], vz - vs[2]
    x0 = c * x - s * z; zh = s * x + c * z; xh = x0 + R0; yh = y
    vxh = c * vx - s * vz; vzh = s * vx + c * vz; vyh = vy
    d = np.sqrt(xh ** 2 + yh ** 2 + zh ** 2); l = np.degrees(np.arctan2(yh, xh)) % 360; b = np.degrees(np.arcsin(zh / d))
    lr, br = np.radians(l), np.radians(b); cl, sl, cb, sb = np.cos(lr), np.sin(lr), np.cos(br), np.sin(br)
    rv = vxh * cb * cl + vyh * cb * sl + vzh * sb
    vl = -vxh * sl + vyh * cl
    vb = -vxh * sb * cl - vyh * sb * sl + vzh * cb
    return l, b, d, vl / (K.AK * d), vb / (K.AK * d), rv


def gal_to_icrs_pm(l, b, pml, pmb):
    ra, dec = K.lb_to_radec(l, b)
    a1, b1, _, _ = K.pm_icrs_to_gal(ra, dec, np.ones_like(ra), np.zeros_like(ra))
    a2, b2, _, _ = K.pm_icrs_to_gal(ra, dec, np.zeros_like(ra), np.ones_like(ra))
    det = a1 * b2 - a2 * b1
    return ra, dec, (b2 * pml - a2 * pmb) / det, (-b1 * pml + a1 * pmb) / det


def make_mock(tilt, n_target=int(os.environ.get("KZD1_TWIN_N", "1500000")), seed=11):
    cfg = dict(K.BASE_CFG); sc = cfg["R0"] / R0m
    tabs = sigma_tables(tilt)
    rng = np.random.default_rng(seed)
    cols = {k: [] for k in ("l", "b", "parallax", "parallax_error", "pmra", "pmdec", "pmra_error", "pmdec_error", "radial_velocity",
                            "radial_velocity_error", "phot_g_mean_mag", "bp_rp", "ruwe", "pmra_pmdec_corr")}
    nsel = 0; dm = 7.0
    while nsel < n_target:
        m = 3_000_000
        u = rng.uniform(-dm, dm, size=(m, 3)); r = np.linalg.norm(u, axis=1); u = u[(r <= dm) & (r > 0.01)]
        bdeg = np.degrees(np.arcsin(u[:, 2] / np.linalg.norm(u, axis=1)))
        u = u[np.abs(bdeg) >= 18.0]
        l = np.degrees(np.arctan2(u[:, 1], u[:, 0])); d = np.linalg.norm(u, axis=1); bb = np.degrees(np.arcsin(u[:, 2] / d))
        x, y, z, _, _, _ = K.galactocentric(l, bb, d, 0 * l, 0 * l, 0 * l, cfg)
        R = np.hypot(x, y); Rmod = R / sc; az = np.abs(z)
        comp = (rng.uniform(size=len(R)) < FR[1] * np.exp(-az / HZ[1]) / (FR[0] * np.exp(-az / HZ[0]) + FR[1] * np.exp(-az / HZ[1]))).astype(int)
        nu = (FR[0] * np.exp(-az / HZ[0]) + FR[1] * np.exp(-az / HZ[1])) * np.exp(-(Rmod - R0m) / HR)
        keep = rng.uniform(size=len(R)) < nu / 3.0
        x, y, z, R, Rmod, az, comp = x[keep], y[keep], z[keep], R[keep], Rmod[keep], az[keep], comp[keep]
        s2 = np.where(comp == 0, interp2(tabs[0][0], Rmod, az), interp2(tabs[1][0], Rmod, az))
        srz = np.where(comp == 0, interp2(tabs[0][1], Rmod, az), interp2(tabs[1][1], Rmod, az)) * np.sign(z)
        sR2 = 2.56 * s2
        g1, g2 = rng.normal(size=len(R)), rng.normal(size=len(R))
        vR = np.sqrt(sR2) * g1
        rr = np.clip(srz / np.sqrt(sR2 * s2), -0.99, 0.99)
        vz = np.sqrt(s2) * (rr * g1 + np.sqrt(1 - rr ** 2) * g2)
        vphi = 220.0 + 1.2 * np.sqrt(s2) * rng.normal(size=len(R))
        cphi, sphi = x / R, y / R
        vx = vR * cphi + vphi * sphi; vy = vR * sphi - vphi * cphi      # rotation in the Sun's sense
        ll, bb2, dd, pml, pmb, rv = inverse_frame(x, y, z, vx, vy, vz, cfg)
        Mabs = rng.uniform(-1.3, 1.3, size=len(R))
        G = Mabs + 5 * np.log10(dd) + 10
        ra, dec, pmra, pmdec = gal_to_icrs_pm(ll, bb2, pml, pmb)
        n = len(R)
        NZ = float(os.environ.get("KZD1_TWIN_NOISE", "1"))     # diagnostic only: scales every error (1 = as frozen)
        sp = np.full(n, 0.02 * max(NZ, 1e-6)); spm = np.full(n, 0.02 * max(NZ, 1e-6)); srv = np.full(n, 1.5 * max(NZ, 1e-6))
        cols["l"].append(ll); cols["b"].append(bb2)
        cols["parallax"].append(1.0 / dd + sp * rng.normal(size=n)); cols["parallax_error"].append(sp)
        cols["pmra"].append(pmra + spm * rng.normal(size=n)); cols["pmdec"].append(pmdec + spm * rng.normal(size=n))
        cols["pmra_error"].append(spm); cols["pmdec_error"].append(spm); cols["pmra_pmdec_corr"].append(np.zeros(n))
        rvo = rv + srv * rng.normal(size=n); rvo[rng.uniform(size=n) < 0.25] = np.nan
        cols["radial_velocity"].append(rvo); cols["radial_velocity_error"].append(srv)
        cols["phot_g_mean_mag"].append(G); cols["bp_rp"].append(np.full(n, 1.2)); cols["ruwe"].append(np.full(n, 1.0))
        insel = (np.abs(bb2) >= 20) & (dd <= 6.3) & (np.abs(Mabs) <= 1.0)
        nsel += int(insel.sum())
    return {k: np.concatenate(v) for k, v in cols.items()}


def truth_cells():
    return {c: float(kz_true(np.array([c[0]]), np.array([c[1]]))[0] / K.TWO_PI_G)
            for c in [(R, z) for R in K.P1_R for z in K.P1_Z] + [(R0m, z) for z in K.R0_Z]}


def run(tag, tilt, nboot=40):
    cfg = dict(K.BASE_CFG)
    T = make_mock(tilt)
    S = K.prepare(T, cfg)
    res = K.measure(S, cfg)
    tru = truth_cells()
    rng = np.random.default_rng(2)
    boots = []
    for _ in range(nboot):
        w = rng.poisson(1.0, size=S["N"]).astype(float)
        boots.append(K.measure(S, cfg, w))
    lines, fb = [], []
    for c in tru:
        if res[c] is None:
            lines.append(f"  cell R {c[0]:6.3f} z {c[1]:.1f}: NOT MEASURED"); continue
        bs = [b[c]["Kz"] for b in boots if b[c] is not None]
        sd = float(np.std(bs)) if len(bs) > 3 else float("nan")
        f = res[c]["Kz"] / tru[c] - 1; fb.append(f)
        lines.append(f"  cell R {c[0]:6.3f} z {c[1]:.1f}: K_z/2piG {res[c]['Kz']:7.2f} +- {sd:5.2f}  truth {tru[c]:7.2f}  bias {100 * f:+6.2f} %  "
                     f"tilt {res[c]['T']:+6.2f}  dlnR {res[c]['dlnR']:+.3f}{' (default)' if res[c]['dlnR_default'] else ''}  slices {res[c]['nsl']}")
    r0 = res[(R0m, 1.1)]
    sd0 = float(np.std([b[(R0m, 1.1)]["Kz"] for b in boots if b[(R0m, 1.1)] is not None]))
    med = float(np.median(np.abs(fb)))
    f0 = r0["Kz"] / tru[(R0m, 1.1)] - 1
    ok = med <= 0.03 and abs(r0["Kz"] - tru[(R0m, 1.1)]) <= 2 * sd0 and abs(f0) <= 0.05
    head = (f"{tag} ({'tilted' if tilt else 'no tilt'}{', MUTATE' if K.MUTATE else ''}): {S['N']} tracer stars in the selection, {int(S['kin'].sum())} kinematic; "
            f"MEASURED {len(fb)} of {len(tru)} cells; median |bias| {100 * med:.2f} %; K_z(R0, 1.1) {r0['Kz']:.2f} +- {sd0:.2f} vs truth "
            f"{tru[(R0m, 1.1)]:.2f} ({100 * f0:+.2f} %) -> {'PASS' if ok else 'FAIL'}")
    extra = ""
    if tilt and not K.MUTATE:
        cfg0 = dict(cfg, tilt=False); r00 = K.measure(S, cfg0)
        dif = [r00[c]["Kz"] - res[c]["Kz"] for c in res if res[c] is not None and r00[c] is not None]
        med0 = float(np.median([abs(r00[c]["Kz"] / tru[c] - 1) for c in res if r00[c] is not None]))
        extra = f"  T = 0 run: median |bias| {100 * med0:.2f} %, max |shift| {max(abs(x) for x in dif):.2f} Msun/pc^2 -> the T = 0 run {'DIFFERS' if max(abs(x) for x in dif) > 0.05 else 'DOES NOT DIFFER'}"
        ok = ok and max(abs(x) for x in dif) > 0.05
    return ok, head, lines, extra


if __name__ == "__main__":
    which = sys.argv[1] if len(sys.argv) > 1 else "all"
    out = []
    if which in ("T1", "all"):
        ok, h, L, _ = run("T1", False); out += [h] + L
    if which in ("T2", "all"):
        ok2, h, L, e = run("T2", True); out += [h] + L + [e]
    print("\n".join(out))
