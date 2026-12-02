#!/usr/bin/env python3
"""ARA3 family A -- wide-binary gate G2: isotropic external-field response through the FROZEN estimator.

Criteria: FROZEN_CRITERIA.md (66d7bdf9e0). The Gaia DR4 wide-binary fit carried NO registered label when this was
written; tonight's fit lines are printed as distances in units of their own error, never as support.
kappa = 1/2 FITTED. Footings never pooled. Adopts nothing.

Route: Amendment 10's PART D (prep_2026/gaia_dr4_prep/aqual_efe_full_solve_2026.py), mirrored here function for
function (make_population_oriented, vtilde_injected, run_fit_case, the debias control C1, the composition grades and
the exact two-body quadrature that defines f_tm), with the frozen estimator imported untouched
(wide_binary_pipeline.model_medians / bin_medians / fit_gamma). Only the injected boost table changes: it is isotropic
(no dependence on the angle to the external field) and is the family's own spherical response:

  A-iii-Q (QUMOND form):  B(y) = nu( sqrt(y^2 + y_eN^2) )
  A-iii-A (AQUAL form):   B(y) = x / y  with  x mu( sqrt(x^2 + x_e^2) ) = y,  x_e = g_e,obs / a0
  A-ii (rescaled a0):     B(y) = nu( y / f ),  f = a0_eff / a0 (base seed only, a scan)
  TWIN T2:                B(y) = nu(y)  (external argument removed)

Usage: OMP_NUM_THREADS=1 nice -n 10 python3 -I -B ara3a_wb.py [--quick]
"""
import json, math, os, sys, time
from multiprocessing import Pool
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, os.path.join(REPO, "prep_2026", "gaia_dr4_prep"))
import wide_binary_pipeline as wbp  # noqa: E402  (frozen estimator, imported untouched)

QUICK = "--quick" in sys.argv
T0 = time.time()


def nu(y):
    y = np.asarray(y, dtype=float)
    s = np.sqrt(np.maximum(y, 1e-300))
    return 1.0 / (1.0 - np.exp(-s))


def dnu_dy(y):
    y = np.asarray(y, dtype=float)
    s = np.sqrt(np.maximum(y, 1e-300))
    u = 1.0 - np.exp(-s)
    return -(np.exp(-s) / (2.0 * s)) / u ** 2


_YT = np.logspace(-10, 10, 40001)
_XT = _YT * nu(_YT)


def y_of_x(x):
    return np.exp(np.interp(np.log(np.asarray(x, float)), np.log(_XT), np.log(_YT)))


def mu_of_x(x):
    return y_of_x(x) / np.asarray(x, float)


A0 = {"canonical": wbp.A0_CAN, "alt": wbp.A0_ALT}
X_EXT = {f: wbp.GEXT_PHYS / A0[f] for f in A0}
Y_EXT = {f: float(y_of_x(X_EXT[f])) for f in A0}
REGISTERED_A9 = {"canonical": 1.2139, "alt": 1.2592}
BAND = {"canonical": (1.1614, 1.1814), "alt": (1.1917, 1.2267)}
FIT = {"canonical": (1.1375, 0.0475), "alt": (1.1575, 0.0487)}


# ------------------------------------------------------------------ the family's isotropic kernels nu_t(y)
def make_kernel(f, model, fscale=1.0):
    """returns (nu_t, dnu_t) as functions of the internal Newtonian y (total-mass or per-body)."""
    yE, xE = Y_EXT[f], X_EXT[f]
    if model == "iQ":
        def nt(y):
            A = np.sqrt(np.asarray(y, float) ** 2 + yE ** 2)
            return nu(A)

        def dnt(y):
            y = np.asarray(y, float); A = np.sqrt(y ** 2 + yE ** 2)
            return dnu_dy(A) * y / A
        return nt, dnt
    if model == "iP1":
        # A-iv (DEPARTURES D1): linear-sum argument nu(y + y_eN), the orientation maximum of |g_N,int + g_N,ext|
        return (lambda y: nu(np.asarray(y, float) + yE)), (lambda y: dnu_dy(np.asarray(y, float) + yE))
    if model == "iA":
        # solve x mu(sqrt(x^2+xE^2)) = y on a table; x mu(.) is increasing in x (checked below)
        xs = np.logspace(-8, 8, 20001)
        ys = xs * mu_of_x(np.sqrt(xs ** 2 + xE ** 2))
        assert np.all(np.diff(ys) > 0), "A-iii-A spherical relation not monotonic"
        ly, lb = np.log(ys), np.log(xs / ys)

        def nt(y):
            return np.exp(np.interp(np.log(np.maximum(np.asarray(y, float), 1e-300)), ly, lb))

        def dnt(y):
            y = np.asarray(y, float); h = 1e-4
            return (nt(y * (1 + h)) - nt(y * (1 - h))) / (2 * h * y)
        return nt, dnt
    if model == "ii":
        return (lambda y: nu(np.asarray(y, float) / fscale)), (lambda y: dnu_dy(np.asarray(y, float) / fscale) / fscale)
    if model == "T2":
        return nu, dnu_dy
    if model == "N":
        return (lambda y: np.ones_like(np.asarray(y, float))), (lambda y: np.zeros_like(np.asarray(y, float)))
    raise ValueError(model)


# ------------------------------------------------------------------ Amendment 10 PART C2 quadrature, kernel as input
def exact_two_body(y_tot, q, nt, dnt, nrho=480, nz=960):
    Mt = 1.0
    M1, M2 = Mt / (1 + q), q * Mt / (1 + q)
    r0 = np.sqrt(Mt / y_tot)
    z1, z2 = -r0 / 2, r0 / 2
    rmax = 3.0e3 * max(r0, 1.0)
    rho = np.logspace(np.log10(1e-3 * r0), np.log10(rmax), nrho)
    zp = np.logspace(np.log10(1e-3 * r0), np.log10(rmax), nz // 2)
    z = np.concatenate([-zp[::-1], zp])
    RHO, Z = np.meshgrid(rho, z, indexing="ij")
    d1r, d1z = RHO, Z - z1
    d2r, d2z = RHO, Z - z2
    s1 = np.sqrt(d1r ** 2 + d1z ** 2)
    s2 = np.sqrt(d2r ** 2 + d2z ** 2)
    gr = -(M1 * d1r / s1 ** 3 + M2 * d2r / s2 ** 3)
    gz = -(M1 * d1z / s1 ** 3 + M2 * d2z / s2 ** 3)
    gm = np.hypot(gr, gz)
    Jrr = -(M1 * (1 / s1 ** 3 - 3 * d1r ** 2 / s1 ** 5) + M2 * (1 / s2 ** 3 - 3 * d2r ** 2 / s2 ** 5))
    Jzz = -(M1 * (1 / s1 ** 3 - 3 * d1z ** 2 / s1 ** 5) + M2 * (1 / s2 ** 3 - 3 * d2z ** 2 / s2 ** 5))
    Jrz = -(M1 * (-3 * d1r * d1z / s1 ** 5) + M2 * (-3 * d2r * d2z / s2 ** 5))
    dgm_r = (gr * Jrr + gz * Jrz) / np.maximum(gm, 1e-300)
    dgm_z = (gr * Jrz + gz * Jzz) / np.maximum(gm, 1e-300)
    S = -dnt(gm) * (dgm_r * gr + dgm_z * gz)

    def a_ph_z(zstar):
        dz = zstar - Z
        ker = dz * RHO / np.maximum(RHO ** 2 + dz ** 2, 1e-300) ** 1.5
        return -0.5 * np.trapz(np.trapz(S * ker, rho, axis=0), z)

    a_rel = Mt / r0 ** 2 + (a_ph_z(z1) - a_ph_z(z2))
    eps_ex = a_rel / (Mt / r0 ** 2) - 1.0
    eps_tm = float(nt(y_tot)) - 1.0
    return eps_ex, eps_tm


Y_BENCH = np.array([3.162, 5.62, 10.0, 17.8, 31.6])
LY_BENCH = np.log10(Y_BENCH)


def f_tm_table(nt, dnt):
    rows, raw = [], []
    for yv in Y_BENCH:
        r = []
        for q in (0.3, 0.5, 0.7, 1.0):
            e_ex, e_tm = exact_two_body(yv, q, nt, dnt)
            r.append(e_tm / e_ex)
            raw.append((float(yv), q, e_ex, e_tm))
        rows.append(np.median(r))
    return np.maximum(np.array(rows), 1.0), raw


# ------------------------------------------------------------------ Amendment 10 PART D, mirrored
def make_population_oriented(N, rng, a0):
    dr4 = True
    M1 = rng.uniform(0.45, 1.25, N)
    q = rng.uniform(0.30, 1.00, N)
    M2 = np.clip(q * M1, 0.15, None)
    Mt = M1 + M2
    d = (rng.uniform(25. ** 3, 250. ** 3, N)) ** (1 / 3.)
    p = -0.6
    lo, hi = (2 * 0.5) ** p, (30 * 2.0) ** p
    a_sma = (rng.uniform(hi, lo, N)) ** (1 / p) * wbp.KAU
    e = np.sqrt(rng.uniform(0, 1, N))
    Ma = rng.uniform(0, 2 * np.pi, N)
    E = Ma.copy()
    for _ in range(60):
        E -= (E - e * np.sin(E) - Ma) / (1 - e * np.cos(E))
    n_ = np.sqrt(wbp.G * Mt * wbp.MSUN / a_sma ** 3)
    b_ = a_sma * np.sqrt(1 - e ** 2)
    xo, yo = a_sma * (np.cos(E) - e), b_ * np.sin(E)
    Ed = n_ / (1 - e * np.cos(E))
    vxo, vyo = -a_sma * np.sin(E) * Ed, b_ * np.cos(E) * Ed
    Om, w = rng.uniform(0, 2 * np.pi, N), rng.uniform(0, 2 * np.pi, N)
    ci = rng.uniform(-1, 1, N)
    si = np.sqrt(1 - ci ** 2)
    cO, sO, cw, sw = np.cos(Om), np.sin(Om), np.cos(w), np.sin(w)
    Pv = np.stack([cO * cw - ci * sO * sw, sO * cw + ci * cO * sw, si * sw])
    Qv = np.stack([-cO * sw - ci * sO * cw, -sO * sw + ci * cO * cw, si * cw])
    r3 = xo * Pv + yo * Qv
    v3 = vxo * Pv + vyo * Qv
    r3d = np.linalg.norm(r3, axis=0)
    s_proj = np.hypot(r3[0], r3[1])
    g_true = wbp.G * Mt * wbp.MSUN / r3d ** 2
    eh = rng.standard_normal((3, N))   # kept so the rng call order mirrors Amendment 10 (unused: isotropic boost)
    G1 = wbp.MG_of_mass(M1) + 5 * np.log10(d / 10.)
    G2 = wbp.MG_of_mass(M2) + 5 * np.log10(d / 10.)
    spm = np.sqrt(wbp.sigma_pm(G1, dr4) ** 2 + wbp.sigma_pm(G2, dr4) ** 2)
    splx = 1 / np.sqrt(wbp.sigma_plx(G1, dr4) ** -2 + wbp.sigma_plx(G2, dr4) ** -2)
    plx = 1000. / d
    d_obs = 1000. / (plx + splx * rng.standard_normal(N))
    dkpc = d / 1000.
    pmx, pmy = v3[0] / (4.74e3 * dkpc), v3[1] / (4.74e3 * dkpc)
    npmx, npmy = spm * rng.standard_normal(N), spm * rng.standard_normal(N)
    s_obs = s_proj * (d_obs / d)
    M_obs = Mt * (1 + 0.05 * rng.standard_normal(N))
    sel = ((s_obs > 2 * wbp.KAU) & (s_obs < 30 * wbp.KAU) & (d < 250.)
           & (np.maximum(G1, G2) < 17.) & (d_obs > 0) & (M_obs > 0.2))
    return dict(pmx=pmx[sel], pmy=pmy[sel], npmx=npmx[sel], npmy=npmy[sel],
                d_obs=d_obs[sel], s_obs=s_obs[sel], M_obs=M_obs[sel], g_true=g_true[sel],
                M1=M1[sel], M2=M2[sel], Mt=Mt[sel], r3d=r3d[sel],
                g_proj=wbp.G * M_obs[sel] * wbp.MSUN / s_obs[sel] ** 2,
                vc_obs=np.sqrt(wbp.G * M_obs[sel] * wbp.MSUN / s_obs[sel] ** 2 * s_obs[sel]))


def vtilde_injected(pop, gamma_sys):
    vX = (gamma_sys * pop['pmx'] + pop['npmx']) * 4.74e3 * (pop['d_obs'] / 1000.)
    vY = (gamma_sys * pop['pmy'] + pop['npmy']) * 4.74e3 * (pop['d_obs'] / 1000.)
    return np.hypot(vX, vY) / pop['vc_obs']


def gamma_iso(pop, a0, nt, composition, F_TM=None):
    y1 = wbp.G * pop['M1'] * wbp.MSUN / pop['r3d'] ** 2 / a0
    y2 = wbp.G * pop['M2'] * wbp.MSUN / pop['r3d'] ** 2 / a0
    yt = np.maximum(y1 + y2, 1e-12)
    if composition == "perstar":
        B = (nt(y2) * pop['M2'] + nt(np.maximum(y1, 1e-12)) * pop['M1']) / pop['Mt']
    else:
        B = nt(yt)
        if composition == "corrected":
            fc = np.where(yt >= Y_BENCH[0], np.interp(np.log10(yt), LY_BENCH, F_TM), 1.0)
            B = 1.0 + (B - 1.0) / fc
    return np.sqrt(np.maximum(B, 0.0))


def run_fit_case(pop, gam, mod, a0, rng):
    vt = vtilde_injected(pop, gam)
    logy = np.log10(pop['g_proj'] / a0)
    med_d, sig_d, _ = wbp.bin_medians(logy, vt, boot=200, rng=rng)
    g, sg, chi2, nb, kap = wbp.fit_gamma(med_d, sig_d, mod, wbp.GRID)
    return float(g), float(sg), float(kap)


N_PRE = 140000


def one_seed(args):
    f, seed, base, FTM = args
    a0 = A0[f]
    rng = np.random.default_rng(seed)
    pop_d = make_population_oriented(N_PRE, rng, a0)
    keep = rng.permutation(len(pop_d['pmx']))[:30000]
    pop_d = {k: v[keep] for k, v in pop_d.items()}
    pop_m = wbp.make_population(400000, rng, dr4=True)
    mod = wbp.model_medians(pop_m, a0, wbp.GRID, rng)
    tgt = REGISTERED_A9[f]
    g_iso = wbp.gamma_of_y(pop_d['g_true'] / a0, tgt, wbp.y_extN(a0))
    gC1 = run_fit_case(pop_d, g_iso, mod, a0, rng)
    bias = gC1[0] - tgt
    out = dict(seed=seed, bias=bias, C1_raw=gC1)
    nN, _ = make_kernel(f, "N")
    gN = run_fit_case(pop_d, gamma_iso(pop_d, a0, nN, "totalmass"), mod, a0, rng)
    out["newton"] = (gN[0] - bias, gN[1], gN[2])
    for model in ("iQ", "iA", "iP1"):
        nt, _ = make_kernel(f, model)
        for comp in ("totalmass", "corrected", "perstar"):
            g = run_fit_case(pop_d, gamma_iso(pop_d, a0, nt, comp, FTM[model]), mod, a0, rng)
            out[f"{model}_{comp}"] = (g[0] - bias, g[1], g[2])
    nt, _ = make_kernel(f, "T2")
    g = run_fit_case(pop_d, gamma_iso(pop_d, a0, nt, "totalmass"), mod, a0, rng)
    out["T2_totalmass"] = (g[0] - bias, g[1], g[2])
    if base:
        for fs in (0.05, 0.1, 0.2, 0.3, 0.5, 1.0):
            nt, _ = make_kernel(f, "ii", fs)
            g = run_fit_case(pop_d, gamma_iso(pop_d, a0, nt, "totalmass"), mod, a0, rng)
            out[f"ii_f{fs}"] = (g[0] - bias, g[1], g[2])
        # per-bin boost profile of the injected A-iii-Q table vs separation (solar-type pair, Mt = 2 Msun)
    return f, out


def main():
    res = {"criteria": "66d7bdf9e0", "Y_EXT": Y_EXT, "X_EXT": X_EXT, "kernels": {}}
    print("ARA3 family A -- G2 wide binaries through the frozen estimator. The DR4 fit carried no registered label.")
    print(f"  y_eN canonical {Y_EXT['canonical']:.5f} (A10 A1: 1.28903), alt {Y_EXT['alt']:.5f} (0.99240)")
    ok_A1 = abs(Y_EXT["canonical"] - 1.28903) < 1e-3 and abs(Y_EXT["alt"] - 0.99240) < 1e-3
    print(f"  [{'PASS' if ok_A1 else 'FAIL'}] K0 closure inversion reproduces Amendment 10 A1")
    FTMs, checks = {}, {"K0": ok_A1}
    for f in A0:
        FTMs[f] = {}
        for model in ("iQ", "iA", "iP1"):
            nt, dnt = make_kernel(f, model)
            # quadrature control: q -> 0 returns the single-mass value nt(y) - 1
            errs = []
            for yv in (1.0, 10.0):
                e_ex, e_tm = exact_two_body(yv, 1e-6, nt, dnt)
                errs.append(abs((1 + e_ex) / float(nt(yv)) - 1.0))
            ftm, raw = f_tm_table(nt, dnt)
            FTMs[f][model] = ftm
            ok = errs[0] < 0.01 and errs[1] < 0.05
            checks[f"K1_{f}_{model}"] = ok
            print(f"  [{'PASS' if ok else 'FAIL'}] K1 {f} {model}: q->0 control |exact/nt-1| = {errs[0]:.4f} (y=1), "
                  f"{errs[1]:.4f} (y=10); f_tm = {', '.join(f'{v:.2f}' for v in ftm)} at y = 3.2-31.6")
            # boost at separations for an equal-mass solar pair (Mt = 2 Msun), r = s (3D)
            s_kau = np.array([2, 3, 5, 7, 10, 15, 20, 30.])
            y_s = wbp.G * 2 * wbp.MSUN / (s_kau * wbp.KAU) ** 2 / A0[f]
            Bs = nt(y_s)
            res["kernels"][f"{f}_{model}"] = dict(f_tm=ftm.tolist(), q0_err=errs, f_tm_raw=raw,
                                                  s_kAU=s_kau.tolist(), y=y_s.tolist(), B=Bs.tolist(),
                                                  sqrtB=np.sqrt(Bs).tolist())
            print("        sqrt(B) at s = " + ", ".join(f"{s:.0f}:{v:.4f}" for s, v in zip(s_kau, np.sqrt(Bs)))
                  + " kAU (Mt = 2 Msun)")
    seeds = [4242] if QUICK else [4242, 1111, 2222, 3333, 5555, 7777]
    jobs = []
    for f in A0:
        for s in seeds:
            jobs.append((f, s + (0 if f == "canonical" else 1), s == 4242, FTMs[f]))
    with Pool(4) as pool:
        outs = pool.map(one_seed, jobs)
    res["seeds"] = {f: [o for ff, o in outs if ff == f] for f in A0}
    print()
    summ = {}
    for f in A0:
        rows = res["seeds"][f]
        base = [r for r in rows if r["seed"] in (4242, 4243)][0]
        lo, hi = BAND[f]; gf, sf = FIT[f]
        print(f"  [{f}] band {lo}-{hi}; tonight's fit {gf} +- {sf} (statistical only, no registered label)")
        summ[f] = {}
        for key in ("newton", "iQ_totalmass", "iQ_corrected", "iQ_perstar", "iA_totalmass", "iA_corrected",
                    "iA_perstar", "iP1_totalmass", "iP1_corrected", "iP1_perstar", "T2_totalmass"):
            v = np.array([r[key][0] for r in rows])
            c, rms = float(v.mean()), float(v.std(ddof=1)) if len(v) > 1 else float("nan")
            inband = lo <= c <= hi
            summ[f][key] = dict(centre=c, rms=rms, base=base[key][0], sigma_fit_base=base[key][1],
                                in_band=inband, dist_fit_sigma=(c - gf) / sf,
                                vs_floor=c - lo, vs_top=c - hi)
            print(f"    {key:14s} centre {c:.4f} rms {rms:.4f} (base {base[key][0]:.4f} +- {base[key][1]:.4f}) "
                  f"in band: {inband}; minus floor {c - lo:+.4f}, minus top {c - hi:+.4f}; "
                  f"(centre - fit)/sigma_fit = {(c - gf) / sf:+.2f}")
        for k in sorted(x for x in base if x.startswith("ii_f")):
            print(f"    A-ii {k[3:]:8s} base gamma {base[k][0]:.4f} +- {base[k][1]:.4f}")
            summ[f][k] = dict(base=base[k][0], sigma=base[k][1])
    res["summary"] = summ
    # controls and twins
    for f in A0:
        cN = summ[f]["newton"]["centre"]
        checks[f"K2_{f}_newton"] = abs(cN - 1.0) < 0.01
        print(f"  [{'PASS' if checks[f'K2_{f}_newton'] else 'FAIL'}] K2 {f}: Newton injection debiased centre "
              f"{cN:.4f} within 0.01 of 1")
        dT2 = summ[f]["T2_totalmass"]["centre"] - summ[f]["iQ_totalmass"]["centre"]
        bites = abs(dT2) > 0.03
        checks[f"T2_{f}_bites"] = bites
        print(f"  [{'BITES' if bites else 'DOES NOT BITE'}] TWIN T2 {f}: external argument removed moves gamma by "
              f"{dT2:+.4f} (needs > 0.03)")
    res["checks"] = checks
    res["runtime_s"] = time.time() - T0
    json.dump(res, open(os.path.join(HERE, "ara3a_wb.json" if not QUICK else "ara3a_wb_quick.json"), "w"), indent=1,
              default=lambda o: o.tolist() if hasattr(o, "tolist") else str(o))
    print(f"runtime {time.time() - T0:.0f} s; RESULT: {'checks PASS, twin bites' if all(checks.values()) else 'SOME CHECK FAILED'}")


if __name__ == "__main__":
    main()
