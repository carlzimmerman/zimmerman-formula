#!/usr/bin/env python3
"""ICG1 stage 2 (FROZEN_CRITERIA.md sections 3, 7; amendment A1): tilted-ring fits of IC 1613's HI velocity fields,
chi2(i) profile, bootstrap, halves, harmonic decomposition, ring curves for every geometry and velocity field, and the
2D known answers KA1 / KA2. No law appears here (law comparisons are in icg1_grade.py).

    OMP_NUM_THREADS=1 python3 -I -B icg1.py            -> icg1_2d.json, icg1_2d.out
    OMP_NUM_THREADS=1 python3 -I -B icg1.py --mutate   -> MU2 (receding half reflected) -> icg1_MUTATE_2d.*
kappa = 1/2 FITTED; not theory closed."""
import os, sys, json, math, time
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_v] = "1"
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from scipy.optimize import brentq
from scipy.ndimage import gaussian_filter
import icg1_tr as T

MUT = "--mutate" in sys.argv
TAG = "icg1_MUTATE_2d" if MUT else "icg1_2d"
OUT = []; T0 = time.time()
def P(s=""):
    print(s, flush=True); OUT.append(str(s))

VF = T.load_vf()
REF = dict(x0=0.0, y0=0.0, pa=T.OH_PA, inc=T.OH_I)

def pick_vf(name):
    if name == "GH": return VF["vgh"], VF["evgh"], VF["okgh"]
    if name == "Gauss": return VF["vg"], VF["evg"], VF["okg"]
    v = VF["mom1_" + name]; ok = np.isfinite(v) & VF["okgh"]           # release moment-1 on the same footprint
    return v, np.full_like(v, 2.0), ok

def setup(v, ev, ok, ref):
    R, c, s = T.geom_coords(VF["ex"], VF["ny"], ref)
    wedge = np.abs(c) >= math.sin(math.radians(20))
    edges = np.arange(10.0, 2000.0, 20.0)
    allpix = wedge & np.isfinite(R)
    nall = np.histogram(R[allpix], edges)[0]; nset = np.histogram(R[allpix & ok], edges)[0]
    fill = np.where(nall > 0, nset / np.maximum(nall, 1), 0)
    last = int(np.max(np.where(fill >= 0.4)[0])) if np.any(fill >= 0.4) else 0
    edges = edges[:last + 2]
    sel = ok & wedge & (R <= edges[-1]) & np.isfinite(v)
    return sel, edges, np.abs(c)[sel], fill[:last + 1]

def calibrate(tr, g0, vs0, free):
    """sigma_nc s.t. chi2/dof = 1 at the best fit (two iterations)."""
    g, vs = g0, vs0
    for _ in range(3):
        g, vs, chi = tr.fit(g, vs, free=free)
        dof = len(tr.v) - 2 * tr.nr - len(free)
        f = lambda sn: (setattr(tr, "sig_nc", sn), tr.solve(g, vs) / dof - 1)[1]
        if f(0.0) <= 0: tr.sig_nc = 0.0
        else: tr.sig_nc = brentq(f, 0.0, 100.0)
    g, vs, chi = tr.fit(g, vs, free=free)
    return g, vs, chi

def curve(tr, g, vs, fixV=None):
    chi, Vrot, Ve, eV, res, R, c, s, k = tr.solve(g, vs, fixV=fixV, return_all=True)
    eV = eV * math.sqrt(tr.ppb)
    # approaching / receding per ring
    half = {}
    for side, m in (("rec", c > 0), ("app", c < 0)):
        sub = T.TR(tr.ex[m], tr.ny[m], tr.v[m], tr.ev[m], tr.edges, tr.wfix[m], tr.sig_nc)
        _, Vh, *_ = sub.solve(g, vs, return_all=True); half[side] = Vh
    w = tr.w(); yv = tr.v - vs
    H = T.harmonics(yv, R, c, s, k, tr.nr, w)
    si = math.sin(math.radians(g["inc"]))
    Anc = np.sqrt(np.nansum(H[:, [2, 3, 4, 5, 6]] ** 2, 1)) / si
    npx = np.bincount(k, minlength=tr.nr)
    return dict(R=tr.centres.tolist(), V=Vrot.tolist(), Vrad=Ve.tolist(), eV=eV.tolist(), Vrec=half["rec"].tolist(),
                Vapp=half["app"].tolist(), Anc=Anc.tolist(), harm=H.tolist(), npix=npx.tolist(), chi=chi,
                geom=g, vsys=vs, sig_nc=tr.sig_nc)

def profile_i(tr, g, vs, grid, free=("x0", "y0", "pa", "vsys"), ref=None):
    """A5: multi-start at every i (previous-i solution, the given solution, the reference geometry); keep the lowest chi2."""
    out = []; gp, vp = dict(g), vs
    starts0 = [(dict(g), vs)]
    if ref is not None: starts0.append((dict(ref[0]), ref[1]))
    for inc in grid:
        best = None
        for gs, vss in [(gp, vp)] + starts0:
            g2, v2, chi = tr.fit(dict(gs, inc=inc), vss, free=free, inc=inc)
            if best is None or chi < best[2]: best = (g2, v2, chi)
        out.append((float(inc), best[2] / tr.ppb, best[0], best[1])); gp, vp = best[0], best[1]
    return out

def interval(prof, lvl=4.0):
    ch = np.array([p[1] for p in prof]); ii = np.array([p[0] for p in prof]); d = ch - ch.min()
    ok = ii[d <= lvl]; return float(ok.min()), float(ok.max()), float(ii[np.argmin(ch)]), d

def lglbs_grid(fn):
    """nearest-neighbour resample of an LGLBS 30" map onto the 6" grid."""
    from astropy.io import fits
    from astropy.wcs import WCS
    d = fits.getdata(fn).astype(float); d = d.reshape(d.shape[-2:]); w = WCS(fits.getheader(fn)).celestial
    dec = T.OH_DE + VF["ny"] / 3600.0; ra = T.OH_RA + VF["ex"] / 3600.0 / np.cos(np.radians(dec))
    x, y = w.world_to_pixel_values(ra, dec); xi = np.rint(x).astype(int); yi = np.rint(y).astype(int)
    ok = (xi >= 0) & (yi >= 0) & (xi < d.shape[1]) & (yi < d.shape[0])
    out = np.full(VF["ex"].shape, np.nan); out[ok] = d[yi[ok], xi[ok]]
    return out
LGL = os.path.join(T.EXT, "lglbs", "ic1613_C+D+tp_hi21cm_0p8kms_30as_")
def lglbs_vf():
    v = lglbs_grid(LGL + "strict_mom1.fits"); e = lglbs_grid(LGL + "strict_emom1.fits")
    if np.nanmedian(np.abs(v)) > 5000: v = v / 1e3; e = e / 1e3
    e = np.where(np.isfinite(e) & (e > 0), e, 2.0)
    ok = np.isfinite(v) & (v < -150) & (v > -320)
    return v, e, ok
def morph_inc(lglbs=False):
    """HI morphology: unweighted second moments of the region where the NA moment-0 map > 3 x its rms (outside the source)."""
    from astropy.io import fits
    if lglbs:
        d = lglbs_grid(LGL + "broad_mom0.fits")
    else:
        fn = os.path.join(T.LGJ, "IC1613_NA_X0_P_R.FITS"); d = fits.getdata(fn)[0, 0].astype(float)
        d = d[::4, ::4]                                                   # 6" sampling (same grid as the cube bins)
    fin = np.isfinite(d); dd = np.where(fin, d, 0)
    R = np.hypot(VF["ex"], VF["ny"])
    off = fin & (R > 1500)
    rms = float(np.std(dd[off])) if off.sum() > 100 else float(np.std(dd[fin]))
    sm = gaussian_filter(dd, 2.0)
    reg = sm > 3 * rms / 2.0
    # keep the connected structure near the centre
    from scipy.ndimage import label, binary_fill_holes
    lab, n = label(reg); cl = lab[np.unravel_index(np.argmin(np.where(reg, R, 1e9)), R.shape)]
    reg = binary_fill_holes(lab == cl)
    x = VF["ex"][reg]; y = VF["ny"][reg]; x = x - x.mean(); y = y - y.mean()
    C = np.cov(np.vstack([x, y])); w, V = np.linalg.eigh(C)
    q = math.sqrt(w[0] / w[1]); q0 = 0.2
    inc = math.degrees(math.acos(math.sqrt(max((q * q - q0 * q0) / (1 - q0 * q0), 0))))
    pa = (math.degrees(math.atan2(V[0, 1], V[1, 1]))) % 180
    return inc, q, pa, int(reg.sum())

def mock_vf(sel, ev, inc, Vfun, seed, g=None, vs=T.OH_VSYS, nc_rms=5.0):
    g = dict(REF) if g is None else dict(g); g["inc"] = inc
    R, c, s = T.geom_coords(VF["ex"], VF["ny"], g)
    rng = np.random.default_rng(seed)
    nc = gaussian_filter(rng.standard_normal(R.shape), 60 / 2.355 / T.PIX); nc *= nc_rms / np.std(nc[sel])
    v = vs + math.sin(math.radians(inc)) * Vfun(R) * c + nc + rng.standard_normal(R.shape) * np.nan_to_num(ev, nan=2.0)
    return v

def run_vf(name, v, ev, ok, do_profile=True, label=None, ref=REF, ppb=None):
    sel, edges, wfix, fill = setup(v, ev, ok, ref)
    tr = T.TR(VF["ex"][sel], VF["ny"][sel], v[sel], ev[sel], edges, wfix, 5.0)
    tr.ppb = T.PPB if ppb is None else ppb
    g0 = dict(ref)
    # orientation: PA or PA + 180, the one with positive rotation
    _, Vp, *_ = tr.solve(g0, T.OH_VSYS, return_all=True)
    if np.median(Vp) < 0: g0["pa"] += 180.0
    free = ("x0", "y0", "pa", "vsys", "inc")
    g, vs, chi = calibrate(tr, g0, T.OH_VSYS, free)
    res = dict(name=name, npix=int(sel.sum()), nbeams=float(sel.sum() / tr.ppb), edges=edges.tolist(), fill=fill.tolist(),
               sig_nc=tr.sig_nc, best=dict(geom=g, vsys=vs, chi_beam=chi / tr.ppb), ppb=tr.ppb)
    P(f"[{label or name}] pixels {sel.sum()} ({sel.sum()/tr.ppb:.0f} beams), rings {tr.nr} to {edges[-1]:.0f}\", sigma_nc {tr.sig_nc:.2f} km/s")
    P(f"   fit F (i free): i {g['inc']:.2f}  PA {g['pa']:.2f}  centre ({g['x0']:+.1f}, {g['y0']:+.1f})\"  Vsys {vs:.2f}")
    res["F"] = curve(tr, g, vs)
    if do_profile:
        grid = np.arange(10.0, 80.01, 1.0)
        prof = profile_i(tr, g, vs, grid, ref=(g0, T.OH_VSYS))
        jb = int(np.argmin([p[1] for p in prof]))
        if prof[jb][1] * tr.ppb < chi - 1e-6:          # A5: the free fit was a local minimum; restart F from the profile minimum
            g, vs, chi = tr.fit(dict(prof[jb][2], inc=prof[jb][0]), prof[jb][3], free=free)
            res["best"] = dict(geom=g, vsys=vs, chi_beam=chi / tr.ppb, restarted=True)
            res["F"] = curve(tr, g, vs)
            P(f"   (A5) F restarted from the profile minimum: i {g['inc']:.2f}  PA {g['pa']:.2f}  centre ({g['x0']:+.1f}, {g['y0']:+.1f})\"  Vsys {vs:.2f}")
            prof = profile_i(tr, g, vs, grid, ref=(g0, T.OH_VSYS))
        lo, hi, ib, d = interval(prof)
        res["profile"] = dict(i=[p[0] for p in prof], dchi=d.tolist(), lo2=lo, hi2=hi, best=ib,
                              lo1=interval(prof, 1.0)[0], hi1=interval(prof, 1.0)[1])
        res["curves_i"] = {f"{p[0]:.0f}": curve(tr, p[2], p[3]) for p in prof}
        P(f"   chi2(i) profile (per beam): best {ib:.0f}, 1-sigma {res['profile']['lo1']:.0f}-{res['profile']['hi1']:.0f}, 2-sigma {lo:.0f}-{hi:.0f} deg; "
          f"Delta chi2 at i 18/20/25/30: {d[8]:.1f} / {d[10]:.1f} / {d[15]:.1f} / {d[20]:.1f}")
    return res, tr, sel

def main():
    res = {"meta": dict(PPB=T.PPB, beam=[T.BMAJ, T.BMIN], pix=T.PIX)}
    P(f"ICG1 2D {'MUTATE ' if MUT else ''}run. beam {T.BMAJ:.2f}\" x {T.BMIN:.2f}\", 6\" pixels, {T.PPB:.2f} pixels per beam.")
    P("kappa = 1/2 FITTED; not theory closed. No law in this stage.")
    v, ev, ok = pick_vf("GH")
    if MUT:
        # MU2: receding half reflected about Vsys (Oh's)
        v = np.where(v > T.OH_VSYS, 2 * T.OH_VSYS - v, v)
    # ---------------------------------------------------------------- primary (GH)
    prim, tr, sel = run_vf("GH", v, ev, ok)
    res["GH"] = prim
    g, vs = prim["best"]["geom"], prim["best"]["vsys"]
    if MUT:
        Vm = float(np.median(prim["F"]["V"])); chi_true = None
        P(f"MU2: median Vrot of fit F {Vm:.2f} km/s; sigma_nc {prim['sig_nc']:.2f}")
        res["MU2"] = dict(medV=Vm, sig_nc=prim["sig_nc"])
        json.dump(res, open(os.path.join(T.HERE, TAG + ".json"), "w"), indent=1)
        open(os.path.join(T.HERE, TAG + ".out"), "w").write("\n".join(OUT) + "\n"); return
    # bootstrap (60" blocks)
    rng = np.random.default_rng(20261119)
    bj = (np.mgrid[0:VF["vg"].shape[0], 0:VF["vg"].shape[1]][0] // 10)[sel]
    bi = (np.mgrid[0:VF["vg"].shape[0], 0:VF["vg"].shape[1]][1] // 10)[sel]
    bid = bj * 1000 + bi; ub, inv = np.unique(bid, return_inverse=True)
    boot = []; bdiag = []
    for n in range(200):
        draw = rng.integers(0, len(ub), len(ub)); mult = np.bincount(draw, minlength=len(ub))[inv].astype(float)
        tb = T.TR(tr.ex, tr.ny, tr.v, tr.ev, tr.edges, tr.wfix, tr.sig_nc, mult=mult)
        gb, vb, cb_ = tb.fit(g, vs, free=("x0", "y0", "pa", "vsys", "inc"))
        boot.append(gb["inc"])
        # diagnostic (reported): the same draw refitted with i fixed at the full-data best; chi2 gain of the free i, per beam
        _, _, cf_ = tb.fit(g, vs, free=("x0", "y0", "pa", "vsys"), inc=g["inc"])
        bdiag.append(((cf_ - cb_) / T.PPB, gb["inc"]))
    boot = np.array(boot)
    prim["bootstrap_diag"] = [list(map(float, x)) for x in bdiag]
    low = [x for x in bdiag if x[1] < 30]
    P(f"   bootstrap draws with i < 30: {len(low)} of 200; their chi2 gain over i fixed at {g['inc']:.1f} (per beam): "
      f"{[round(x[0], 1) for x in low][:20]}")
    prim["bootstrap"] = dict(i=boot.tolist(), p2_5=float(np.percentile(boot, 2.5)), p97_5=float(np.percentile(boot, 97.5)),
                             p16=float(np.percentile(boot, 16)), p84=float(np.percentile(boot, 84)), med=float(np.median(boot)))
    P(f"   block bootstrap (200, 60\" blocks): i median {np.median(boot):.1f}, 68 % {prim['bootstrap']['p16']:.1f}-{prim['bootstrap']['p84']:.1f}, "
      f"95 % {prim['bootstrap']['p2_5']:.1f}-{prim['bootstrap']['p97_5']:.1f}  ({time.time()-T0:.0f} s)")
    # halves
    Rr, c, s = T.geom_coords(tr.ex, tr.ny, g)
    halves = {}
    for hn, m in (("receding", c > 0), ("approaching", c < 0), ("R < 400\"", Rr < 400), ("R > 400\"", Rr >= 400)):
        th = T.TR(tr.ex[m], tr.ny[m], tr.v[m], tr.ev[m], tr.edges, tr.wfix[m], tr.sig_nc)
        free = ("x0", "y0", "pa", "vsys", "inc") if "R" not in hn else ("pa", "inc")
        gh, vh, _ = th.fit(g, vs, free=free)
        prof = profile_i(th, gh, vh, np.arange(10.0, 80.01, 2.0), free=tuple(x for x in free if x != "inc"), ref=(g, vs))
        lo, hi, ib, _ = interval(prof)
        halves[hn] = dict(i=gh["inc"], pa=gh["pa"], lo2=lo, hi2=hi)
        P(f"   half {hn:12s}: best i {gh['inc']:.1f} (PA {gh['pa']:.1f}), 2-sigma {lo:.0f}-{hi:.0f}")
    prim["halves"] = halves
    # fixed geometries
    trO = tr
    gO = dict(REF); gO["pa"] = g["pa"] if abs(((g["pa"] - T.OH_PA) + 180) % 360 - 180) < 90 else g["pa"]
    gO["pa"] = T.OH_PA if abs(((g["pa"] - T.OH_PA) + 180) % 360 - 180) < 90 else T.OH_PA + 180
    prim["O"] = curve(tr, gO, T.OH_VSYS)
    gO35 = dict(gO); gO35['inc'] = 35.0; prim['O35'] = curve(tr, gO35, T.OH_VSYS)
    P(f"   fit O (Oh geometry fixed): chi2/beam {prim['O']['chi']/T.PPB:.1f} (i 35: {prim['O35']['chi']/T.PPB:.1f}) vs F {prim['F']['chi']/T.PPB:.1f}")
    mi, q, mpa, nreg = morph_inc()
    res["morph"] = dict(inc_HI=mi, q_HI=q, pa_HI=mpa, npix=nreg, inc_opt=37.8)
    P(f"   HI morphology (3 rms moment-0 region, {nreg} px): b/a {q:.3f}, PA {mpa:.1f}, i {mi:.1f} (q0 0.2); optical eps 0.2 -> 37.8")
    for lab, inc in (("M_HI", mi), ("M_opt", 37.8)):
        gm, vm, _ = tr.fit(g, vs, free=("x0", "y0", "pa", "vsys"), inc=inc)
        prim[lab] = curve(tr, gm, vm)
    # ---------------------------------------------------------------- brackets: other velocity fields
    for nm in ("Gauss", "NA", "R"):
        v2, e2, o2 = pick_vf(nm)
        r2, _, _ = run_vf(nm, v2, e2, o2, do_profile=True, label=f"VF {nm}")
        res[nm] = r2
    vL, eL, okL = lglbs_vf()
    rL, _, _ = run_vf("LGLBS", vL, eL, okL, do_profile=True, label="VF LGLBS 30\" strict mom1", ppb=1.1331 * 30.0 ** 2 / 36.0)
    res["LGLBS"] = rL
    mi2, q2, mpa2, n2 = morph_inc(lglbs=True)
    res["morph"]["inc_HI_LGLBS"] = mi2; res["morph"]["q_HI_LGLBS"] = q2; res["morph"]["pa_HI_LGLBS"] = mpa2
    P(f"   LGLBS moment-0 morphology: b/a {q2:.3f}, PA {mpa2:.1f}, i {mi2:.1f}")
    # ---------------------------------------------------------------- KA1 mocks
    ka1 = {}
    for inc_true in (48.0, 20.0):
        Vf = lambda R: 20.0 * np.minimum(R / 300.0, 1.0)
        vm = mock_vf(ok, ev, inc_true, Vf, seed=int(inc_true))
        okm = ok & np.isfinite(vm)
        rm, trm, _ = run_vf(f"KA1 i{inc_true:.0f}", vm, ev, okm, do_profile=True)
        Vr = np.array(rm["F"]["V"]); Rc = np.array(rm["F"]["R"])
        vrat = float(np.median(Vr / Vf(Rc)))
        lo, hi = rm["profile"]["lo2"], rm["profile"]["hi2"]; ib = rm["best"]["geom"]["inc"]
        ok1 = (lo <= inc_true <= hi) and abs(ib - inc_true) <= 8 and abs(vrat - 1) <= 0.15
        ka1[f"i{inc_true:.0f}"] = dict(best=ib, lo2=lo, hi2=hi, Vratio=vrat, ok=bool(ok1))
        P(f"KA1 mock i {inc_true:.0f}: best {ib:.1f}, 2-sigma {lo:.0f}-{hi:.0f}, median V/V_true {vrat:.3f} -> {'PASS' if ok1 else 'FAIL'}")
    res["KA1"] = ka1
    res["sel_GH"] = None
    json.dump(res, open(os.path.join(T.HERE, TAG + ".json"), "w"), indent=1, default=float)
    np.save(os.path.join(T.EXT, "icg1_sel_gh.npy"), sel)
    P(f"done {time.time()-T0:.0f} s")
    open(os.path.join(T.HERE, TAG + ".out"), "w").write("\n".join(OUT) + "\n")

if __name__ == "__main__":
    main()
