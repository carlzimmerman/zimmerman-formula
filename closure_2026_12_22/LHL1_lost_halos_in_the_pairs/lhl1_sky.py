"""LHL1 source C: DESI's faint companions round lone galaxies, speed at 50 to 120 kpc over speed at 200 to 400 kpc, against UniverseMachine with its lost galaxies moved at t and thinned by q(d). FROZEN_CRITERIA.md.
WFI15's hosts, rules, losses and speed fit, imported unchanged (WFI10_STORE, WFI7_STORE, WFI4_DESI, WFI7_CAT as there).
  python3 -W ignore -B lhl1_sky.py checks   planted t in one draw of the box, read against others; the pull's shape with gas and stars; nothing of DESI
  python3 -W ignore -B lhl1_sky.py real     DESI, once (and, beside, the sky outside DESI)
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, json, math, pickle; sys.dont_write_bytecode = True; HERE = os.path.dirname(os.path.abspath(__file__)); UP = os.path.dirname(HERE); REPO = os.path.dirname(UP); EXT = os.path.join(REPO, "_external_data"); LS = EXT + "/lhl1"; A = sys.argv[1:]
for k, v in dict(WFI10_STORE=EXT + "/wfi10", WFI7_STORE=EXT + "/wfi7", WFI4_DESI=EXT + "/wfi10/ML/bgs-groups-dr1-v1.0.fits", WFI7_CAT=EXT + "/wfi10/ML/bgs-groups-dr1-v1.0.fits").items(): os.environ.setdefault(k, v)
sys.path[:0] = [UP + "/WFI15_is_it_the_simulation", HERE]; sys.argv = ["x"]; import lhl1_simba as S; from wfi15_box import catalogue, OPT, grid, pairs, prep, F, SM, nb; sys.argv = ["x"] + A
import numpy as np
RN = ((50., 120.), (200., 400.)); TT = (-.5, 0., .5, 1., 1.5, 2.); LG = []; BAD = []; fit = lambda h: math.log(F.L.fith(h, 1500.)[0]) if h.sum() > 20 else np.nan
def P(s=""): print(s, flush=True); LG.append(s)
def ck(ok, s): P(("PASS " if ok else "FAIL ") + s); BAD.append(0 if ok else 1)
opt = lambda nm: dict(OPT[nm], R0=RN[0][0], R1=RN[1][1])
def speeds(H): return np.array([[[fit(H[r, s, c]) for c in range(3)] for s in range(3)] for r in range(2)])                                                                       # ln speed: ring, shell, class
def box(nm, draws=(1, 2, 3), qs=("main", "one", "half")):
    """histograms of the box for every q, t, ring, shell, class and room"""
    p = f"{LS}/box_{nm}.pkl"
    if os.path.exists(p): return pickle.load(open(p, "rb"))
    B, g = catalogue("um", 1); o = opt(nm); den = grid(nm, o); out = {(q, t, dr): np.zeros((2, 3, 3, 27, nb)) for q in qs for t in TT for dr in draws}
    for dr in draws:
        TB = pairs(B, g, den, o, dr); rg = np.random.default_rng(1000 + dr)
        for si, s in enumerate(SM):
            for T in TB:
                Q = prep(T, s, o, F.see(T, s, o, rg)); k = Q["k"]; h = T["I"][k]; lo = g["orph"][T["J"][k]]; mv = lo & T["same"][k]; x = T["r3"][k] / T["Rv"][h]; f = S.RAT[np.clip(np.searchsorted((12, 12.7, 13.2, 14.), np.log10(T["Mv"][h])) - 1, 0, 2), np.clip(np.searchsorted([0, .15, .3, .5, .75, 1.], x) - 1, 0, 4)] - 1; c, bl = Q["ib"][h], T["blk"][h]; R = T["R"][k]
                for t in TT:
                    dv = np.where(mv, T["vh"][k] + T["vr"][k] * (1 + t * f) + T["ver"][k], T["dv"][k]); ok = np.abs(dv) < 1500; b = F.vb(dv)
                    for q in qs:
                        w = np.where(lo, S.QS[q](T["r3"][k]), 1.) * ok
                        for ri, (a, z) in enumerate(RN): u = (R > a) & (R < z); np.add.at(out[q, t, dr][ri, si], (c[u], bl[u], b[u]), w[u])
    pickle.dump(out, open(p + ".tmp", "wb")); os.replace(p + ".tmp", p); return out
def sky(nm):
    o = opt(nm); T, _ = F.skypairs(nm, o); H = np.zeros((2, 3, 3, 40, nb))
    for si, s in enumerate(SM):
        Q = F.prep(T, s, o); k = Q["k"]; R = T["R"][k]; h = T["I"][k]
        for ri, (a, z) in enumerate(RN): u = (R > a) & (R < z); np.add.at(H[ri, si], (Q["ib"][h][u], T["blk"][h][u], Q["b"][u]), 1.)
    return H
def slope(H):
    """ln near speed less ln far speed in nine cells; the same with each room or patch left out"""
    t = H.sum(3); d = lambda h: np.subtract(*speeds(h)); return d(t), np.array([d(t - H[:, :, :, j]) for j in range(H.shape[3])])
jv = lambda j: (len(j) - 1) / len(j) * ((j - np.nanmean(j, 0)) ** 2).sum(0)
def shape():
    """ln V_c(80 kpc) - ln V_c(300 kpc) of halos of equal rank: Simba (gas, stars) less UM, mean over the three host classes"""
    import h5py; f = h5py.File(EXT + "/simba_m100n1024_s50_caesar/m100n1024_140.hdf5", "r"); g, hd, at = f["galaxy_data"], f["halo_data/dicts"], f["simulation_attributes"].attrs; a, bx = float(at["scale_factor"]), float(at["boxsize"]); ms, p, cen = g["dicts/masses.stellar"][:], g["parent_halo_index"][:], g["central"][:].astype(bool); z = np.load(LS + "/um_cen.npz"); o = np.argsort(-ms); lm = np.zeros(len(ms)); lm[o] = np.interp(np.arange(1, len(ms) + 1) * (S.UBOX / S.UH) ** 3 / (bx / 1e3) ** 3, np.arange(1, len(z["all_"]) + 1), z["all_"], right=0.)
    i = np.flatnonzero(cen & (p >= 0) & (lm >= 10.6) & (lm < 11.7)); q = lambda n: hd["virial_quantities." + n][:][p[i]]; M2, M25, R2, R25 = q("m200c"), q("m2500c"), q("r200c") * a, q("r2500c") * a; k = (M2 > 0) & (M25 > 0); i, M2, M25, R2, R25 = i[k], M2[k], M25[k], R2[k], R25[k]; s = np.minimum(ms[i], .5 * M25); c = S.inv(lambda c: S.m_(c * R25 / R2) / S.m_(c), (M25 - s) / (M2 - s), .5, 60.); v = lambda r: .5 * np.log((s + (M2 - s) * S.m_(c * r / R2) / S.m_(c)) / r); ys, ls = v(80.) - v(300.), lm[i]
    from scipy.spatial import cKDTree; B, u = catalogue("um", 1); ki = np.flatnonzero(u["cen"]); dd, j = cKDTree(u["P"][ki]).query(z["P"], k=1); assert dd.max() < 1e-4; j = ki[j]; M, Rv, Vm = u["m"][j] / S.UH, u["r"][j] * S.UA / S.UH, u["v"][j]; c = S.inv(lambda c: .21622 * c / S.m_(c), np.maximum(Vm ** 2 / (S.G * M / Rv), 1.0001), 2.17, 60.); v = lambda r: .5 * np.log(M * S.m_(c * r / Rv) / S.m_(c) / r); yu, lu = v(80.) - v(300.), z["lm"]
    E = (10.6, 10.9, 11.2, 11.7); a, b = ([y[(l >= x0) & (l < x1)].mean() for x0, x1 in zip(E[:-1], E[1:])] for y, l in ((ys, ls), (yu, lu))); return np.array(a), np.array(b)
def tof(y, B, W, q, drs):
    """the t at which the box has this slope; also the slope's change per unit t"""
    m = np.array([np.nansum(W * np.mean([slope0(B[q, t, d]) for d in drs], 0)) for t in TT]); g = np.linspace(TT[0], TT[-1], 501); from scipy.interpolate import CubicSpline; v = CubicSpline(TT, m)(g); j = int(np.argmin(np.abs(v - y))); return float(g[j]), float(np.gradient(v, g)[j]), m
slope0 = lambda H: np.subtract(*speeds(H.sum(3)))
if __name__ == "__main__":
    np.seterr(all="ignore"); out = {}
    if A[0] == "checks":
        B = box("desi"); W = np.full((3, 3), 1 / 9.); P("ln speed at 50 to 120 kpc less that at 200 to 400 kpc in UM, mean of nine cells, for t " + " ".join(f"{t:g}" for t in TT))
        for q in ("main", "one", "half"): P(f"   q {q}: " + " ".join(f"{x:+.4f}" for x in tof(0., B, W, q, (1, 2, 3))[2]))
        for q in ("main", "one"):
            v = [tof(np.nansum(W * .5 * (slope0(B[q, .5, d]) + slope0(B[q, 1., d]))), B, W, q, [e for e in (1, 2, 3) if e != d])[0] for d in (1, 2, 3)]; P(f"planted 0.75 in one draw, read against the other two, q {q}: " + " ".join(f"{x:.2f}" for x in v)); ck(abs(np.mean(v) - .75) < .15, f"(b) source C, q {q}: planted 0.75 comes back as {np.mean(v):.2f}")
        d, J = slope(np.mean([B["main", 0., e] for e in (1, 2, 3)], 0)); P(f"UM's own error of the mean, rooms left out: {math.sqrt(jv((W * J).reshape(27, 9).sum(1))):.4f}"); a, b = shape(); P("ln V_c(80) - ln V_c(300): Simba " + S.f2(a) + "; UM " + S.f2(b) + f"; gas and stars change it by {np.mean(a - b):+.3f}"); json.dump(dict(shape=float(np.mean(a - b))), open(HERE + "/lhl1_sky_checks.json", "w"))
    if A[0] == "real":
        sh = json.load(open(HERE + "/lhl1_sky_checks.json"))["shape"]
        for nm in ("desi", "fresh"):
            B = box(nm); H = sky(nm); d, J = slope(H); v = jv(J); W = 1 / v; W = np.where(np.isfinite(W) & np.isfinite(d), W, 0); W /= W.sum(); y = float(np.nansum(W * d)); e = math.sqrt(jv(np.array([np.nansum(W * j) for j in J]))); _, JB = slope(np.mean([B["main", 0., x] for x in (1, 2, 3)], 0)); eb = math.sqrt(jv(np.array([np.nansum(W * j) for j in JB]))); P(f"{nm}: companions near and far {int(H[0].sum())}, {int(H[1].sum())}; ln speed near less far, sky {y:+.3f} +- {e:.3f}; less gas and stars ({sh:+.3f} +- 0.03) {y - sh:+.3f}; plain mean of the nine cells {np.nanmean(d):+.3f}")
            for q in ("main", "one", "half"):
                t, g, m = tof(y - sh, B, W, q, (1, 2, 3)); er = math.sqrt(e * e + eb * eb + .03 ** 2) / max(abs(g), 1e-3); t2 = tof(y, B, W, q, (1, 2, 3))[0]; out[f"{nm}|{q}"] = dict(t=t, err=er, t_plain=t2); P(f"   q {q}: t {t:.2f} +- {er:.2f} (UM's slope at t {' '.join(f'{x:g}' for x in TT)}: {' '.join(f'{x:+.3f}' for x in m)}); without the change by gas and stars t {t2:.2f}")
        json.dump(out, open(HERE + "/lhl1_sky_real.json", "w"), indent=0)
    P("LHL1; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"); P("ALL PASS" if not sum(BAD) else f"{sum(BAD)} FAIL"); open(f"{HERE}/lhl1_sky_{A[0]}.out", "w").write("\n".join(LG) + "\n")
