"""LSB1 main run (M1 relaxation with continuation in b, M1' direct start, known answers, twins, Solar System lines).
Criteria FROZEN_CRITERIA.md (a61670c4bb). kappa = 1/2 and 5.41 FITTED; footings never pooled; not theory closed.
Adopts nothing. Cold dark energy is a gravitating field component, never a particle.
Usage: nice -n 10 python3 -I -B lsb1_run.py  -> lsb1_run.json, lsb1_run.out"""
import os, sys, json, time, signal
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from lsb1_core import *                                                     # noqa
from lsb1_core import BLEND_SH
import mpmath as mp

T0 = time.time()
STOP = {"flag": False}
signal.signal(signal.SIGTERM, lambda *a: STOP.__setitem__("flag", True))
OUT, RES = [], {}
def P(s=""): print(s, flush=True); OUT.append(s)
def save():
    RES["seconds"] = round(time.time() - T0, 1)
    json.dump(RES, open(os.path.join(HERE, "lsb1_run.json"), "w"), indent=1)
    open(os.path.join(HERE, "lsb1_run.out"), "w").write("\n".join(OUT) + "\n")

THETAS = [0.0, 1e-6, 1e-5, 1e-4, 1e-3, 1e-2, 0.03, 0.1, 0.3, 1.0]
SL = [10.0, 100.0, 1000.0, 1e4]          # L*
KPCS = [1.0, 3.0, 10.0]                  # kpc
FAR6 = np.array([1, 3, 10, 30, 100, 1000.0])
QX = json.load(open(os.path.join(os.path.dirname(os.path.dirname(HERE)), "closure_2026_11_06", "QX17C_fd_spherical_solver",
                                 "qx17c.json")))
NPDS = (500, 1000, 2000, 4000)
SOUTS = (1e5, 1e6, 1e7)                  # pc; 1e7 added so that 1e4 L* lies inside s_out/10 (AMENDMENTS)


def continuation(S, thetas=THETAS, kind="blend"):
    Y = None; path = []
    for th in thetas:
        Y = S.solve(Stiff(S.Zb, th, kind), Y=Y)
        path.append(dict(theta=th, err=S.err, iters=S.iters))
    return Y, path


def t1(S, Lpc):
    pts = SL + [k * 1e3 / Lpc for k in KPCS]
    s_max_ok = S.s[-1] / 10
    return {lab: (float(S.ratio(np.array([x]))[0]) if x <= S.s[-1] else None)
            for lab, x in zip([f"{int(v)} L*" for v in SL] + [f"{int(k)} kpc" for k in KPCS], pts)}, s_max_ok


# ---------------------------------------------------------------- mpmath residual at 50 digits (C1b)
mp.mp.dps = 50
MPSH = [(mp.mpf(lo), mp.mpf(hi), [mp.mpf(float(c)) for c in cs[1]]) for lo, hi, cs in BLEND_SH]   # f' coefficients (double-exact)


def mp_Fp(Z, Ze):
    if Ze == 0: return max(Z, mp.mpf(0))
    q = Z / Ze
    if q <= 0: return mp.mpf(0)
    if q >= 1: return Z
    for lo, hi, c in MPSH:
        if q <= hi: return Ze * mp.polyval(c, q - lo)
    return Z


def mp_residual(S, Y, theta, idx):
    """scaled residual at interior nodes idx (frozen SSG1 scale), every operation at 50 digits from the double Y."""
    Ze = mp.mpf(S.Zb) * mp.mpf(theta)
    s = [mp.mpf(float(v)) for v in S.s]; Ym = [mp.mpf(float(v)) for v in Y]; g = [mp.mpf(float(v)) for v in S.gN]
    out = []
    for i in idx:
        def Zc(j):     # cell j between nodes j and j+1
            h = s[j + 1] - s[j]; sm2 = (s[j] ** 2 + s[j] * s[j + 1] + s[j + 1] ** 2) / 3
            return (s[j + 1] ** 2 * Ym[j + 1] - s[j] ** 2 * Ym[j]) / (h * sm2)
        Fp_, Fm_ = mp_Fp(Zc(i), Ze), mp_Fp(Zc(i - 1), Ze)
        Hn = (s[i + 1] - s[i - 1]) / 2
        aY = abs(Ym[i]); wm = Ym[i] * aY / (1 - aY)
        R = (Fp_ - Fm_) / Hn - 2 * (wm - g[i])
        sc = (abs(Fp_) + abs(Fm_)) / Hn + 2 * abs(wm + Ym[i]) + 2 * abs(g[i] + Ym[i])
        out.append(float(abs(R) / sc))
    return out


# ---------------------------------------------------------------- per-cell energy difference (KA4, cancellation-free)
def cell_E(S, Y, st):
    Zm = S.Zm(Y)
    return 0.5 * S.h * S.sm2 * st.d(Zm, 2), S.Hn * S.s[1:-1] ** 2 * Vpot(Y[1:-1], S.gN[1:-1], S.odd)


def dE(S, Y1, Y2, st):
    a1, b1 = cell_E(S, Y1, st); a2, b2 = cell_E(S, Y2, st)
    return float(np.sum(a1 - a2) + np.sum(b1 - b2))


P("LSB1: the lone Sun under the adopted Pi^6 blend (criteria a61670c4bb). kappa = 1/2 and 5.41 FITTED; footings never pooled.")
for foot, (a0, Lpc) in FOOT.items():
    if STOP["flag"]: break
    R_ = RES[foot] = {}
    P(f"\n== [{foot}] a0 {a0:.5g} m/s^2, L* {Lpc} pc, b = rho_DE {rho_DE(a0):.4e} kg/m^3")
    # ---------------- ladder
    lad = {}
    for so in SOUTS:
        for npd in NPDS:
            if STOP["flag"]: break
            t = time.time()
            S = LoneSun(foot, npd=npd, s_out_pc=so)
            Y, path = continuation(S)
            tab, smok = t1(S, Lpc)
            lad[(so, npd)] = dict(T1=tab, err=S.err, err_strict=S.err_strict, path=path, nodes=int(S.s.size),
                                  minY=float(S.Y[1:].min()), minZ_over_Zb=float(S.Zmv.min() / S.Zb),
                                  bc_dirichlet=bool(S.bc_dirichlet(Stiff(S.Zb, 1.0))))
            P(f"  s_out {so:.0e} pc npd {npd} ({S.s.size} nodes): err {S.err:.1e} (strict {S.err_strict:.1e}); "
              + " ".join(f"{k} {v:.6f}" for k, v in tab.items() if v is not None) + f"  [{time.time() - t:.1f} s]")
            if (so, npd) == (1e6, 1000): Skeep, Ykeep = S, Y.copy()
            if (so, npd) == (1e7, 4000): Sfin, Yfin = S, Y.copy()
    R_["ladder"] = {f"{so:.0e}|{npd}": v for (so, npd), v in lad.items()}
    # graded table: s_out 1e7 pc, npd 4000
    fin = lad[(1e7, 4000)]["T1"]
    c2 = {k: abs(lad[(1e7, 4000)]["T1"][k] - lad[(1e7, 2000)]["T1"][k]) for k in fin}
    def c3_of(k):
        vals = [lad[(so, 4000)]["T1"][k] for so in SOUTS if lad[(so, 4000)]["T1"][k] is not None]
        return max(vals) - min(vals) if len(vals) > 1 else None
    c3 = {k: c3_of(k) for k in fin}
    c1 = max(v["err"] for v in lad.values())
    R_["T1"] = fin; R_["C1_max_err"] = c1; R_["C2"] = c2; R_["C3"] = c3
    P(f"  T1 (s_out 1e7 pc, npd 4000): " + " ".join(f"{k} {v:.6f}" for k, v in fin.items()))
    P(f"  C1 max Newton err over the ladder {c1:.1e} (line 1e-10); C2 max {max(c2.values()):.1e}; "
      f"C3 max {max(v for v in c3.values() if v is not None):.1e} (lines 1e-4)")
    # ---------------- C1b mpmath residual
    idx = list(range(1, Skeep.s.size - 1, 3))
    mpr = mp_residual(Skeep, Ykeep, 1.0, idx)
    R_["C1b_mp50_max_scaled_residual"] = max(mpr)
    P(f"  C1b: 50-digit residual on the s_out 1e6 / npd 1000 solution, every 3rd node ({len(idx)}): max {max(mpr):.1e}")
    # ---------------- C4 direct start (M1': plain damped Newton, then LM)
    Sd = LoneSun(foot, npd=1000, s_out_pc=1e6); Sd.solve(Stiff(Sd.Zb, 1.0))
    plain = dict(err=Sd.err, iters=Sd.iters)
    Sd2 = LoneSun(foot, npd=1000, s_out_pc=1e6); solve_lm(Sd2, Stiff(Sd2.Zb, 1.0))
    dtab, _ = t1(Sd2, Lpc); ktab, _ = t1(Skeep, Lpc)
    c4 = max(abs(dtab[k] - ktab[k]) for k in ktab if ktab[k] is not None)
    R_["C4"] = dict(plain_newton=plain, lm=dict(err=Sd2.err, iters=Sd2.iters), max_diff=c4)
    P(f"  C4: direct start, plain damped Newton err {plain['err']:.1e} ({plain['iters']} it); LM err {Sd2.err:.1e} "
      f"({Sd2.iters} it); max |direct - continuation| on T1 {c4:.1e} (line 1e-6)")
    # ---------------- T2, T3, T4 on the graded solution
    S, Y = Sfin, Yfin
    Zm, sm = S.Zmv, S.smid
    ext = sm > 2 * S.Sh * 1e3
    def first_below(arr, lev):
        j = np.where(ext & (arr < lev))[0]; return float(sm[j[0]]) if j.size else None
    ZS = S.Zm(S.YS)
    T2 = dict(s_Z_below_Zb=first_below(Zm, S.Zb), s_Z_below_half_Zb=first_below(Zm, S.Zb / 2),
              s_ZS_below_Zb=first_below(ZS, S.Zb))
    Sr = LoneSun(foot, npd=4000, s_out_pc=1e7); Sr.solve(Stiff(Sr.Zb, 0.0))
    T2["raw_s_Z_below_Zb"] = first_below(Sr.Zmv, S.Zb)
    R_["T2"] = {k: (v, v * Lpc / 1e3 if v else None) for k, v in T2.items()}
    P("  T2 (L*, kpc): " + "; ".join(f"{k} {v:.1f} L* = {v * Lpc / 1e3:.2f} kpc" for k, v in T2.items() if v))
    def sharp(Sx):
        sn = Sx.s[1:]; m = (sn > 1) & (sn < Sx.s[-1] / 10)
        rr = Sx.ratio(sn[m], Y=Sx.Y[1:][m]); ls = np.log(sn[m]); lr = np.log(rr)
        d1 = np.gradient(lr, ls); d2 = np.gradient(d1, ls)
        j0 = int(np.argmin(rr)); rmin = rr[j0]
        def cross(fr):
            lev = rmin + fr * (1 - rmin); j = np.where((np.arange(rr.size) > j0) & (rr >= lev))[0]
            return float(sn[m][j[0]]) if j.size else None
        s10, s90 = cross(0.1), cross(0.9)
        return dict(max_dlnr_dlns=float(np.max(np.abs(d1))), at=float(sn[m][np.argmax(np.abs(d1))]),
                    max_d2=float(np.max(np.abs(d2))), r_min=float(rmin), s_rmin=float(sn[m][j0]),
                    s10=s10, s90=s90, ln_width=(float(np.log(s90 / s10)) if s10 and s90 else None))
    T3 = dict(adopted=sharp(S), raw=sharp(Sr))
    S_half = LoneSun(foot, npd=2000, s_out_pc=1e7); continuation(S_half); T3["adopted_npd2000"] = sharp(S_half)
    R_["T3"] = T3
    for k in ("adopted", "adopted_npd2000", "raw"):
        v = T3[k]
        P(f"  T3 [{k}]: max |dln ratio/dln s| {v['max_dlnr_dlns']:.3f} at {v['at']:.0f} L*; max |d2| {v['max_d2']:.2f}; "
          f"min ratio {v['r_min']:.4f} at {v['s_rmin']:.3g} L*; 10-90 % rise {v['s10']} -> {v['s90']} L*, ln-width {v['ln_width']}")
    T4 = dict(minY=float(Y[1:].min()), minZ_over_Zb=float(Zm.min() / S.Zb), Y_nonneg=bool(Y[1:].min() >= 0))
    R_["T4"] = T4
    P(f"  T4: min Y {T4['minY']:.3e}; min Z/Z_b {T4['minZ_over_Zb']:.3e}; Y >= 0 everywhere: {T4['Y_nonneg']}")
    # ---------------- known answers
    Sk = LoneSun(foot, npd=500, s_out_pc=1e5); Sk.solve(Stiff(Sk.Zb, 0.0))
    raw6 = Sk.ratio(FAR6); qx = np.array(QX[foot]["base"]["sun_g_over_gS_1_3_10_30_100_1000_Lstar"])
    ka1 = bool(abs(raw6[-1] - qx[-1]) <= 1e-3 and np.max(np.abs(raw6 / qx - 1)) <= 0.02)
    R_["KA1"] = dict(raw=raw6.tolist(), qx17c=qx.tolist(), at1000=float(raw6[-1]), max_rel=float(np.max(np.abs(raw6 / qx - 1))),
                     PASS=ka1)
    P(f"  KA1 {'PASS' if ka1 else 'FAIL'}: raw (theta 0) at 1e3 L* {raw6[-1]:.4f} vs QX17C {qx[-1]:.4f}; "
      f"six-point max rel {np.max(np.abs(raw6 / qx - 1)):.1e}")
    sn = S.s[1:]; m = (sn > 0) & (sn < S.s[-1] / 10)
    jj = np.where(ext & (ZS < S.Zb / 10))[0]
    s_k2 = float(sm[jj[0]]) if jj.size else None
    mk = m & (sn >= s_k2)
    ka2v = float(np.max(np.abs(S.ratio(sn[mk], Y=S.Y[1:][mk]) - 1)))
    R_["KA2"] = dict(s_from=s_k2, max_dev=ka2v, PASS=bool(ka2v <= 1e-3))
    P(f"  KA2 {'PASS' if ka2v <= 1e-3 else 'FAIL'}: beyond Z_S < Z_b/10 (s {s_k2:.0f} L*) max |ratio - 1| {ka2v:.1e} (line 1e-3)")
    s10AU = 10 * AU / S.L
    hh_ad = float(S.Yat(np.array([s10AU]))[0] / S.ystar); hh_raw = float(Sr.Yat(np.array([s10AU]))[0] / Sr.ystar)
    ka3 = abs(hh_ad - 1) <= 0.01 and abs(hh_raw - 1) <= 0.01
    R_["KA3"] = dict(adopted=hh_ad, raw=hh_raw, PASS=bool(ka3))
    P(f"  KA3 {'PASS' if ka3 else 'FAIL'}: a0 Y/(GM/L*^2) at 10 AU: adopted {hh_ad:.6f}, raw {hh_raw:.6f} (line 1 %)")
    rng = np.random.default_rng(12345 + len(foot)); st1 = Stiff(Skeep.Zb, 1.0)
    rel = []
    Rr, _, _ = Skeep.residual(Ykeep, st1)
    for trial in range(5):
        d = np.zeros_like(Ykeep)
        sel = (Skeep.s > 1) & (Skeep.s < 3000)
        d[sel] = rng.standard_normal(sel.sum()) * Ykeep[sel] * 1e-3
        e = 1e-2
        fd = dE(Skeep, Ykeep + e * d, Ykeep - e * d, st1) / (2 * e)
        gr = float(np.sum(-(Skeep.Hn * Skeep.s[1:-1] ** 2 / 2) * Rr[:-1] * d[1:-1]))
        # at a solution both are ~0; test the identity away from it: shift Y
        Ysh = Ykeep.copy(); Ysh[sel] *= 1 + 0.01 * np.sin(np.log(Skeep.s[sel]) * 3)
        Rs, _, _ = Skeep.residual(Ysh, st1)
        fd2 = dE(Skeep, Ysh + e * d, Ysh - e * d, st1) / (2 * e)
        gr2 = float(np.sum(-(Skeep.Hn * Skeep.s[1:-1] ** 2 / 2) * Rs[:-1] * d[1:-1]))
        rel.append(abs(fd2 - gr2) / abs(gr2))
    R_["KA4"] = dict(rel=rel, PASS=bool(max(rel) <= 1e-6))
    P(f"  KA4 {'PASS' if max(rel) <= 1e-6 else 'FAIL'}: dE/de vs -sum(H s^2/2) R d at a shifted Y: max rel {max(rel):.1e} (line 1e-6)")
    # ---------------- Solar System lines (lone spherical Sun)
    def ss_lines(Sx):
        rp = {"Earth": 1.0, "Mars": 1.524, "Saturn": 9.58}; bnd = {"Earth": 8.7e-15, "Mars": 1.4e-15, "Saturn": 7.0e-15}
        out = {}
        for k, au in rp.items():
            a = a0 * float(Sx.Yat(np.array([au * AU / Sx.L]))[0]); out[k] = dict(a_anom=a, bound=bnd[k], frac=a / bnd[k])
        sC = 9.58 * AU / Sx.L; dsl = 1e-3
        grad = a0 * float((Sx.Yat(np.array([sC * (1 + dsl)]))[0] - Sx.Yat(np.array([sC * (1 - dsl)]))[0]) / (2 * dsl * sC * Sx.L))
        out["Cassini"] = dict(Q_eff_l2=0.0, line=5.2e-27, radial_gradient_info=abs(grad))
        s3 = {}
        for au in (1e4, 3e4, 1e5):
            r = au * AU; Yv = float(Sx.Yat(np.array([r / Sx.L]))[0]); s3[str(au)] = a0 * Yv * r / (G_SI * MSUN / r)
        out["Oort_S3"] = dict(rows=s3, S3=max(s3.values()), S1=0.0, S2=0.0)
        out["PASS"] = bool(all(out[k]["frac"] < 1 for k in rp) and max(s3.values()) <= 1e-3)
        return out
    R_["solar_system"] = dict(adopted=ss_lines(S), raw=ss_lines(Sr))
    for k in ("adopted", "raw"):
        v = R_["solar_system"][k]
        P(f"  Solar System [{k}]: Earth {v['Earth']['a_anom']:.3e} ({v['Earth']['frac']:.3f} of line), Mars "
          f"{v['Mars']['a_anom']:.3e} ({v['Mars']['frac']:.3f}), Saturn {v['Saturn']['a_anom']:.3e} ({v['Saturn']['frac']:.3f}); "
          f"Cassini Q_eff (l = 2) 0 by symmetry vs 5.2e-27 (radial gradient {v['Cassini']['radial_gradient_info']:.2e} s^-2, info); "
          f"Oort S3 {v['Oort_S3']['S3']:.2e} (line 1e-3), S1 = S2 = 0 -> {'PASS' if v['PASS'] else 'FAIL'}")
    # ---------------- twins
    mt1 = abs(lad[(1e7, 4000)]["T1"]["1000 L*"] - float(Sr.ratio(np.array([1000.0]))[0]))
    R_["MT1"] = dict(raw_1000=float(Sr.ratio(np.array([1000.0]))[0]), diff=mt1, bites=bool(mt1 > 0.05))
    P(f"  MT1 (b = 0): ratio at 1e3 L* {R_['MT1']['raw_1000']:.4f} vs adopted {fin['1000 L*']:.4f}: "
      f"{'BITES' if mt1 > 0.05 else 'DOES NOT BITE'}")
    Sm = LoneSun(foot, npd=1000, s_out_pc=1e6)
    solve_lm(Sm, Stiff(Sm.Zb, 1.0, "concave"), maxit=3000)
    mt2_conv = Sm.err <= 1e-10
    mt2_r = float(Sm.ratio(np.array([1000.0]))[0]) if mt2_conv else None
    stc = Stiff(Skeep.Zb, 1.0, "concave"); d = np.zeros_like(Ykeep)
    sel = (Skeep.s > 1) & (Skeep.s < 50); d[sel] = np.sin(np.linspace(0, 40 * np.pi, sel.sum())) * Ykeep[sel] * 1e-3
    sec = dE(Skeep, Ykeep + d, Ykeep, stc) + dE(Skeep, Ykeep - d, Ykeep, stc)
    sec_ok = dE(Skeep, Ykeep + d, Ykeep, st1) + dE(Skeep, Ykeep - d, Ykeep, st1)
    bites2 = (not mt2_conv) or (mt2_r is not None and abs(mt2_r - fin["1000 L*"]) > 0.05) or sec < 0
    R_["MT2"] = dict(converged=bool(mt2_conv), err=Sm.err, ratio_1000=mt2_r, second_variation=sec,
                     second_variation_adopted=sec_ok, bites=bool(bites2))
    P(f"  MT2 (concave F): LM err {Sm.err:.1e}, ratio at 1e3 L* {mt2_r}; second variation along an oscillating d "
      f"{sec:.2e} (adopted F: {sec_ok:.2e}) -> {'BITES' if bites2 else 'DOES NOT BITE'}")
    mt3 = {}
    for lab, Sfun in (("direct_plain", lambda S_: S_.solve(Stiff(S_.Zb, 1.0))),
                      ("continuation", lambda S_: continuation(S_))):
        for npd in (500, 1000, 2000, 4000):
            S3_ = LoneSun(foot, npd=npd, s_out_pc=1e5, odd=False); Sfun(S3_)
            mt3[f"{lab}|{npd}"] = dict(err=S3_.err, minY=float(S3_.Y[1:].min()), r1000=float(S3_.ratio(np.array([1000.0]))[0]))
    R_["MT3"] = mt3
    P("  MT3 (non-odd Wp, diagnostic): " + "; ".join(f"{k} err {v['err']:.1e} minY {v['minY']:.1e} r1000 {v['r1000']:.4f}"
                                                   for k, v in mt3.items()))
    # profile for the record (subsampled)
    sn = S.s[1:]; j = np.unique(np.geomspace(1, sn.size - 1, 1500).astype(int))
    R_["profile"] = dict(s=sn[j].tolist(), ratio=S.ratio(sn[j], Y=S.Y[1:][j]).tolist(),
                         Z_over_Zb=np.interp(sn[j], S.smid, S.Zmv / S.Zb).tolist(),
                         raw_ratio=Sr.ratio(sn[j], Y=np.interp(sn[j], Sr.s[1:], Sr.Y[1:])).tolist())
    save()

P(f"\nEXIT 0 ({time.time() - T0:.1f} s)")
save()
