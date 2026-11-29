
# SHP20 wrapper on zn1_fn ("fs" mode). Injected before grade_clusters in the record's grader text (after ZN1 / ZN3 defs).
SHP_STAT = []; SHP_CUR = {"i": -1, "hk": ""}
_SHP_ORIG = zn1_fn
_SHP_RD = np.array([0.30, 0.46, 0.67, 0.98, 1.42, 2.06, 3.0, 4.5, 6.0])   # physical Mpc, diagnostic radii
def _shp_cum(rho_fn, r_lo, r):
    """mass in the shell r_lo..r of density rho_fn (vectorised trapezoid in ln r, 400 points)."""
    r = np.atleast_1d(np.asarray(r, float)); out = np.zeros_like(r)
    for k, rr in enumerate(r):
        if rr <= r_lo: continue
        x = np.geomspace(r_lo, rr, 400); y = 4 * np.pi * x ** 3 * rho_fn(x); out[k] = float(np.sum(0.5 * (y[1:] + y[:-1]) * np.diff(np.log(x))))
    return out
def _shp_rule(f, pp, z, R2, rta, Mf, xc):
    """returns (g, info) for the frozen candidate in SHP_CFG; g == f where the candidate leaves the cluster unchanged."""
    md = SHP_CFG["mode"]; MPC_ = NX["MPC"]; MR2 = float(f(np.array([R2]))[0]); info = {}
    eps = 1e-3 * R2; rhoR2 = float((f(np.array([R2])) - f(np.array([R2 - eps])))[0] / (4 * math.pi * R2 ** 2 * eps))   # record's cold density just inside R2
    info["rhoR2"] = rhoR2
    if md == "off": return f, info
    if md in ("PL", "PLT"):
        # power-law continuation of the cold density from R2 outward, rho = rhoR2 (r / R2)^-s, s = SHP_CFG["s"];
        # PL: out to r_out = SHP_CFG["rout"] x r_ta ("rta") or the splashback 0.364 r_ta ("sp"), then the record's M beyond is NOT added (mass flat);
        # PLT: the same, but the shell R2..r_out is renormalised so that M(r_ta) = Mfair (counted once, OTA1's total), shape kept.
        s = float(SHP_CFG["s"]); ro = {"rta": rta, "sp": 0.364 * rta}[SHP_CFG["rout"]]; ro = max(ro, R2)
        def inc(r):
            r = np.minimum(np.asarray(r, float), ro); y = np.maximum(r / R2, 1.0)
            return 4 * math.pi * rhoR2 * R2 ** 3 * (np.log(y) if abs(3 - s) < 1e-12 else (y ** (3 - s) - 1) / (3 - s))
        lam = 1.0
        if md == "PLT":
            I0 = float(inc(np.array([ro]))[0]); lam = (Mf - MR2) / I0 if I0 > 0 else 1.0
        info.update(lam=lam, ro_mpc=ro / MPC_, Mtot_over_Mfair=(MR2 + lam * float(inc(np.array([ro]))[0])) / Mf)
        def g(r):
            r = np.asarray(r, float); return np.where(r <= R2, f(r), MR2 + lam * inc(r))
        return g, info
    if md == "TRACE":
        # cold share tracks the record's baryons beyond R2 at the fair share: M_c(r) = M_c(R2) + X [M_b(r) - M_b(R2)], out to r_ta (flat beyond)
        Mb_ = lambda r: np.interp(np.minimum(np.asarray(r, float), rta), RM, pp["Mb"]); MbR2 = float(Mb_(np.array([R2]))[0])
        info.update(Mtot_over_Mfair=(MR2 + NAT_RRAT * (float(Mb_(np.array([rta]))[0]) - MbR2)) / Mf)
        def g(r):
            r = np.asarray(r, float); return np.where(r <= R2, f(r), MR2 + NAT_RRAT * (Mb_(r) - MbR2))
        return g, info
    if md == "SPZ":
        # OTA1's rescaling of the record's own beyond-R2 layout, but counted once inside the splashback r_sp = 0.364 r_ta (GC3's edge):
        # r <= R2 unchanged; R2 < r <= r_sp: M_c(R2) + lam [f(r) - M_c(R2)], lam set by M(r_sp) = Mfair; flat beyond r_sp
        rsp = max(0.364 * rta, R2); Msp = float(f(np.array([rsp]))[0]); inc0 = Msp - MR2
        lam = (Mf - MR2) / inc0 if inc0 > 1e-9 * Mf else float("nan"); info.update(lam=lam, ro_mpc=rsp / MPC_)
        if not np.isfinite(lam): return f, info
        def g(r):
            r = np.asarray(r, float); rr = np.minimum(r, rsp); return np.where(r <= R2, f(r), MR2 + lam * (f(rr) - MR2))
        return g, info
    if md == "ZOOMX":
        # the record's own zoom shape beyond R2 but with x measured from R2 in units of SHP_CFG["unit"] (e.g. the splashback-scaled radius):
        # M_c(r) = M_c(R2) + [f(R2 + (r - R2) / q) - M_c(R2)], q = SHP_CFG["q"]; q < 1 compresses the zoom's outer shell inward (twin / mutation)
        q = float(SHP_CFG["q"])
        def g(r):
            r = np.asarray(r, float); rr = R2 + (np.maximum(r, R2) - R2) / q; return np.where(r <= R2, f(r), f(rr))
        return g, info
    raise ValueError(md)
def zn1_fn(foot, tag, pp, z):
    f = _SHP_ORIG(foot, tag, pp, z)
    if ZN1_MODE != "fs": return f
    xc = "R500" not in pp; MPC_ = NX["MPC"]
    Mfs, R2, thr = zn1_m200_fs(pp["Mb"], z); rta = float(pp["rta"]); Mf = float(pp["Mfair"])
    rec = dict(i=(-1 if xc else SHP_CUR["i"]), hk=("xcop" if xc else SHP_CUR["hk"]), foot=foot, z=float(z), rta_mpc=rta / MPC_, Mfair=Mf)
    if Mfs is None or R2 >= rta:
        rec.update(case="unchanged_nofs" if Mfs is None else "unchanged_rta_le_R2"); g = f; info = {}
    else:
        g, info = _shp_rule(f, pp, z, R2, rta, Mf, xc)
        if SHP_CFG.get("mut") and g is not f:
            # MUTATE: the candidate's excess over the record beyond R2 applied with the opposite sign (mass kept monotone, >= M_c(R2))
            MR2_ = float(f(np.array([R2]))[0]); mm = np.where(RM <= R2, f(RM), np.maximum(2 * f(RM) - g(RM), MR2_)); mm = np.maximum.accumulate(mm); g0 = g
            g = lambda r, mm=mm, R2=R2: np.where(np.asarray(r, float) <= R2, f(np.asarray(r, float)), np.interp(np.asarray(r, float), RM, mm))
        rec.update(case="applied" if SHP_CFG["mode"] != "off" else "off", R2_mpc=R2 / MPC_, M2=Mfs, **info)
        rin = RM[RM <= R2]; rec["k_in"] = float(np.max(np.abs(g(rin) - f(rin)) / np.maximum(f(rin), 1e-300))) if len(rin) else 0.0
    if SHP_CFG.get("diag") and not xc and foot == "canonical":
        rr = _SHP_RD * MPC_; rec.update(R500_mpc=float(pp["R500"]), Mb_r=np.interp(rr, RM, pp["Mb"]).tolist(), Mc_rec=f(rr).tolist(), Mc_new=g(rr).tolist())
        if Mfs is not None:
            i_, hk_ = SHP_CUR["i"], SHP_CUR["hk"]
            rec["v_b"] = dvecN(i_, foot, hk_, pp["Mb"]).tolist()
            rec["v_in"] = dvecN(i_, foot, hk_, pp["Mb"] + f(np.minimum(RM, R2))).tolist()
            rec["v_rec"] = dvecN(i_, foot, hk_, pp["Mb"] + f(RM)).tolist()
            rec["v_new"] = dvecN(i_, foot, hk_, pp["Mb"] + g(RM)).tolist()
    SHP_STAT.append(rec); return g
