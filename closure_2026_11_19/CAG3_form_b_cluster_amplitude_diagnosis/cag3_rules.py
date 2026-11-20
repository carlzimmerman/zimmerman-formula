# CAG3 frozen candidates (CANDIDATES_FROZEN.md) on the record's cluster-path cold function zn1_fn ("fs" mode).
# Exec'd into a namespace that holds the record's zn1_def / zn3_def definitions (KiDS grader text, or OCS1's NZ for the HSC key).
# Needs CAG_CFG = {"mode": ..., "mut": bool}. Provides cag_apply(f, foot, pp, z) -> g and, for the grader, a wrapping zn1_fn.
CAG_STAT = []
_CAG_A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}; _CAG_G = 6.674e-11; _CAG_XS = 5.41; _CAG_GAL = 59.5
def _cag_law(Mb_r, r, foot):
    gN = _CAG_G * Mb_r / np.maximum(r, 1e-300) ** 2; nu = 0.5 + np.sqrt(0.25 + _CAG_A0[foot] / np.maximum(gN, 1e-300)); return Mb_r * (nu - 1.0)
def _cag_grid(fun):
    """tabulate a cold mass on RM, make it monotone, return an interpolating function."""
    m = np.maximum.accumulate(np.maximum(np.asarray(fun(RM), float), 0.0))
    return lambda r, m=m: np.interp(np.asarray(r, float), RM, m)
def _cag_zoomtot(pp, z, X):
    """K2: cold = f_c x the record's collisionless zoom profile, normalised so that its mass at r_ta is the whole patch charge X M_b,tot
    (counted on all baryons that fell in, not on the baryons retained inside R2); R2 = the zoom halo's own 200c radius."""
    _, _, thr = zn1_m200_fs(pp["Mb"], z); rta, Mf = float(pp["rta"]), float(pp["Mfair"]) * X / NAT_RRAT; fc = X / (1 + X)
    def lnm_at(M2, x):
        ln, xe = zn1_shape(math.log10(M2 / MSUNE), z); xx = np.minimum(np.asarray(x, float), xe)
        return np.where(xx >= math.exp(_ZX[0]), np.interp(np.log(np.maximum(xx, 1e-300)), _ZX, ln), ln[0] + 2 * (np.log(np.maximum(xx, 1e-300)) - _ZX[0])), xe
    def R2of(M2): return (3 * M2 / (4 * math.pi * thr)) ** (1 / 3)
    def hfun(lM):
        M2 = math.exp(lM); v, _ = lnm_at(M2, rta / R2of(M2)); return math.log(fc * M2) + float(v) - math.log(Mf)
    lo, hi = math.log(Mf * 1e-3), math.log(Mf * 10)
    lM = brentq(hfun, lo, hi, xtol=1e-12); M2 = math.exp(lM); R2 = R2of(M2)
    def g(r):
        r = np.minimum(np.asarray(r, float), rta); v, _ = lnm_at(M2, r / R2); return fc * M2 * np.exp(v)
    _, xe = lnm_at(M2, 1.0)
    return g, dict(M2=M2, R2=R2, x_ta=rta / R2, past_edge=bool(rta / R2 > xe))
def _cag_orig_X(f0, foot, pp, z, X):
    """K1: the record's own layout with the charge per baryon X in place of the native NAT_RRAT (R2 condition, f_c and the patch total)."""
    gl = _CAG_ORIG.__globals__; old = gl["NAT_RRAT"]
    try:
        gl["NAT_RRAT"] = X; g = _CAG_ORIG(foot, "A_c2b_refit", dict(pp, Mfair=float(pp["Mfair"]) * X / old), z)
    finally: gl["NAT_RRAT"] = old
    return g
def cag_apply(f, foot, pp, z):
    md = CAG_CFG["mode"]; info = dict(mode=md, foot=foot, xc=("R500" not in pp))
    Mb = lambda r: np.interp(np.minimum(np.asarray(r, float), float(pp["rta"])), RM, pp["Mb"]); Mf = float(pp["Mfair"])
    if md == "off": g = f
    elif md == "K1": g = _cag_orig_X(f, foot, pp, z, _CAG_XS)
    elif md == "K2": g, i2 = _cag_zoomtot(pp, z, NAT_RRAT); info.update(i2)
    elif md == "K3": g = _cag_grid(lambda r: np.minimum(np.maximum(f(r), _cag_law(Mb(r), r, foot)), Mf))
    elif md == "K4": g = _cag_grid(lambda r: np.minimum(_cag_law(Mb(r), r, foot), _CAG_GAL * float(pp["Mb"][-1])))
    elif md == "K5":
        g2, i2 = _cag_zoomtot(pp, z, NAT_RRAT); info.update(i2); g = _cag_grid(lambda r: np.minimum(np.maximum(g2(r), _cag_law(Mb(r), r, foot)), Mf))
    else: raise ValueError(md)
    if CAG_CFG.get("mut") and g is not f:
        g0 = g; g = _cag_grid(lambda r: np.maximum(2 * f(r) - g0(r), 0.0))      # MUTATE: the candidate's change applied with the opposite sign
    rr = RM[(RM > 3e21) & (RM < 1e23)]
    info["dM_max_rel"] = float(np.max(np.abs(g(rr) - f(rr)) / np.maximum(f(rr), 1e-300))) if len(rr) else 0.0
    info["Mend_over_Mfair"] = float(g(np.array([float(pp["rta"])]))[0] / Mf)
    CAG_STAT.append(info); return g
_CAG_ORIG = zn1_fn
def zn1_fn(foot, tag, pp, z):
    f = _CAG_ORIG(foot, tag, pp, z)
    if ZN1_MODE != "fs": return f
    return cag_apply(f, foot, pp, z)
