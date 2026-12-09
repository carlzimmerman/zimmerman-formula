"""RAW2 shared library: geometry, masses, perspective-exact relative velocities, pair search, chance skies,
mock templates (outer orbit + boost + hidden companions + noise) and the binned Poisson likelihood.

Every step here is OURS (FROZEN_CRITERIA.md section 2) except the mass relation (Banik+2024 eq. 6, EXTERNAL, kept)
and the inner-period population numbers (EXTERNAL, swept). Read with python3 -I; no network here.
"""
import numpy as np
from sklearn.neighbors import BallTree

G_SI = 6.674e-11
MSUN = 1.989e30
AU = 1.496e11
PC_AU = 206264.806
K474 = 4.74047e-3          # km/s per (mas/yr * pc)
A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
ANCHOR = {"canonical": 1.1614, "alt": 1.1917}
GEXT_PHYS = 1.9 * 9.36e-11  # registered: 1.9 * A0_CAN (pipeline line 92)
EDGES = np.array([-1.5, -1.1, -0.8, -0.5, -0.2, 0.1, 0.5, 1.0, 2.2])
VT_EDGES = np.arange(0.0, 3.0001, 0.1)
VTMAX = 3.0

# ---------------------------------------------------------------- masses (registered relation, re-implemented)
_xg = np.linspace(-1.46, 0.99, 4000)
_MGg = 4.887 - 5.693 * _xg + 0.4164 * _xg ** 2 + 0.9611 * _xg ** 3
_o = np.argsort(_MGg)
_MGs, _xs = _MGg[_o], _xg[_o]


def mass_of_MG(MG, beta=0.0):
    m = np.exp(np.interp(np.clip(MG, 0.6, 11.1), _MGs, _xs))
    if beta:
        m = m * (m / 0.8) ** beta
    return m


def y_newt_from_obs(y_obs):
    return 0.5 * (-1.0 + np.sqrt(1.0 + 4.0 * y_obs ** 2))


def y_ext(footing):
    return y_newt_from_obs(GEXT_PHYS / A0[footing])


# ---------------------------------------------------------------- sky geometry
def unit_vectors(ra_deg, dec_deg):
    a, d = np.radians(ra_deg), np.radians(dec_deg)
    ca, sa, cd, sd = np.cos(a), np.sin(a), np.cos(d), np.sin(d)
    n = np.stack([cd * ca, cd * sa, sd], -1)
    ea = np.stack([-sa, ca, np.zeros_like(a)], -1)
    ed = np.stack([-sd * ca, -sd * sa, cd], -1)
    return n, ea, ed


def ang_sep_rad(ra1, dec1, ra2, dec2):
    n1, _, _ = unit_vectors(ra1, dec1)
    n2, _, _ = unit_vectors(ra2, dec2)
    c = np.cross(n1, n2)
    return np.arctan2(np.linalg.norm(c, axis=-1), np.sum(n1 * n2, -1))


def rel_velocity(ra1, dec1, ra2, dec2, w1, w2, ew1, ew2, pma1, pmd1, pma2, pmd2, rv_sys, perspective=True,
                 zp=0.0):
    """Returns (dvx, dvy) km/s in the (e_alpha, e_delta) basis at n0, the common distance d (pc), theta (rad),
    and the sky unit separation direction (sx, sy) in that basis, plus |n1-n2|_perp (rad)."""
    w1, w2 = w1 + zp, w2 + zp
    iv1, iv2 = 1 / ew1 ** 2, 1 / ew2 ** 2
    w = (w1 * iv1 + w2 * iv2) / (iv1 + iv2)
    d = 1000.0 / w
    n1, ea1, ed1 = unit_vectors(ra1, dec1)
    n2, ea2, ed2 = unit_vectors(ra2, dec2)
    n0 = n1 + n2
    n0 /= np.linalg.norm(n0, axis=-1, keepdims=True)
    ra0 = np.degrees(np.arctan2(n0[:, 1], n0[:, 0]))
    dec0 = np.degrees(np.arcsin(np.clip(n0[:, 2], -1, 1)))
    _, ea0, ed0 = unit_vectors(ra0, dec0)
    theta = ang_sep_rad(ra1, dec1, ra2, dec2)
    sep = n2 - n1
    sx, sy = np.sum(sep * ea0, -1), np.sum(sep * ed0, -1)
    sn = np.hypot(sx, sy)
    if perspective:
        v1 = K474 * d[:, None] * (pma1[:, None] * ea1 + pmd1[:, None] * ed1) + rv_sys[:, None] * n1
        v2 = K474 * d[:, None] * (pma2[:, None] * ea2 + pmd2[:, None] * ed2) + rv_sys[:, None] * n2
        dv = v1 - v2
        return np.sum(dv * ea0, -1), np.sum(dv * ed0, -1), d, theta, sx / sn, sy / sn, sn
    # registered builder: |Delta mu| * d, mean of the two inverse parallaxes
    dd = 0.5 * (1000 / w1 + 1000 / w2)
    return K474 * dd * (pma1 - pma2), K474 * dd * (pmd1 - pmd2), dd, theta, sx / sn, sy / sn, sn


# ---------------------------------------------------------------- star list and pair search
def star_mask(S, snr=40.0, ruwe=1.4, ipd=True, nss=True, nss_ids=None):
    m = (S["phot_g_mean_mag"] < 17) & (np.abs(S["b"]) > 15) & (S["parallax"] > 4.0)
    m &= S["parallax"] / S["parallax_error"] >= snr
    r = S["ruwe"]
    m &= np.isfinite(r) & (r < ruwe)
    if ipd:
        m &= S["ipd_frac_multi_peak"] <= 2
    if nss and nss_ids is not None:
        m &= ~np.isin(S["source_id"], nss_ids)
    m &= np.isfinite(S["pmra"]) & np.isfinite(S["pmdec"])
    return np.nonzero(m)[0]


def pair_quantities(S, a, b, ra_b=None, dec_b=None, perspective=True, zp=0.0, beta=0.0, s_err_infl=1.0):
    """All per-pair numbers from raw columns. a, b index S; (ra_b, dec_b) override b's position (shifted sky)."""
    ra1, dec1 = S["ra"][a], S["dec"][a]
    ra2 = S["ra"][b] if ra_b is None else ra_b
    dec2 = S["dec"][b] if dec_b is None else dec_b
    w1, w2 = S["parallax"][a], S["parallax"][b]
    ew1, ew2 = S["parallax_error"][a].astype(float), S["parallax_error"][b].astype(float)
    rv1, rv2 = S["radial_velocity"][a].astype(float), S["radial_velocity"][b].astype(float)
    erv1, erv2 = S["radial_velocity_error"][a].astype(float), S["radial_velocity_error"][b].astype(float)
    f1, f2 = np.isfinite(rv1) & (erv1 > 0), np.isfinite(rv2) & (erv2 > 0)
    i1 = np.where(f1, 1 / np.where(f1, erv1, 1) ** 2, 0.0)
    i2 = np.where(f2, 1 / np.where(f2, erv2, 1) ** 2, 0.0)
    has_rv = (i1 + i2) > 0
    rv_sys = np.where(has_rv, (np.nan_to_num(rv1) * i1 + np.nan_to_num(rv2) * i2) / np.where(has_rv, i1 + i2, 1), 0.0)
    dvx, dvy, d, theta, ux, uy, nsep = rel_velocity(ra1, dec1, ra2, dec2, w1, w2, ew1, ew2,
                                                     S["pmra"][a], S["pmdec"][a], S["pmra"][b], S["pmdec"][b],
                                                     rv_sys, perspective, zp)
    s_au = d * theta * PC_AU
    G1, G2 = S["phot_g_mean_mag"][a].astype(float), S["phot_g_mean_mag"][b].astype(float)
    M1 = mass_of_MG(G1 - 5 * np.log10(d / 10), beta)
    M2 = mass_of_MG(G2 - 5 * np.log10(d / 10), beta)
    M = M1 + M2
    vc = np.sqrt(G_SI * M * MSUN / (s_au * AU)) / 1e3
    sdw = np.hypot(ew1, ew2) * s_err_infl
    return dict(dvx=dvx, dvy=dvy, d=d, theta=theta, ux=ux, uy=uy, nsep=nsep, s_au=s_au, M1=M1, M2=M2, M=M, vc=vc,
                vt=np.hypot(dvx, dvy) / vc, has_rv=has_rv, dw=w1 - w2, sdw=sdw, w=1000.0 / d)


def depth_ok(dw, sdw, w, s_au):
    s_pc = s_au / PC_AU
    return np.abs(dw) < 3 * sdw + w ** 2 * 3 * s_pc / 1000.0


def search_edges(S, idx, s_max_au=50_000.0, shift_pa_deg=None, shift_deg=0.5, vt_max=6.0, nproc_chunks=1):
    """Candidate edges among stars idx (indices into S). If shift_pa_deg is given, the second list is the star list
    moved shift_deg along that position angle (chance sky). Returns arrays a, b (S indices) and shifted (ra, dec)."""
    ra, dec = S["ra"][idx], S["dec"][idx]
    if shift_pa_deg is not None:
        pa = np.radians(shift_pa_deg)
        dec_s = np.clip(dec + shift_deg * np.cos(pa), -89.999, 89.999)
        ra_s = (ra + shift_deg * np.sin(pa) / np.cos(np.radians(dec))) % 360
    else:
        ra_s, dec_s = ra, dec
    tree = BallTree(np.vstack([np.radians(dec), np.radians(ra)]).T, leaf_size=40, metric="haversine")
    w = S["parallax"][idx]
    A, B = [], []
    for ch in np.array_split(np.arange(len(idx)), 50):
        thmax = s_max_au / PC_AU * w[ch] / 1000.0      # rad = s/d, d = 1000/w pc
        q = np.vstack([np.radians(dec_s[ch]), np.radians(ra_s[ch])]).T
        inds = tree.query_radius(q, r=thmax)
        for i, js in zip(ch, inds):
            if shift_pa_deg is None:
                js = js[js > i]
            if len(js):
                A.append(np.full(len(js), i))
                B.append(js)
    if not A:
        return np.zeros(0, int), np.zeros(0, int), None, None
    A, B = np.concatenate(A), np.concatenate(B)
    # A is the (possibly shifted) star, B the unshifted partner
    return idx[A], idx[B], ra_s[A], dec_s[A]


def edge_test(S, a, b, ra_a=None, dec_a=None, s_max_au=50_000.0, vt_max=6.0, **kw):
    """Orient brighter first; apply the candidate-edge test (2.5 with D1). Returns (a, b, Q, keep)."""
    if ra_a is None:
        Q = pair_quantities(S, b, a, **kw)
    else:
        Q = pair_quantities(S, b, a, ra_b=ra_a, dec_b=dec_a, **kw)
    sv = np.sqrt((S["pmra_error"][a].astype(float) ** 2 + S["pmra_error"][b].astype(float) ** 2
                  + S["pmdec_error"][a].astype(float) ** 2 + S["pmdec_error"][b].astype(float) ** 2) / 2)
    svt = K474 * Q["d"] * sv / Q["vc"]
    keep = (Q["s_au"] < s_max_au) & depth_ok(Q["dw"], Q["sdw"], Q["w"], Q["s_au"]) & (Q["vt"] < vt_max + 3 * svt)
    keep &= Q["theta"] > 0
    return keep


def isolate(a, b):
    ids = np.concatenate([a, b])
    v, c = np.unique(ids, return_counts=True)
    multi = v[c > 1]
    return ~(np.isin(a, multi) | np.isin(b, multi))


def cluster_counts(S, idx, a, b, r_pc=3.0, dv_kms=3.0):
    """Number of other stars (from idx) within r_pc projected of star a, parallax-consistent (3 sigma + 3 pc depth),
    tangential-velocity difference < dv_kms (no perspective correction at this coarse cut)."""
    tree = BallTree(np.vstack([np.radians(S["dec"][idx]), np.radians(S["ra"][idx])]).T, leaf_size=40,
                    metric="haversine")
    out = np.zeros(len(a), int)
    w = S["parallax"][a]
    th = r_pc * w / 1000.0
    q = np.vstack([np.radians(S["dec"][a]), np.radians(S["ra"][a])]).T
    inds = tree.query_radius(q, r=th)
    for k, js in enumerate(inds):
        js = idx[js]
        js = js[(js != a[k]) & (js != b[k])]
        if not len(js):
            continue
        wk = w[k]
        dw = np.abs(S["parallax"][js] - wk)
        ok = dw < 3 * np.hypot(S["parallax_error"][js], S["parallax_error"][a[k]]) + wk ** 2 * r_pc / 1000.0
        dpm = np.hypot(S["pmra"][js] - S["pmra"][a[k]], S["pmdec"][js] - S["pmdec"][a[k]])
        ok &= K474 * (1000.0 / wk) * dpm < dv_kms
        out[k] = int(ok.sum())
    return out


# ---------------------------------------------------------------- noise covariance (2.4)
def pair_cov(S, a, b, Q, corr=None, infl=1.0, sig_rv_sys=40.0, gtable=False):
    """2x2 covariance of (dvx, dvy) in km^2/s^2. corr: dict source_id -> (plx_pmra_corr, plx_pmdec_corr)."""
    d = Q["d"]
    if gtable:
        from_g = lambda g: np.interp(g, [6., 12., 14., 15., 16., 17., 18., 19., 20.],
                                     [.016, .014, .016, .020, .035, .070, .140, .300, .700]) * (66 / 34.) ** -1.5
        s1, s2 = from_g(S["phot_g_mean_mag"][a]), from_g(S["phot_g_mean_mag"][b])
        var = (K474 * d) ** 2 * (s1 ** 2 + s2 ** 2)
        C = np.zeros((len(a), 2, 2))
        C[:, 0, 0] = C[:, 1, 1] = var
        return C
    C = np.zeros((len(a), 2, 2))
    for s in (a, b):
        ea, ed = S["pmra_error"][s].astype(float) * infl, S["pmdec_error"][s].astype(float) * infl
        r = S["pmra_pmdec_corr"][s].astype(float)
        C[:, 0, 0] += ea ** 2
        C[:, 1, 1] += ed ** 2
        C[:, 0, 1] += r * ea * ed
    C[:, 1, 0] = C[:, 0, 1]
    C *= (K474 * d)[:, None, None] ** 2
    # distance term (common d from both parallaxes), with parallax-pm correlations where fetched
    ew1, ew2 = S["parallax_error"][a].astype(float) * infl, S["parallax_error"][b].astype(float) * infl
    iv1, iv2 = 1 / ew1 ** 2, 1 / ew2 ** 2
    c1, c2 = iv1 / (iv1 + iv2), iv2 / (iv1 + iv2)
    sw = 1 / np.sqrt(iv1 + iv2)
    w = 1000.0 / d
    rel = sw / w
    dv = np.stack([Q["dvx"], Q["dvy"]], -1)
    C += rel[:, None, None] ** 2 * dv[:, :, None] * dv[:, None, :]
    if corr is not None:
        # cov(delta v, delta d/d) cross term; corr = (rho_w_mua_a, rho_w_mud_a, rho_w_mua_b, rho_w_mud_b) arrays
        for s, cc, sgn, ra_, rd_ in ((a, c1, 1.0, corr[0], corr[1]), (b, c2, -1.0, corr[2], corr[3])):
            ra_, rd_ = np.nan_to_num(ra_), np.nan_to_num(rd_)
            ew = S["parallax_error"][s].astype(float) * infl
            cov_w_mua = ra_ * ew * S["pmra_error"][s].astype(float) * infl
            cov_w_mud = rd_ * ew * S["pmdec_error"][s].astype(float) * infl
            xa = sgn * K474 * d * (-cc / w) * cov_w_mua
            xd = sgn * K474 * d * (-cc / w) * cov_w_mud
            X = np.stack([xa, xd], -1)
            C += X[:, :, None] * dv[:, None, :] + dv[:, :, None] * X[:, None, :]
    # missing-RV term along the separation direction
    nrv = ~Q["has_rv"]
    u = np.stack([Q["ux"], Q["uy"]], -1)
    C += (nrv * (sig_rv_sys * Q["nsep"]) ** 2)[:, None, None] * u[:, :, None] * u[:, None, :]
    return C


# ---------------------------------------------------------------- unit orbits (2.7)
def unit_orbits(n, alpha, rng):
    """a = 1, f(e) proportional to e^alpha, uniform mean anomaly, isotropic orientation. Returns projected r (x, y),
    z, r3d and velocity (vx, vy) in units sqrt(G M / a)."""
    e = rng.uniform(0, 1, n) ** (1.0 / (alpha + 1.0))
    e = np.minimum(e, 0.999)
    Ma = rng.uniform(0, 2 * np.pi, n)
    E = Ma.copy()
    for _ in range(60):
        E -= (E - e * np.sin(E) - Ma) / (1 - e * np.cos(E))
    bb = np.sqrt(1 - e ** 2)
    xo, yo = np.cos(E) - e, bb * np.sin(E)
    Ed = 1.0 / (1 - e * np.cos(E))
    vxo, vyo = -np.sin(E) * Ed, bb * np.cos(E) * Ed
    Om, w_ = rng.uniform(0, 2 * np.pi, n), rng.uniform(0, 2 * np.pi, n)
    ci = rng.uniform(-1, 1, n)
    si = np.sqrt(1 - ci ** 2)
    cO, sO, cw, sw = np.cos(Om), np.sin(Om), np.cos(w_), np.sin(w_)
    P = np.stack([cO * cw - ci * sO * sw, sO * cw + ci * cO * sw, si * sw])
    Qv = np.stack([-cO * sw - ci * sO * cw, -sO * sw + ci * cO * cw, si * cw])
    r = xo * P + yo * Qv
    v = vxo * P + vyo * Qv
    r3 = np.linalg.norm(r, axis=0)
    vv = np.sum(v[:, :1000] ** 2, 0)
    assert np.allclose(vv, 2 / r3[:1000] - 1, rtol=1e-8)
    return r[0], r[1], r[2], r3, v[0], v[1]


def ls_slope_factor_and_resid(x):
    """Least-squares fit of a line to cos(omega t + phi) sampled uniformly at 24 epochs over [-T/2, T/2], x = omega T/2.
    Returns (F, R): slope = F * instantaneous derivative at t = 0 for the sin part; R = rms residual / amplitude
    averaged over phase (computed numerically, phase-averaged)."""
    t = np.linspace(-1, 1, 24)                 # in units of T/2
    tt = t - t.mean()
    out_F = np.empty_like(x)
    out_R = np.empty_like(x)
    for k, xv in enumerate(x):
        s = np.sin(xv * t)                     # odd part -> slope
        c = np.cos(xv * t)                     # even part -> no slope
        slope = np.sum(s * tt) / np.sum(tt * tt)            # per unit (T/2)
        out_F[k] = slope / xv if xv > 0 else 1.0           # relative to the true derivative xv
        rs = s - slope * tt
        rc = c - c.mean()
        out_R[k] = np.sqrt(0.5 * (np.mean(rs ** 2) + np.mean(rc ** 2)))
    return out_F, out_R


_XG = np.logspace(-4, 5, 400)
_FG, _RG = ls_slope_factor_and_resid(_XG)


def ls_F(x):
    return np.interp(np.log(x), np.log(_XG), _FG)


def ls_R(x):
    return np.interp(np.log(x), np.log(_XG), _RG)


# ---------------------------------------------------------------- per-pair mock templates
def build_templates(P, alpha, lam, K, rng, kick=None, mass_scatter=0.05, nunit=400_000, ruwe_cut=1.4):
    """P: dict of per-pair arrays (s_au, M1, M2, d, w, sdw, cov (n,2,2), ux, uy, splx1, splx2, M).
    Returns dict of (n, K) arrays: vx, vy (unit v~, sky basis), rs (r/s), dz_ok (depth test mirror), zeta (mass),
    kicked branch: kx, ky (km/s), kkeep, mfac, and noise standard normals."""
    n = len(P["s_au"])
    rx, ry, rz, r3, vx, vy = unit_orbits(nunit, alpha, rng)
    rho = np.hypot(rx, ry)
    wgt = rho ** (lam - 1.0)
    wgt /= wgt.sum()
    pick = rng.choice(nunit, size=(n, K), p=wgt)
    rho_p = rho[pick]
    # rotate so the projected separation aligns with the observed separation direction (ux, uy)
    phi_r = np.arctan2(ry[pick], rx[pick])
    phi_o = np.arctan2(P["uy"], P["ux"])[:, None]
    rot = phi_o - phi_r
    cr, sr = np.cos(rot), np.sin(rot)
    vxs = (vx[pick] * cr - vy[pick] * sr) * np.sqrt(rho_p)
    vys = (vx[pick] * sr + vy[pick] * cr) * np.sqrt(rho_p)
    rs = r3[pick] / rho_p
    zs = rz[pick] / rho_p
    # depth test mirror (D1)
    s_pc = P["s_au"][:, None] / PC_AU
    dw_true = P["w"][:, None] ** 2 * zs * s_pc / 1000.0
    dw_obs = dw_true + P["sdw"][:, None] * rng.standard_normal((n, K))
    dz_ok = np.abs(dw_obs) < 3 * P["sdw"][:, None] + P["w"][:, None] ** 2 * 3 * s_pc / 1000.0
    T = dict(vx=vxs, vy=vys, rs=rs, dz_ok=dz_ok, zeta=1 + mass_scatter * rng.standard_normal((n, K)),
             z1=rng.standard_normal((n, K)), z2=rng.standard_normal((n, K)),
             z1k=rng.standard_normal((n, K)), z2k=rng.standard_normal((n, K)))
    if kick is not None:
        T.update(kick_draws(P, rs, kick, rng, K, ruwe_cut))
    return T


def kick_draws(P, rs, kick, rng, K, ruwe_cut):
    n = len(P["s_au"])
    host = rng.integers(0, 2, (n, K))
    Mph_h = np.where(host == 0, P["M1"][:, None], P["M2"][:, None])
    Mph_o = np.where(host == 0, P["M2"][:, None], P["M1"][:, None])
    splx_h = np.where(host == 0, P["splx1"][:, None], P["splx2"][:, None])
    q = rng.uniform(0.1, 1.0, (n, K))
    Mh = Mph_h / (1 + q ** 4) ** 0.25
    r3_au = rs * P["s_au"][:, None]
    # log10 P[d] ~ N(mu, sig) truncated to P > 1 d and a < r3/3  (inverse-CDF on the truncated interval)
    from scipy.stats import norm
    mtot = Mh * (1 + q)
    a_max = r3_au / 3.0
    P_max_d = 365.25 * np.sqrt(a_max ** 3 / mtot)
    lo = norm.cdf((0.0 - kick["mu"]) / kick["sig"])
    hi = norm.cdf((np.log10(P_max_d) - kick["mu"]) / kick["sig"])
    u = lo + (hi - lo) * rng.uniform(0, 1, (n, K))
    logP = kick["mu"] + kick["sig"] * norm.ppf(np.clip(u, 1e-12, 1 - 1e-12))
    Pd = 10 ** logP
    a_in = (mtot * (Pd / 365.25) ** 2) ** (1 / 3.0)                  # AU
    v_rel = 29.78 * np.sqrt(mtot / a_in)                              # km/s
    fph = q / (1 + q) - q ** 4 / (1 + q ** 4)
    # circular inner orbit, isotropic orientation, uniform phase; projected photocentre velocity at mid-epoch
    ci = rng.uniform(-1, 1, (n, K))
    ph = rng.uniform(0, 2 * np.pi, (n, K))
    Om = rng.uniform(0, 2 * np.pi, (n, K))
    # in-plane position (cos ph, sin ph), velocity (-sin ph, cos ph); project with inclination ci about node Om
    vxp, vyp = -np.sin(ph), np.cos(ph) * ci
    xp, yp = np.cos(ph), np.sin(ph) * ci
    cO, sO = np.cos(Om), np.sin(Om)
    vX, vY = vxp * cO - vyp * sO, vxp * sO + vyp * cO
    xX, xY = xp * cO - yp * sO, xp * sO + yp * cO
    x = np.pi * (66.0 / 12.0) / (Pd / 365.25)                         # omega T / 2
    F = ls_F(x)
    amp_v = fph * v_rel * F
    kx, ky = amp_v * vX, amp_v * vY
    d = P["d"][:, None]
    proj_sep_arcsec = a_in * np.hypot(xX, xY) / d
    wob_mas = fph * a_in / d * 1000.0 * ls_R(x)                       # rms residual of the photocentre (mas)
    eps_thr = kick["cR"] * np.sqrt(ruwe_cut ** 2 - 1.0) * 5.9 * splx_h
    kkeep = (proj_sep_arcsec <= kick["th_res"]) & (wob_mas <= eps_thr)
    mfac = (Mph_o + Mh * (1 + q)) / (Mph_o + Mph_h)
    return dict(kx=kx, ky=ky, kkeep=kkeep, mfac=mfac)


# ---------------------------------------------------------------- evaluation and likelihood
def chol2(C):
    a = np.sqrt(np.maximum(C[:, 0, 0], 1e-30))
    b = C[:, 1, 0] / a
    c = np.sqrt(np.maximum(C[:, 1, 1] - b ** 2, 1e-30))
    return a, b, c


def mock_vt(P, T, gamma_inf, kappa, footing, branch, L, unbound_sig=None):
    """v~ of every mock of every pair, for branch 0 (no companion), 1 (companion), 2 (unbound co-moving)."""
    yE = y_ext(footing)
    yp = P["y"][:, None]
    vc = P["vc"][:, None]
    la, lb, lc = L
    if branch == 2:
        ux = unbound_sig * T["z1k"]
        uy = unbound_sig * T["z2k"]
        w = np.ones_like(ux, bool)
    else:
        mf = T["mfac"] if branch == 1 else 1.0
        ytrue = yp * mf / T["rs"] ** 2
        gam = 1.0 + (gamma_inf - 1.0) * yE / (yE + ytrue)
        scale = kappa * gam * np.sqrt(mf) * T["zeta"] * vc
        ux = scale * T["vx"]
        uy = scale * T["vy"]
        w = T["dz_ok"].copy()
        if branch == 1:
            ux = ux + T["kx"]
            uy = uy + T["ky"]
            w &= T["kkeep"]
    ux = ux + la[:, None] * T["z1"]
    uy = uy + lb[:, None] * T["z1"] + lc[:, None] * T["z2"]
    return np.hypot(ux, uy) / vc, w


def cic_hist(ybin, vt, w, nyb):
    """Cloud-in-cell histogram over (y bin, v~ bin centres), weights w; returns (nyb, nvt)."""
    nv = len(VT_EDGES) - 1
    h = 0.1
    t = vt / h - 0.5
    i0 = np.floor(t).astype(int)
    f = t - i0
    ok = w & (vt < VTMAX)
    out = np.zeros(nyb * nv)
    for ii, ww in ((i0, 1 - f), (i0 + 1, f)):
        ii_c = np.clip(ii, 0, nv - 1)
        k = (np.broadcast_to(ybin[:, None], vt.shape) * nv + ii_c)[ok]
        out += np.bincount(k, weights=ww[ok], minlength=nyb * nv)
    return out.reshape(nyb, nv)


def template_hists(P, T, gamma_inf, kappa, footing, L, ybin, nyb, branches=(0, 1), unbound_sig=None):
    H = []
    for br in branches:
        vt, w = mock_vt(P, T, gamma_inf, kappa, footing, br, L, unbound_sig)
        h = cic_hist(ybin, vt, w, nyb)
        s = h.sum(1, keepdims=True)
        H.append(np.where(s > 0, h / np.where(s > 0, s, 1), 0.0))
    return H


def neg2lnL(N, C, Pm):
    A = np.maximum(N.sum(1, keepdims=True) - C.sum(1, keepdims=True), 0.0)
    mu = A * np.maximum(Pm, 1e-6) + C
    mu = np.maximum(mu, 1e-9)
    return 2.0 * np.sum(mu - N * np.log(mu))
