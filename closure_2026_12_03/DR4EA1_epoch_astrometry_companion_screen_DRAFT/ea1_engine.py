"""DR4EA1 shared engine (DRAFT, NOT IN FORCE): a simplified Gaia epoch-astrometry simulator for planning only.

Model (stated, not fitted to any pair velocity):
- 66 months, T = 5.5 yr, centred on the DR4 reference epoch. 24 visibility periods placed in 24 equal slots (one uniform
  draw per slot); each visibility period holds 2 or 3 field-of-view transits within 1 day with nearly the same scan angle
  (ESA CU9 table 22.3: mean visibility_periods_used 20.7 and mean matched_transits 41.1 over ALL 2.79 billion sources;
  G < 17 stars at |b| > 15 deg get more; 24 and 60 are PLANNING ASSUMPTIONS, PROVISIONAL).
- Each transit gives ONE along-scan (AL) coordinate w = sin(psi) x + cos(psi) y + f_w plx (+ noise), as in ESA's local
  plane coordinates (documentation eq. 4.144). The AL parallax factor is a proxy f_w = 0.8 sin(2 pi t + psi) (not the scan
  law; it matters only for periods near 1 yr).
- The per-transit noise sigma_e is set, star by star, so that the 5-parameter fit's formal proper-motion error equals the
  DR4 value at the star's G: sigma_pm(G) of the frozen pipeline (DR3 Lindegren table x 0.372) x 0.92 (DR4NZ1: real / table
  median) x 1.15 (ESA: formal errors underestimated by 1.05-1.3). Every detection number therefore rests on DR4's own
  stated proper-motion errors, not on a literature per-CCD precision. sigma_CCD = 3 sigma_e (9 AF CCDs, independent).
- Statistics for a star (linear Gaussian model, so each is a noncentral chi-square whose noncentrality is the noise-free
  signal's own value): D1 = chi2(5p) - chi2(7p) (acceleration, 2 dof), D2 = chi2(7p) - chi2(9p) (jerk, 2 dof),
  D3 = chi2(9p) (residual, N - 9 dof). RUWE^2 = noncentral chi2(535, 535 V5 / sigma_CCD^2) / 535 with V5 the mean square
  of the signal left after the 5p fit.
- The companion's photocentre: offset = -(B - beta) r_rel, B = m2 / (m1 + m2), beta = L2 / (L1 + L2) in G.
"""
import numpy as np

T_YR = 5.5
N_VP = 24
N_TR = 60
KMS_PER_MASYR_KPC = 4.74047   # v [km/s] = 4.74047 * mu [mas/yr] * d [kpc]
FAC_REAL = 0.92               # DR4NZ1: real / table proper-motion error
FAC_INFL = 1.15               # ESA: formal errors too small by 1.05-1.3 (central 1.15)


def make_patterns(n_pat, seed):
    """n_pat scan/time patterns of N_TR transits; returns times (yr), psi (rad), f_w, and projection matrices."""
    rng = np.random.default_rng(seed)
    t = np.empty((n_pat, N_TR)); psi = np.empty((n_pat, N_TR))
    for p in range(n_pat):
        centres = (np.arange(N_VP) + rng.uniform(0, 1, N_VP)) * T_YR / N_VP - T_YR / 2
        counts = np.full(N_VP, 2); counts[rng.choice(N_VP, N_TR - 2 * N_VP, replace=False)] += 1
        tt, pp = [], []
        for c, n in zip(centres, counts):
            ps = rng.uniform(0, 2 * np.pi)
            for j in range(n):
                tt.append(c + rng.uniform(0, 1.0) / 365.25); pp.append(ps + np.radians(rng.normal(0, 2)))
        t[p] = tt; psi[p] = pp
    s, c = np.sin(psi), np.cos(psi)
    fw = 0.8 * np.sin(2 * np.pi * t + psi)
    A9 = np.stack([s, c, s * t, c * t, fw, s * t ** 2 / 2, c * t ** 2 / 2, s * t ** 3 / 6, c * t ** 3 / 6], axis=2)
    out = dict(t=t, psi=psi)
    for k in (5, 7, 9):
        A = A9[:, :, :k]
        AtA_inv = np.linalg.inv(np.einsum("pnk,pnl->pkl", A, A))
        pinv = np.einsum("pkl,pnl->pkn", AtA_inv, A)              # (p, k, n)
        out[f"R{k}"] = np.eye(N_TR)[None] - np.einsum("pnk,pkm->pnm", A, pinv)   # residual makers
        if k == 5:
            out["pinv5"] = pinv
            out["cmu"] = 0.5 * (AtA_inv[:, 2, 2] + AtA_inv[:, 3, 3])  # mean formal var factor of mu
    return out


def kepler_offsets(P_yr, e, a_au, inc, Om, om, M0, t):
    """relative orbit (companion minus primary) projected on the sky, AU; t shape (n, N) or (N,)."""
    n = len(P_yr)
    M = M0[:, None] + 2 * np.pi * t / P_yr[:, None]
    E = M.copy()
    for _ in range(40):
        E = E - (E - e[:, None] * np.sin(E) - M) / (1 - e[:, None] * np.cos(E))
    X = a_au[:, None] * (np.cos(E) - e[:, None]); Y = a_au[:, None] * np.sqrt(1 - e[:, None] ** 2) * np.sin(E)
    cO, sO, cw, sw, ci = np.cos(Om), np.sin(Om), np.cos(om), np.sin(om), np.cos(inc)
    A = (cO * cw - sO * sw * ci); B = (sO * cw + cO * sw * ci)
    F = (-cO * sw - sO * cw * ci); G = (-sO * sw + cO * cw * ci)
    x = A[:, None] * X + F[:, None] * Y          # East-like
    y = B[:, None] * X + G[:, None] * Y          # North-like
    return x, y


def star_stats(pat, idx, sig_mu_target, off_x_mas, off_y_mas, rng):
    """pat: patterns; idx: pattern index per star; sig_mu_target: mas/yr per star (true noise level);
    off_*: (n, N_TR) photocentre offsets in mas (zeros for single stars). Returns dict of per-star quantities."""
    n = len(idx)
    sig_e = sig_mu_target / np.sqrt(pat["cmu"][idx])
    s = np.sin(pat["psi"][idx]) * off_x_mas + np.cos(pat["psi"][idx]) * off_y_mas
    out = {}
    ss = {k: np.zeros(n) for k in (5, 7, 9)}
    coef = np.zeros((n, 5))
    for p in np.unique(idx):                       # group stars by pattern: no (n, N, N) copies
        m = idx == p; sp = s[m]
        for k in (5, 7, 9):
            r = sp @ pat[f"R{k}"][p].T
            ss[k][m] = np.sum(r * r, axis=1)
        coef[m] = sp @ pat["pinv5"][p].T
    out["dmu_x"], out["dmu_y"] = coef[:, 2], coef[:, 3]                 # mas/yr bias of the 5p proper motion
    lam1 = np.maximum(ss[5] - ss[7], 0) / sig_e ** 2
    lam2 = np.maximum(ss[7] - ss[9], 0) / sig_e ** 2
    lam3 = ss[9] / sig_e ** 2
    out["lam1"], out["lam2"], out["lam3"] = lam1, lam2, lam3
    out["D1"] = _ncx2(rng, 2, lam1); out["D2"] = _ncx2(rng, 2, lam2); out["D3"] = _ncx2(rng, N_TR - 9, lam3)
    V5 = ss[5] / N_TR
    lam_r = 535 * V5 / (9 * sig_e ** 2)
    out["ruwe"] = np.sqrt(_ncx2(rng, 535, lam_r) / 535)
    out["sig_e"] = sig_e
    return out


def _ncx2(rng, dof, lam):
    lam = np.asarray(lam, float)
    x = rng.chisquare(dof, lam.shape)
    m = lam > 0
    if m.any():
        x[m] = rng.noncentral_chisquare(dof, lam[m])
    return x


def chi2_isf(dof, p, seed=777, n=4_000_000):
    """upper-tail quantile of chi-square (exact for dof 2; fixed-seed Monte Carlo otherwise)."""
    if dof == 2:
        return -2 * np.log(p)
    x = np.random.default_rng(seed).chisquare(dof, n)
    return float(np.quantile(x, 1 - p))


class Detector:
    """the registered detector: a star is FLAGGED if any of D1/k1, D2/k2, D3/k3 exceeds the chi-square upper quantile at
    p = FAR / 3, where k_i = median(D_i over field stars in the cell) / median(chi-square_dof) (robust scale, so real binaries
    in the field barely move it)."""
    def __init__(self, far):
        self.far = far; self.p = far / 3
        self.q = (chi2_isf(2, self.p), chi2_isf(2, self.p), chi2_isf(N_TR - 9, self.p))
        self.med = (2 * np.log(2), 2 * np.log(2), float(np.median(np.random.default_rng(778).chisquare(N_TR - 9, 2_000_000))))
        self.k = (1.0, 1.0, 1.0)

    def calibrate(self, field):
        self.k = tuple(float(np.median(field[f"D{i + 1}"]) / self.med[i]) for i in range(3))
        return self.k

    def flag(self, st):
        return (st["D1"] / self.k[0] > self.q[0]) | (st["D2"] / self.k[1] > self.q[1]) | (st["D3"] / self.k[2] > self.q[2])
