"""QAC2 common machinery (criteria FROZEN_CRITERIA.md, commit ae09cad302). POST HOC, information only.

Loading (QAC1's frozen selection rule), the whitened basis cached on disk, a chunked replica of QAC1's frozen fit for
l_max > 3, linear estimator weights for mock skies, Rademacher mocks, the second-path cell estimator, the split masks.
QAC1's code is imported read-only. kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED.
Adopts nothing.
"""
import os, sys, json, hashlib
import numpy as np
np.seterr(divide="ignore", over="ignore", invalid="ignore")
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
QDIR = os.path.join(ROOT, "closure_2026_12_02", "QAC1_quasar_solar_acceleration")
WORK = os.path.join(ROOT, "_external_data", "qac2_work")
os.makedirs(WORK, exist_ok=True)
sys.path.insert(0, QDIR)
import qac1_fit as Q  # noqa: E402

LMAX_T = 6                      # truth / ladder ceiling (criteria 5, 7)
P6 = Q.npar(LMAX_T)
TO_SI = Q.C / Q.UAS / Q.YR      # microarcsec/yr -> m/s^2
M_GAL = Q.galactic_matrix()     # rows: Galactic x, y, z in ICRS
ZK = 2.974                      # Bonferroni, K = 17 (criteria 4)
K = 17
CHUNK = 120000
LOG = []


def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); LOG.append(s)


def proj(p, which=("gR", "gphi", "az")):
    """Projection rows (k, p): parameter vector -> Galactic glide components in units of 1e-10 m/s^2."""
    rows = []
    for w in which:
        r = np.zeros(p); k = {"gR": 0, "gphi": 1, "az": 2}[w]
        r[:3] = M_GAL[k] * TO_SI * 1e10
        rows.append(r)
    return np.array(rows)


# ---------------------------------------------------------------- loading
def load_table(rel):
    from astropy.table import Table
    path = os.path.join(QDIR, "data", f"{rel}_crf_pm.fits")
    t = Table.read(path)
    cols = {c.lower(): c for c in t.colnames}
    f = lambda n: np.ma.filled(np.ma.asarray(t[cols[n]]).astype(float), np.nan)
    d = {n: f(n) for n in ("ra", "dec", "pmra", "pmdec", "pmra_error", "pmdec_error", "pmra_pmdec_corr",
                           "phot_g_mean_mag")}
    d["source_id"] = np.asarray(t[cols["source_id"]]).astype(np.int64)
    ok = np.ones(len(t), bool)
    for n in ("pmra", "pmdec", "pmra_error", "pmdec_error", "pmra_pmdec_corr", "ra", "dec"):
        ok &= np.isfinite(d[n])
    d["finite"] = ok
    if "unreliable_astrometry" in cols:
        ua = np.ma.filled(np.ma.asarray(t[cols["unreliable_astrometry"]]), False).astype(str)
        d["unrel"] = np.isin(np.char.lower(ua), ["true", "1"])
    else:
        d["unrel"] = np.zeros(len(t), bool)
    d["sha"] = hashlib.sha256(open(path, "rb").read()).hexdigest()
    d["nrows"] = len(t)
    return d


def sub(d, m):
    return {k: (v[m] if isinstance(v, np.ndarray) and v.shape[:1] == (len(m),) else v) for k, v in d.items()}


class Sample:
    """Whitened data of a source set (same whitening as qac1_fit.Data, microarcsec/yr)."""

    def __init__(self, tag, ra_deg, dec_deg, pmra, pmdec, epa, epd, corr):
        self.tag = tag; self.N = len(ra_deg)
        self.ra_deg, self.dec_deg = ra_deg, dec_deg
        self.ra, self.dec = np.radians(ra_deg), np.radians(dec_deg)
        sa, sd = epa * 1e3, epd * 1e3
        self.sa, self.sd, self.corr = sa, sd, corr
        self.l11 = sa; self.l21 = corr * sd; self.l22 = sd * np.sqrt(1 - corr ** 2)
        self.mu = np.stack([pmra, pmdec], 1) * 1e3
        self.y = self.whiten(self.mu)
        self.u, self.ea, self.ed = Q.unit_vectors(self.ra, self.dec)
        self.B = None

    def whiten(self, v, idx=None):
        l11, l21, l22 = (self.l11, self.l21, self.l22) if idx is None else (self.l11[idx], self.l21[idx], self.l22[idx])
        w0 = v[:, 0] / l11
        return np.stack([w0, (v[:, 1] - l21 * w0) / l22], 1)

    def field(self, g_icrs, idx=None):
        """Proper-motion field (N, 2) of a glide vector (microarcsec/yr, ICRS)."""
        ea = self.ea if idx is None else self.ea[idx]; ed = self.ed if idx is None else self.ed[idx]
        return np.stack([ea @ g_icrs, ed @ g_icrs], 1)

    def basis(self, key):
        """Whitened l_max-6 basis (N, 2, 96) float32, cached as a memmap under _external_data/qac2_work/."""
        h = hashlib.sha256(np.ascontiguousarray(self.ra_deg).tobytes() + np.ascontiguousarray(self.l22).tobytes()).hexdigest()[:12]
        path = os.path.join(WORK, f"basis_{key}_{h}_l{LMAX_T}.f32")
        shape = (self.N, 2, P6)
        if not os.path.exists(path):
            tmp = path + ".tmp"
            mm = np.memmap(tmp, dtype=np.float32, mode="w+", shape=shape)
            for s in range(0, self.N, CHUNK):
                sl = slice(s, min(self.N, s + CHUNK))
                cols, _ = Q.basis_columns(self.ra[sl], self.dec[sl], LMAX_T)
                ii = np.arange(sl.start, sl.stop)
                for j, c in enumerate(cols):
                    mm[sl, :, j] = self.whiten(c, ii)
                del cols
            mm.flush(); del mm; os.replace(tmp, path)
        self.B = np.memmap(path, dtype=np.float32, mode="r", shape=shape)
        return self.B


# ---------------------------------------------------------------- chunked replica of qac1_fit.fit
def _chunks(idx):
    for s in range(0, len(idx), CHUNK):
        yield idx[s:s + CHUNK]


def normal(S, p, idx, y=None):
    y = S.y if y is None else y
    Nm = np.zeros((p, p)); b = np.zeros(p)
    for ii in _chunks(idx):
        A = np.asarray(S.B[ii, :, :p], dtype=np.float64).reshape(-1, p); yy = y[ii].reshape(-1)
        Nm += A.T @ A; b += A.T @ yy
    return Nm, b


def model(S, p, x, idx=None, y_out=True):
    idx = np.arange(S.N) if idx is None else idx
    out = np.empty((len(idx), 2))
    k = 0
    for ii in _chunks(idx):
        A = np.asarray(S.B[ii, :, :p], dtype=np.float64)
        out[k:k + len(ii)] = np.einsum("nkp,p->nk", A, x); k += len(ii)
    return out


def fit_replica(S, lmax, mask, y=None):
    """Same algorithm as qac1_fit.fit (4.1 x median clipping within the mask, iterate until the kept set repeats,
    chi^2/dof inflation), on the cached basis."""
    y = S.y if y is None else y
    p = Q.npar(lmax); base = mask.copy(); keep = base.copy(); prev = None
    bidx = np.nonzero(base)[0]
    for it in range(Q.MAXIT):
        Nm, b = normal(S, p, np.nonzero(keep)[0], y)
        x = np.linalg.solve(Nm, b)
        X = np.sqrt(((y[bidx] - model(S, p, x, bidx)) ** 2).sum(1))
        new = np.zeros(S.N, bool); new[bidx] = X <= Q.KAPPA_CLIP * np.median(X)
        if prev is not None and np.array_equal(new, keep):
            break
        prev = keep; keep = new
    idx = np.nonzero(keep)[0]
    Nm, b = normal(S, p, idx, y)
    x = np.linalg.solve(Nm, b)
    chi2 = float(((y[idx] - model(S, p, x, idx)) ** 2).sum())
    f = chi2 / (2 * len(idx) - p)
    cov = np.linalg.inv(Nm) * max(1.0, f)
    return dict(x=x, cov=cov, n_kept=int(keep.sum()), n_used_of=int(base.sum()), iters=it + 1, chi2_dof=f, keep=keep)


def weights(S, lmax, idx, which=("gR",)):
    """Linear estimator weights (N, 2, k) float32 (zero outside idx): value = sum_i w_i . y_i, in 1e-10 m/s^2."""
    p = Q.npar(lmax)
    Nm, _ = normal(S, p, idx)
    V = np.linalg.solve(Nm, proj(p, which).T)          # (p, k)
    W = np.zeros((S.N, 2, len(which)), np.float32)
    for ii in _chunks(idx):
        A = np.asarray(S.B[ii, :, :p], dtype=np.float64)
        W[ii] = np.einsum("nkp,pj->nkj", A, V)
    return W


def formal_sigma(S, lmax, idx, f_infl=1.0):
    p = Q.npar(lmax); Nm, _ = normal(S, p, idx); c = proj(p, ("gR",))[0]
    return float(np.sqrt(c @ np.linalg.solve(Nm, c) * f_infl))


# ---------------------------------------------------------------- mocks
def mock_values(Wrows, truth, res, nmock, seed, batch=16, inj=None):
    """Wrows (R, 2N) float32; truth / res (N, 2) whitened. Returns (R, nmock) of w . (truth + s res [+ inj])."""
    rng = np.random.default_rng(seed)
    N = truth.shape[0]
    t32 = truth.astype(np.float32); r32 = res.astype(np.float32)
    base_val = Wrows @ t32.reshape(-1)
    if inj is not None:
        base_val = base_val + Wrows @ inj.astype(np.float32).reshape(-1)
    out = np.empty((Wrows.shape[0], nmock))
    for s in range(0, nmock, batch):
        nb = min(batch, nmock - s)
        sg = rng.integers(0, 2, size=(N, nb), dtype=np.int8) * 2 - 1
        Y = (r32[:, :, None] * sg[:, None, :].astype(np.float32)).reshape(2 * N, nb)
        out[:, s:s + nb] = (Wrows @ Y) + base_val[:, None]
        del Y, sg
    return out


# ---------------------------------------------------------------- second path (criteria 11): cells + polynomial basis
def poly_basis(u):
    """Gradients (n, 3, k) of the l = 1 coordinates and the real harmonic polynomials of degree 2 and 3 (independent
    of qac1_fit's sph_harm basis)."""
    x, y, z = u[:, 0], u[:, 1], u[:, 2]; o = np.zeros_like(x)
    G1 = [(o + 1, o, o), (o, o + 1, o), (o, o, o + 1)]
    G2 = [(y, x, o), (o, z, y), (z, o, x), (2 * x, -2 * y, o), (-2 * x, -2 * y, 4 * z)]
    G3 = [(3 * x * x - 3 * y * y, -6 * x * y, o), (6 * x * y, 3 * x * x - 3 * y * y, o), (2 * x * z, -2 * y * z, x * x - y * y),
          (y * z, x * z, x * y), (4 * z * z - 3 * x * x - y * y, -2 * x * y, 8 * x * z),
          (-2 * x * y, 4 * z * z - x * x - 3 * y * y, 8 * y * z), (-6 * x * z, -6 * y * z, 6 * z * z - 3 * x * x - 3 * y * y)]
    grads = [np.stack(g, 1) for g in G1 + G2 + G3]
    cols = []
    for j, g in enumerate(grads):
        t = g - (g * u).sum(1)[:, None] * u
        cols.append(t)                                   # spheroidal (glide for j < 3)
    tor = [np.cross(u, cols[j]) for j in range(len(cols))]
    # order: glide (3), spin (3), S2..S3 (12), T2..T3 (12)
    return np.stack(cols[:3] + tor[:3] + cols[3:] + tor[3:], 2)


def cell_ids(S, nb=40, nl=96):
    from astropy.coordinates import SkyCoord
    import astropy.units as un
    g = SkyCoord(ra=S.ra_deg * un.deg, dec=S.dec_deg * un.deg).galactic
    sb = np.sin(g.b.rad); l = g.l.deg
    ib = np.clip(np.floor((sb + 1) / 2 * nb).astype(int), 0, nb - 1)
    il = np.clip(np.floor(l / 360 * nl).astype(int), 0, nl - 1)
    return ib * nl + il


def path2_weights(S, idx, cid):
    """Per-source whitened weights (N, 2) of the path-2 g_R estimator over the sources idx (1e-10 m/s^2)."""
    w = 2.0 / (S.sa[idx] ** 2 + S.sd[idx] ** 2)
    c = cid[idx]; uc, inv = np.unique(c, return_inverse=True); nc = len(uc)
    Wc = np.bincount(inv, w, nc)
    U = np.stack([np.bincount(inv, w * S.u[idx, k], nc) for k in range(3)], 1)
    U /= np.linalg.norm(U, axis=1)[:, None]
    ra_c = np.arctan2(U[:, 1], U[:, 0]); dec_c = np.arcsin(np.clip(U[:, 2], -1, 1))
    _, ea_c, ed_c = Q.unit_vectors(ra_c, dec_c)
    Bc = poly_basis(U)                                   # (nc, 3, 30)
    Ba = np.einsum("nk,nkp->np", ea_c, Bc); Bd = np.einsum("nk,nkp->np", ed_c, Bc)
    Bm = np.concatenate([Ba, Bd], 0)                     # (2nc, 30)
    wt = np.concatenate([Wc, Wc])                        # inverse variance of a cell-mean component ~ Wc
    Nm = Bm.T @ (Bm * wt[:, None])
    cR = np.zeros(Bm.shape[1]); cR[:3] = M_GAL[0] * TO_SI * 1e10
    Gv = (Bm * wt[:, None]) @ np.linalg.solve(Nm, cR)    # (2nc,): g_R = sum Gv * cellmean
    Ga, Gd = Gv[:nc][inv], Gv[nc:][inv]
    ea_i, ed_i = S.ea[idx], S.ed[idx]
    # cell mean projected: m_a = sum w (mu_a ea_i.ea_c + mu_d ed_i.ea_c) / Wc, similarly m_d with ed_c
    fa = w / Wc[inv]
    ca = fa * (Ga * (ea_i * ea_c[inv]).sum(1) + Gd * (ea_i * ed_c[inv]).sum(1))   # coefficient on mu_alpha*
    cd = fa * (Ga * (ed_i * ea_c[inv]).sum(1) + Gd * (ed_i * ed_c[inv]).sum(1))   # coefficient on mu_delta
    # mu = L y: mu_a = l11 y0, mu_d = l21 y0 + l22 y1
    W = np.zeros((S.N, 2), np.float32)
    W[idx, 0] = ca * S.l11[idx] + cd * S.l21[idx]
    W[idx, 1] = cd * S.l22[idx]
    raw = (ca, cd)
    return W, raw


def path2_value(S, idx, raw):
    ca, cd = raw
    return float((ca * S.mu[idx, 0]).sum() + (cd * S.mu[idx, 1]).sum())


# ---------------------------------------------------------------- the baseline and its splits
def galactic_b(ra_deg, dec_deg):
    from astropy.coordinates import SkyCoord
    import astropy.units as un
    return SkyCoord(ra=ra_deg * un.deg, dec=dec_deg * un.deg).galactic.b.deg


def ecliptic_beta(ra_deg, dec_deg):
    from astropy.coordinates import SkyCoord, BarycentricMeanEcliptic
    import astropy.units as un
    return SkyCoord(ra=ra_deg * un.deg, dec=dec_deg * un.deg).transform_to(BarycentricMeanEcliptic()).lat.deg


def split_parts(b, beta, G, epa, epd, in_dr3):
    """Returns ordered dict family -> list of (part name, mask) (criteria section 4; U handled separately)."""
    t1, t2 = np.quantile(G, [1 / 3, 2 / 3])
    e = np.sqrt(epa * epd)
    gb = np.floor(G * 10).astype(int)
    med = {k: np.median(e[gb == k]) for k in np.unique(gb)}
    q = e / np.array([med[k] for k in gb])
    q1, q2 = np.quantile(q, [1 / 3, 2 / 3])
    ab, abe = np.abs(b), np.abs(beta)
    fam = {
        "H": [("|b|<30", ab < 30), ("|b|>=30", ab >= 30)],
        "G1": [("|b|<20", ab < 20), ("20<=|b|<40", (ab >= 20) & (ab < 40)), ("|b|>=40", ab >= 40)],
        "G2": [("b>0", b > 0), ("b<0", b <= 0)],
        "E1": [("|beta|<25", abe < 25), ("25<=|beta|<50", (abe >= 25) & (abe < 50)), ("|beta|>=50", abe >= 50)],
        "E2": [("beta>0", beta > 0), ("beta<0", beta <= 0)],
        "M": [(f"G<{t1:.3f}", G < t1), (f"{t1:.3f}<=G<{t2:.3f}", (G >= t1) & (G < t2)), (f"G>={t2:.3f}", G >= t2)],
        "Q": [(f"q<{q1:.3f}", q < q1), (f"{q1:.3f}<=q<{q2:.3f}", (q >= q1) & (q < q2)), (f"q>={q2:.3f}", q >= q2)],
        "R": [("in DR3", in_dr3), ("new in DR4", ~in_dr3)],
    }
    return fam, dict(G_tertiles=[float(t1), float(t2)], q_tertiles=[float(q1), float(q2)])


def comparisons(fam):
    """List of (family, part, part mask, complement mask): 2-part families give 1, 3-part give 3 (16 + U = 17)."""
    out = []
    for f, parts in fam.items():
        if len(parts) == 2:
            out.append((f, parts[0][0], parts[0][1], parts[1][1]))
        else:
            for name, m in parts:
                out.append((f, name, m, ~m))
    return out


def power(sd, delta=0.5, z=ZK):
    from scipy.stats import norm
    return float(norm.cdf(delta / sd - z) + norm.cdf(-delta / sd - z))


def z_after(z):
    from scipy.stats import norm
    p = 2 * norm.sf(abs(z)); pk = min(1.0, K * p)
    return float(norm.isf(pk / 2)) if pk < 1 else 0.0


def clean(o):
    if isinstance(o, dict): return {str(k): clean(v) for k, v in o.items() if k != "keep"}
    if isinstance(o, (list, tuple)): return [clean(v) for v in o]
    if isinstance(o, (np.floating, np.integer)): return o.item()
    if isinstance(o, np.ndarray): return o.tolist()
    if isinstance(o, np.bool_): return bool(o)
    return o


def build_baseline():
    """Loads DR4 (and DR3 ids), the baseline Sample, flagged Sample, split masks, the truth fit and the mock universe.
    No subsample of data is fitted here."""
    d4 = load_table("dr4")
    base = d4["finite"] & ~d4["unrel"]; flag = d4["finite"] & d4["unrel"]
    d3 = load_table("dr3")
    P(f"dr4 rows {d4['nrows']} (sha256 {d4['sha'][:16]}): baseline {base.sum()}, flagged {flag.sum()}; "
      f"dr3 rows {d3['nrows']} (sha256 {d3['sha'][:16]}), finite {d3['finite'].sum()}")
    b4, f4 = sub(d4, base), sub(d4, flag)
    S = Sample("base", b4["ra"], b4["dec"], b4["pmra"], b4["pmdec"], b4["pmra_error"], b4["pmdec_error"], b4["pmra_pmdec_corr"])
    F = Sample("flag", f4["ra"], f4["dec"], f4["pmra"], f4["pmdec"], f4["pmra_error"], f4["pmdec_error"], f4["pmra_pmdec_corr"])
    S.G = b4["phot_g_mean_mag"]; S.source_id = b4["source_id"]; F.G = f4["phot_g_mean_mag"]
    S.b = galactic_b(S.ra_deg, S.dec_deg); S.beta = ecliptic_beta(S.ra_deg, S.dec_deg)
    F.b = galactic_b(F.ra_deg, F.dec_deg)
    in3 = np.isin(S.source_id, d3["source_id"][d3["finite"]])
    fam, meta = split_parts(S.b, S.beta, S.G, b4["pmra_error"], b4["pmdec_error"], in3)
    S.basis("base"); F.basis("flag")
    # truth: full baseline at l_max 6 (replica), and the mock universe about it
    tr = fit_replica(S, LMAX_T, np.ones(S.N, bool))
    truth = model(S, P6, tr["x"]); res = S.y - truth
    X = np.sqrt((res ** 2).sum(1)); uni = X <= Q.KAPPA_CLIP * np.median(X)
    truthF = model(F, P6, tr["x"]); resF = F.y - truthF
    XF = np.sqrt((resF ** 2).sum(1)); uniF = XF <= Q.KAPPA_CLIP * np.median(XF)
    P(f"truth (full baseline, l_max 6, replica): g_R {proj(P6)[0] @ tr['x']:.4f}e-10, kept {tr['n_kept']} of {S.N}; "
      f"mock universe {uni.sum()} of {S.N} (flagged {uniF.sum()} of {F.N})")
    return dict(d4=d4, d3=d3, S=S, F=F, fam=fam, meta=meta, in3=in3, tr=tr, truth=truth, res=res, uni=uni,
                truthF=truthF, resF=resF, uniF=uniF)


def build_weights(B):
    """Weight rows for every part / complement (l_max 3), the full sample at l_max 3..6, the H sides at l_max 3..6, the
    path-2 H sides; flagged U separately. Returns (names, Wrows (R, 2N)), (namesF, WF)."""
    S, uni, fam = B["S"], B["uni"], B["fam"]
    nrow = 2 * len(comparisons(fam)) + LMAX_T + 2 * LMAX_T + 2
    Wr = np.zeros((nrow, 2 * S.N), np.float32)
    names = []

    def add(name, W):
        Wr[len(names)] = W.reshape(-1); names.append(name)

    for f, name, m, mc in comparisons(fam):
        add(f"{f}::{name}::part", weights(S, 3, np.nonzero(m & uni)[0])[:, :, 0])
        add(f"{f}::{name}::comp", weights(S, 3, np.nonzero(mc & uni)[0])[:, :, 0])
    for lm in range(1, LMAX_T + 1):
        add(f"FULL::l{lm}", weights(S, lm, np.nonzero(uni)[0])[:, :, 0])
    for side, m in fam["H"]:
        for lm in range(1, LMAX_T + 1):
            add(f"Hside::{side}::l{lm}", weights(S, lm, np.nonzero(m & uni)[0])[:, :, 0])
    cid = cell_ids(S)
    raws = {}
    for side, m in fam["H"]:
        W2, raw = path2_weights(S, np.nonzero(m & uni)[0], cid)
        add(f"P2::{side}", W2); raws[side] = raw
    assert len(names) == nrow
    F, uniF = B["F"], B["uniF"]
    WF = weights(F, 3, np.nonzero(uniF)[0])[:, :, 0].reshape(1, -1).astype(np.float32)
    return names, Wr, WF, raws, cid


def build_pair(B, keep):
    """Paired release sample (criteria 8): baseline sources in `keep` whose source_id is in the DR3 file (finite);
    Delta mu = DR4 - DR3 at the DR4 position, whitened with the DR3 covariance. Returns the Sample and the DR3 / DR4
    arrays of the common sources."""
    S, d3 = B["S"], B["d3"]
    ids3 = d3["source_id"][d3["finite"]]
    assert len(np.unique(ids3)) == len(ids3), "duplicate DR3 source_id"
    order = np.argsort(ids3); ids3s = ids3[order]
    m = keep & B["in3"]
    idx4 = np.nonzero(m)[0]
    pos = np.searchsorted(ids3s, S.source_id[idx4]); assert np.all(ids3s[pos] == S.source_id[idx4])
    j3 = np.nonzero(d3["finite"])[0][order[pos]]
    g = lambda n: d3[n][j3]
    pm4 = S.mu[idx4] / 1e3
    PS = Sample("pair", S.ra_deg[idx4], S.dec_deg[idx4], pm4[:, 0] - g("pmra"), pm4[:, 1] - g("pmdec"),
                g("pmra_error"), g("pmdec_error"), g("pmra_pmdec_corr"))
    PS.G = S.G[idx4]
    c3 = dict(ra=g("ra"), dec=g("dec"), pmra=g("pmra"), pmdec=g("pmdec"), ea=g("pmra_error"), ed=g("pmdec_error"),
              corr=g("pmra_pmdec_corr"), G=g("phot_g_mean_mag"))
    c4 = dict(ea=S.sa[idx4] / 1e3, ed=S.sd[idx4] / 1e3, corr=S.corr[idx4], pmra=pm4[:, 0], pmdec=pm4[:, 1])
    return PS, idx4, c3, c4


def glide_inj(S, gal_vec_1e10, mask=None):
    """Whitened injection field of a glide given as a Galactic vector in 1e-10 m/s^2 (zero outside mask)."""
    g_icrs = M_GAL.T @ (np.asarray(gal_vec_1e10) / 1e10 / TO_SI)
    f = S.whiten(S.field(g_icrs))
    if mask is not None:
        f[~mask] = 0.0
    return f
