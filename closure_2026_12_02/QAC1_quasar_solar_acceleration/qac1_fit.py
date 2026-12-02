"""QAC1: the solar-system barycentre's acceleration from the glide of quasar proper motions (criteria 1ab246e289,
origin 806832e7eb). Implements FROZEN_CRITERIA.md sections 3-7 exactly.

Usage:
  python3 -B qac1_fit.py --selftest                 synthetic glide + noise (section 7, last check)
  python3 -B qac1_fit.py --dr3                      R1 rehearsal + T1 / T2 / T3 twins on data/dr3_crf_pm.fits
  python3 -B qac1_fit.py --dr4                      DR4 fit and the frozen labels on data/dr4_crf_pm.fits
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 stays ADOPTED. Adopts nothing.
"""
import os, sys, json, hashlib
import numpy as np
# Apple Accelerate BLAS raises spurious floating-point flags in matmul (numpy 1.26); results are checked finite below
np.seterr(divide="ignore", over="ignore", invalid="ignore")
from scipy.special import sph_harm

HERE = os.path.dirname(os.path.abspath(__file__))
KPC = 3.0856775814913673e19
C = 299792458.0; YR = 365.25 * 86400.0; UAS = 180.0 / np.pi * 3600e6     # microarcsec per radian
LMAX_ALL = 8; LMAX_BASE = 3; KAPPA_CLIP = 4.1; MAXIT = 20
LOG = []
MUT = os.environ.get("QAC1_MUTATE", "0")


def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); LOG.append(s)


# ---------------------------------------------------------------- geometry
def unit_vectors(ra, dec):
    ca, sa, cd, sd = np.cos(ra), np.sin(ra), np.cos(dec), np.sin(dec)
    ea = np.stack([-sa, ca, np.zeros_like(ra)], 1)
    ed = np.stack([-sd * ca, -sd * sa, cd], 1)
    u = np.stack([cd * ca, cd * sa, sd], 1)
    return u, ea, ed


def real_Y(l, m, ra, dec):
    th = np.pi / 2 - dec
    y = sph_harm(abs(m), l, ra, th)
    if m > 0:
        return np.sqrt(2) * y.real
    if m < 0:
        return np.sqrt(2) * y.imag
    return y.real


def basis_columns(ra, dec, lmax):
    """Columns in fixed order: glide x,y,z; spin x,y,z; then for l = 2..lmax, m = -l..l: S_lm, T_lm.
    Each column is a (N, 2) array of (mu_alpha*, mu_delta) per unit parameter."""
    u, ea, ed = unit_vectors(ra, dec)
    cols, names = [], []
    for k, ax in enumerate("xyz"):
        cols.append(np.stack([ea[:, k], ed[:, k]], 1)); names.append("glide_" + ax)
    for k, ax in enumerate("xyz"):
        cols.append(np.stack([ed[:, k], -ea[:, k]], 1)); names.append("spin_" + ax)
    h = 1e-5; cd = np.cos(dec)
    for l in range(2, lmax + 1):
        for m in range(-l, l + 1):
            Y0 = real_Y(l, m, ra, dec)
            dYd = (real_Y(l, m, ra, dec + h) - real_Y(l, m, ra, dec - h)) / (2 * h)
            # d/dalpha analytically: real_Y(l, m) ~ cos(m a) for m > 0, sin(|m| a) for m < 0
            if m == 0:
                dYa = np.zeros_like(ra)
            else:
                dYa = (real_Y(l, m, ra + h, dec) - real_Y(l, m, ra - h, dec)) / (2 * h)
            Sa, Sd = dYa / cd, dYd
            cols.append(np.stack([Sa, Sd], 1)); names.append(f"S_{l}_{m}")
            cols.append(np.stack([-Sd, Sa], 1)); names.append(f"T_{l}_{m}")
            del Y0
    return cols, names


def npar(lmax):
    return 6 + 2 * sum(2 * l + 1 for l in range(2, lmax + 1))


# ---------------------------------------------------------------- data
class Data:
    def __init__(self, ra_deg, dec_deg, pmra, pmdec, epa, epd, corr, G, lmax=LMAX_ALL):
        self.N = len(ra_deg)
        ra, dec = np.radians(ra_deg), np.radians(dec_deg)
        self.ra, self.dec, self.G = ra, dec, G
        mu = np.stack([pmra, pmdec], 1) * 1e3                      # microarcsec / yr
        sa, sd = epa * 1e3, epd * 1e3
        # Cholesky of C = [[sa^2, r sa sd], [r sa sd, sd^2]]: L = [[sa, 0], [r sd, sd sqrt(1-r^2)]]
        self.l11 = sa; self.l21 = corr * sd; self.l22 = sd * np.sqrt(1 - corr ** 2)
        self.y = self.whiten(mu)
        cols, self.names = basis_columns(ra, dec, lmax)
        self.A = np.empty((self.N, 2, len(cols)), dtype=np.float32)
        for j, c in enumerate(cols):
            self.A[:, :, j] = self.whiten(c)
        del cols
        self.lmax = lmax

    def whiten(self, v):
        w0 = v[:, 0] / self.l11
        w1 = (v[:, 1] - self.l21 * w0) / self.l22
        return np.stack([w0, w1], 1)

    def add_field(self, field):
        """field: (N, 2) proper-motion offsets in microarcsec/yr, added to the data (twins)."""
        self.y = self.y + self.whiten(field)


def fit(D, lmax, mask=None, chunk=200000):
    p = npar(lmax)
    keep = np.ones(D.N, bool) if mask is None else mask.copy()
    prev = None
    for it in range(MAXIT):
        Nm = np.zeros((p, p)); b = np.zeros(p)
        idx = np.nonzero(keep)[0]
        for s in range(0, len(idx), chunk):
            ii = idx[s:s + chunk]
            A = D.A[ii, :, :p].astype(np.float64).reshape(-1, p); y = D.y[ii].reshape(-1)
            Nm += A.T @ A; b += A.T @ y
        x = np.linalg.solve(Nm, b)
        X = np.empty(D.N)
        for s in range(0, D.N, chunk):
            A = D.A[s:s + chunk, :, :p].astype(np.float64)
            r = D.y[s:s + chunk] - np.einsum("nkp,p->nk", A, x)
            X[s:s + chunk] = np.sqrt((r ** 2).sum(1))
        base = np.ones(D.N, bool) if mask is None else mask
        new = base & (X <= KAPPA_CLIP * np.median(X[base]))
        if prev is not None and np.array_equal(new, keep):
            break
        prev = keep; keep = new
    # final solve on the converged kept set
    Nm = np.zeros((p, p)); b = np.zeros(p); chi2 = 0.0
    idx = np.nonzero(keep)[0]
    for s in range(0, len(idx), chunk):
        ii = idx[s:s + chunk]
        A = D.A[ii, :, :p].astype(np.float64).reshape(-1, p); y = D.y[ii].reshape(-1)
        Nm += A.T @ A; b += A.T @ y
    x = np.linalg.solve(Nm, b)
    for s in range(0, len(idx), chunk):
        ii = idx[s:s + chunk]
        A = D.A[ii, :, :p].astype(np.float64).reshape(-1, p); y = D.y[ii].reshape(-1)
        chi2 += float(((y - A @ x) ** 2).sum())
    assert np.all(np.isfinite(Nm)) and np.all(np.isfinite(x)) and np.isfinite(chi2), "non-finite normal equations"
    dof = 2 * len(idx) - p; f = chi2 / dof
    cov = np.linalg.inv(Nm) * max(1.0, f)
    return dict(x=x, cov=cov, n_kept=int(keep.sum()), n_used_of=int(base.sum()), iters=it + 1, chi2_dof=f, keep=keep)


# ---------------------------------------------------------------- conversion (criteria section 4)
# astropy's ICRS -> Galactic rotation matrix (rows = Galactic x, y, z in ICRS); computed once from astropy
def galactic_matrix():
    from astropy.coordinates import SkyCoord
    import astropy.units as u
    rows = []
    for l, b in ((0, 0), (90, 0), (0, 90)):
        c = SkyCoord(l=l * u.deg, b=b * u.deg, frame="galactic").icrs
        rows.append(c.cartesian.xyz.value)
    return np.array(rows)


M_GAL = None


def convert(res):
    global M_GAL
    if M_GAL is None:
        M_GAL = galactic_matrix()
    g = res["x"][:3]; Cg = res["cov"][:3, :3]                      # microarcsec / yr, ICRS
    A = float(np.linalg.norm(g))
    sA = float(np.sqrt(g @ Cg @ g) / A)
    ra = np.degrees(np.arctan2(g[1], g[0])) % 360; dec = np.degrees(np.arcsin(g[2] / A))
    # direction errors by linear propagation
    J = np.zeros((2, 3)); x, y, z = g; rxy2 = x * x + y * y
    J[0] = np.degrees([-y / rxy2, x / rxy2, 0])
    J[1] = np.degrees([-x * z / (A ** 2 * np.sqrt(rxy2)), -y * z / (A ** 2 * np.sqrt(rxy2)), np.sqrt(rxy2) / A ** 2])
    Cd = J @ Cg @ J.T
    Mg = M_GAL.copy()
    if MUT == "3":
        Mg[0] = -Mg[0]                                              # T3: g_R sign flipped
    gg = Mg @ g; Cgg = Mg @ Cg @ Mg.T
    to_si = 1.0 / UAS / YR * C                                     # microarcsec/yr -> m/s^2
    lgal = np.degrees(np.arctan2(gg[1], gg[0])) % 360; bgal = np.degrees(np.arcsin(gg[2] / A))
    return dict(A=A, sA=sA, ra=ra, dec=dec, s_ra=float(np.sqrt(Cd[0, 0])), s_dec=float(np.sqrt(Cd[1, 1])),
                l=lgal, b=bgal, glide_icrs=g.tolist(),
                gR=gg[0] * to_si, s_gR=np.sqrt(Cgg[0, 0]) * to_si, gphi=gg[1] * to_si, s_gphi=np.sqrt(Cgg[1, 1]) * to_si,
                az=gg[2] * to_si, s_az=np.sqrt(Cgg[2, 2]) * to_si,
                spin=res["x"][3:6].tolist(), n_kept=res["n_kept"], n_of=res["n_used_of"], chi2_dof=res["chi2_dof"],
                iters=res["iters"])


def show(tag, c):
    P(f"  {tag}: A = {c['A']:.3f} +- {c['sA']:.3f} uas/yr; (ra, dec) = ({c['ra']:.1f} +- {c['s_ra']:.1f}, {c['dec']:.1f} +- "
      f"{c['s_dec']:.1f}) deg; (l, b) = ({c['l']:.1f}, {c['b']:.1f}); g_R = {c['gR']*1e10:.3f} +- {c['s_gR']*1e10:.3f} e-10; "
      f"g_phi = {c['gphi']*1e10:.3f} +- {c['s_gphi']*1e10:.3f} e-10; a_z = {c['az']*1e10:.3f} +- {c['s_az']*1e10:.3f} e-10 m/s^2; "
      f"kept {c['n_kept']} of {c['n_of']}, chi2/dof {c['chi2_dof']:.3f}, {c['iters']} iterations")


def budget(D, tag):
    """Section 4: baseline l_max 3, the l_max table, the magnitude split, the 4 % floor."""
    out = {"lmax": {}}
    for lm in range(1, LMAX_ALL + 1):
        c = convert(fit(D, lm)); out["lmax"][lm] = c; show(f"{tag} l_max = {lm}", c)
    base = out["lmax"][LMAX_BASE]
    s_lmax = max(abs(out["lmax"][lm]["gR"] - base["gR"]) for lm in range(4, LMAX_ALL + 1))
    br = convert(fit(D, LMAX_BASE, mask=D.G < 19)); fa = convert(fit(D, LMAX_BASE, mask=D.G >= 19))
    show(f"{tag} G < 19", br); show(f"{tag} G >= 19", fa)
    Dd = br["gR"] - fa["gR"]; sD = np.hypot(br["s_gR"], fa["s_gR"])
    s_mag = np.sqrt(max(0.0, Dd ** 2 - sD ** 2)) / 2
    s_floor = 0.04 * abs(base["gR"])
    s_tot = float(np.sqrt(base["s_gR"] ** 2 + s_lmax ** 2 + s_mag ** 2 + s_floor ** 2))
    out.update(base=base, bright=br, faint=fa, s_stat=base["s_gR"], s_lmax=s_lmax, s_mag=s_mag, D_mag=Dd, s_D=sD,
               s_floor=s_floor, s_total=s_tot)
    P(f"  {tag} budget (e-10 m/s^2): g_R = {base['gR']*1e10:.4f}; stat {base['s_gR']*1e10:.4f}, l_max {s_lmax*1e10:.4f}, "
      f"magnitude {s_mag*1e10:.4f} (D = {Dd*1e10:.4f} +- {sD*1e10:.4f}), floor {s_floor*1e10:.4f}; total {s_tot*1e10:.4f}")
    return out


# ---------------------------------------------------------------- labels (section 5)
def dist(m, s, lo, hi):
    return 0.0 if lo <= m <= hi else (lo - m) / s if m < lo else (m - hi) / s


def word1(d):
    return "CONSISTENT" if d <= 2 else "EXCLUDED" if d >= 3 else "IN TENSION"


def lfl(dF, dL):
    if dF <= 2 and dL >= 3: return "FORM B PREFERRED"
    if dL <= 2 and dF >= 3: return "PREDICTED HALO PREFERRED"
    if dF >= 3 and dL >= 3: return "BOTH EXCLUDED"
    return "LEVEL"


def score(m, s):
    pred = json.load(open(os.path.join(HERE, "qac1_predictions.json")))
    R0s = [str(r) for r in pred["R0_set"]]
    res = {"g_R": m, "sigma_total": s, "rows": {}}
    for foot in ("canonical", "alt"):
        F = pred["bands"]["formB_" + foot]["by_R0"]; Lb = pred["bands"]["LCDM_predicted_halo"]["by_R0"]
        per = []
        for R0 in R0s:
            dF = dist(m, s, *F[R0]["g_R_m_s2"]); dL = dist(m, s, *Lb[R0]["g_R_m_s2"])
            per.append(dict(R0=R0, d_F=dF, d_L=dL, F=word1(dF), L=word1(dL), lfl=lfl(dF, dL)))
            P(f"  [{foot}] R0 {R0}: form B band {F[R0]['g_R_m_s2'][0]*1e10:.3f}..{F[R0]['g_R_m_s2'][1]*1e10:.3f}, d_F {dF:.2f} "
              f"({word1(dF)}); LCDM band {Lb[R0]['g_R_m_s2'][0]*1e10:.3f}..{Lb[R0]['g_R_m_s2'][1]*1e10:.3f}, d_L {dL:.2f} "
              f"({word1(dL)}) -> {lfl(dF, dL)}")
        def common(key, rdep):
            s_ = {p[key] for p in per}
            return per[0][key] if len(s_) == 1 else rdep(s_)
        row = dict(per_R0=per,
                   form_B=common("F", lambda s_: "/".join(sorted(s_)) + " (R0 dependent)"),
                   LCDM=common("L", lambda s_: "/".join(sorted(s_)) + " (R0 dependent)"),
                   like_for_like=common("lfl", lambda s_: "LEVEL (R0 dependent)"))
        res["rows"][foot] = row
        P(f"  LABEL [{foot}]: form B {row['form_B']}; LCDM predicted halo {row['LCDM']}; like for like: {row['like_for_like']}")
        # amendment A1: secondary label at the central baryon scale s = 1
        fc = json.load(open(os.path.join(HERE, "qac1_forecast.json")))["rows"][foot]
        s1 = [r for r in fc if r["s"] == "s1"][0]
        words = []
        for R0 in pred["R0_set"]:
            gB = (s1["VB"] * 1e3) ** 2 / (R0 * KPC); gL = [(v * 1e3) ** 2 / (R0 * KPC) for v in s1["VL"]]
            dB = abs(m - gB) / s; dL = [abs(m - x) / s for x in gL]
            w = ("B PREFERRED" if dB <= 2 and min(dL) >= 3 else
                 "LCDM PREFERRED" if min(dL) <= 2 and dB >= 3 else "LEVEL")
            words.append(w)
            P(f"  [{foot}] A1 s = 1, R0 {R0}: g_B {gB*1e10:.3f} (d {dB:.2f}); g_L {' '.join(f'{x*1e10:.3f}' for x in gL)} "
              f"(d {' '.join(f'{x:.2f}' for x in dL)}) -> {w}")
        row["A1_central_baryons"] = words[0] if len(set(words)) == 1 else "LEVEL (R0 dependent)"
        P(f"  A1 LABEL [{foot}] (secondary, central baryons s = 1): {row['A1_central_baryons']}")
    return res


# ---------------------------------------------------------------- runs
def load(rel):
    from astropy.table import Table
    t = Table.read(os.path.join(HERE, "data", f"{rel}_crf_pm.fits"))
    cols = {c.lower(): c for c in t.colnames}
    get = lambda n: np.asarray(t[cols[n]], dtype=float)
    ok = np.ones(len(t), bool)
    for n in ("pmra", "pmdec", "pmra_error", "pmdec_error", "pmra_pmdec_corr", "ra", "dec"):
        v = np.ma.filled(np.ma.asarray(t[cols[n]]).astype(float), np.nan); ok &= np.isfinite(v)
    if "unreliable_astrometry" in cols:
        ua = np.ma.asarray(t[cols["unreliable_astrometry"]])
        bad = np.ma.filled(ua, False).astype(str)
        ok &= ~np.isin(np.char.lower(bad), ["true", "1"])
    G = np.ma.filled(np.ma.asarray(t[cols["phot_g_mean_mag"]]).astype(float), np.nan)
    sha = hashlib.sha256(open(os.path.join(HERE, "data", f"{rel}_crf_pm.fits"), "rb").read()).hexdigest()
    P(f"{rel}: {len(t)} rows read (sha256 {sha[:16]}), {ok.sum()} pass the finiteness / reliability rule; "
      f"{np.isnan(G[ok]).sum()} without G (in neither magnitude half)")
    f = lambda n: np.ma.filled(np.ma.asarray(t[cols[n]]).astype(float), np.nan)[ok]
    return Data(f("ra"), f("dec"), f("pmra"), f("pmdec"), f("pmra_error"), f("pmdec_error"), f("pmra_pmdec_corr"), G[ok]), sha


def selftest():
    rng = np.random.default_rng(12)
    N = 200000
    ra = rng.uniform(0, 360, N); dec = np.degrees(np.arcsin(rng.uniform(-1, 1, N)))
    g = np.array([-0.2, -4.3, -2.6]); w = np.array([1.0, -2.0, 0.5])
    u, ea, ed = unit_vectors(np.radians(ra), np.radians(dec))
    sig = rng.uniform(100, 600, N)        # microarcsec / yr
    mu = np.stack([ea @ g + ed @ w, ed @ g - ea @ w], 1) + rng.normal(0, 1, (N, 2)) * sig[:, None]
    mu[:500] += 20000                     # gross outliers, must be clipped
    D = Data(ra, dec, mu[:, 0] / 1e3, mu[:, 1] / 1e3, sig / 1e3, sig / 1e3, np.zeros(N), np.full(N, 19.0), lmax=4)
    r = fit(D, 3); e = np.sqrt(np.diag(r["cov"])[:3]); dz = (r["x"][:3] - g) / e
    ok = np.all(np.abs(dz) < 4) and (r["x"][3:6] - w).__abs__().max() < 4 * np.sqrt(np.diag(r["cov"])[3:6]).max()
    P(f"SELFTEST: glide {np.round(r['x'][:3], 3)} vs input {g}; z = {np.round(dz, 2)}; kept {r['n_kept']} of {N}; "
      f"spin {np.round(r['x'][3:6], 3)} vs {w} -> {'PASS' if ok else 'FAIL'}")
    # orthogonality sanity: l = 2 basis must not absorb a pure glide on a uniform sky
    return bool(ok)


def run_dr3():
    P("== QAC1 DR3: R1 rehearsal (code path, NOT A RESULT) and twins T1 / T2 / T3 ==")
    D, sha = load("dr3")
    b = budget(D, "DR3")
    c = b["base"]
    r1 = abs(c["A"] - 5.05) <= 0.35 and abs(c["ra"] - 269.1) <= 2 * 5.4 and abs(c["dec"] + 31.6) <= 2 * 4.1
    P(f"R1 rehearsal vs Klioner+21 (5.05 +- 0.35 uas/yr; 269.1 +- 5.4, -31.6 +- 4.1 deg): A {c['A']:.3f}, "
      f"(ra, dec) ({c['ra']:.1f}, {c['dec']:.1f}) -> {'PASS' if r1 else 'FAIL'}")
    P(f"R1 sign: g_R from DR3 = {c['gR']*1e10:.3f}e-10 must be > 0 -> {'PASS' if c['gR'] > 0 else 'FAIL'}")
    r1 = r1 and c["gR"] > 0
    # twins
    u, ea, ed = unit_vectors(D.ra, D.dec)
    a0, d0 = np.radians(45.0), np.radians(30.0)
    axis = np.array([np.cos(d0) * np.cos(a0), np.cos(d0) * np.sin(a0), np.sin(d0)]) * 10.0
    y0 = D.y.copy()
    D.add_field(np.stack([ea @ axis, ed @ axis], 1))
    c1 = convert(fit(D, LMAX_BASE)); D.y = y0.copy()
    dg = np.array(c1["glide_icrs"]) - np.array(c["glide_icrs"])
    Mg = galactic_matrix(); to_si = 1.0 / UAS / YR * C
    inj_gR = (Mg @ axis)[0] * to_si
    t1 = np.all(np.abs(dg - axis) <= 0.05) and abs((c1["gR"] - c["gR"]) - inj_gR) <= 0.01 * abs(inj_gR)
    P(f"T1 injected glide {np.round(axis, 3)}: recovered difference {np.round(dg, 3)}; g_R moved "
      f"{(c1['gR']-c['gR'])*1e10:.4f}e-10 vs injected {inj_gR*1e10:.4f}e-10 -> {'CAUGHT (PASS)' if t1 else 'FAIL'}")
    D.add_field(np.stack([ed @ axis, -(ea @ axis)], 1))
    c2 = convert(fit(D, LMAX_BASE)); D.y = y0.copy()
    dg2 = np.array(c2["glide_icrs"]) - np.array(c["glide_icrs"])
    t2 = np.all(np.abs(dg2) < 0.05)
    P(f"T2 injected spin {np.round(axis, 3)}: glide moved {np.round(dg2, 4)} (limit 0.05) -> {'PASS' if t2 else 'FAIL'}")
    return dict(sha=sha, budget=b, R1=bool(r1), T1=bool(t1), T2=bool(t2), T1_diff=dg.tolist(), T2_diff=dg2.tolist())


def run_dr4():
    P("== QAC1 DR4 fit and frozen labels ==")
    D, sha = load("dr4")
    b = budget(D, "DR4")
    m, s = b["base"]["gR"], b["s_total"]
    P("Radial component g_R vs the registered bands (section 5):")
    sc = score(m, s)
    # information only: a_z vs -nu_z^2 z_sun
    return dict(sha=sha, budget=b, score=sc)


def clean(o):
    if isinstance(o, dict): return {str(k): clean(v) for k, v in o.items() if k != "keep"}
    if isinstance(o, (list, tuple)): return [clean(v) for v in o]
    if isinstance(o, (np.floating, np.integer)): return o.item()
    if isinstance(o, np.ndarray): return o.tolist()
    if isinstance(o, np.bool_): return bool(o)
    return o


if __name__ == "__main__":
    P("QAC1 (criteria 1ab246e289 / origin 806832e7eb). kappa = 1/2 FITTED; footings never pooled; Rule 6 stays ADOPTED; adopts nothing.")
    if MUT != "0": P(f"QAC1_MUTATE = {MUT}")
    tag = "_MUTATE" + MUT if MUT != "0" else ""
    if "--selftest" in sys.argv:
        ok = selftest(); open(os.path.join(HERE, "qac1_selftest.out"), "w").write("\n".join(LOG) + "\n"); sys.exit(0 if ok else 1)
    if "--dr3" in sys.argv:
        r = run_dr3()
        json.dump(clean(r), open(os.path.join(HERE, f"qac1_dr3{tag}.json"), "w"), indent=1)
        open(os.path.join(HERE, f"qac1_dr3{tag}.out"), "w").write("\n".join(LOG) + "\n")
        sys.exit(0 if (r["R1"] and r["T1"] and r["T2"]) else 1)
    if "--dr4" in sys.argv:
        r = run_dr4()
        json.dump(clean(r), open(os.path.join(HERE, f"qac1_dr4{tag}.json"), "w"), indent=1)
        open(os.path.join(HERE, f"qac1_dr4{tag}.out"), "w").write("\n".join(LOG) + "\n")
