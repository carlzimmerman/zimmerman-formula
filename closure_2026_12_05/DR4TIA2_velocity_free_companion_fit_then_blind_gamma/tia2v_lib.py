"""DR4TIA2 velocity-free library (stages 1 and 2). numpy / scipy / astropy and DR4RW1's numpy-only rw1_model only.

POST HOC, information only. The registered Gaia DR4 wide-binary label stays UNDECIDED on both footings (canonical 1.1375,
alt 1.1575, 7,416 pairs) whatever this lane reads. kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay
ADOPTED. Adopts nothing.

Nothing in this file forms, reads or imports a pair's relative motion or any statistic built on it (tia2v_audit.py checks
it). Per-star quantities only: position, parallax, G, BP-RP, RUWE, ipd_frac_multi_peak, NSS table membership, and a star's
own DR3-to-DR4 motion-change significance S (DR4PMA1's per-star column, read as S, kscale and the DR3 covariance terms).

The candidate set is rebuilt here from the extract's per-star columns and the pair indices a, b of the SF1 stage F (the
pair index arrays only): cuts 1-6 of the frozen flow (|b|, G, distance, parallax S/N, parallax consistency, separation),
all of which use positions, parallaxes and G only, plus the mass range.
"""
import sys
sys.dont_write_bytecode = True
import hashlib, json, os, signal, time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
WORK = os.path.join(HERE, "work")
RW1 = os.path.join(ROOT, "closure_2026_12_05", "DR4RW1_ruwe_model_recalibrated_on_dr4")
sys.path.insert(0, RW1)
import rw1_model as RW  # noqa: E402  (velocity-free by its own audit; numpy only)
sys.path.pop(0)

EXT = os.path.join(ROOT, "real_research/data/widebinaries/dr4_extract")
SF1 = os.path.join(ROOT, "real_research/data/widebinaries/dr4_extract_bulk/sf1/dr4_run/real_research/data/widebinaries/dr4_extract")
PMA1 = os.path.join(ROOT, "real_research/data/widebinaries/dr4_extract_bulk/pma1/pma1_stars.npz")
NSSDIR = os.path.join(EXT, "nss_ids")
G5IDS = os.path.join(ROOT, "dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/G5_superset_ids.npz")
CS1 = os.path.join(ROOT, "closure_2026_12_03/DR4CS1_shell_250_500pc")
CALIB = os.path.join(CS1, "cs1_h4_calib.json")
TAB250 = os.path.join(CS1, "cs1_field_250pc_tables.npz")
HDR = ("POST HOC, information only. The registered Gaia DR4 wide-binary label stays UNDECIDED on both footings "
       "(canonical 1.1375, alt 1.1575) whatever this lane reads. kappa = 1/2 and 5.41 FITTED. Footings never pooled. "
       "Rule 6 and P9 stay ADOPTED. Adopts nothing.")

# ---------------------------------------------------------------- frozen constants (FROZEN_CRITERIA.md)
G_BINS = [(-99.0, 12.5), (12.5, 14.5), (14.5, 17.0)]
THR = (1.15, 1.4, 2.5)
THETA_MIN_RUWE = 10.0              # arcsec: RUWE-distribution observables use stars whose partner is >= 10 arcsec away
S_THR = (3.0, 5.0)
RIDGE_THR = (0.35, 0.75)
P_MISS_LISTED_RW1 = 0.68           # DR4RW1 section 1 (information); the model uses the half's own measured share (base_inputs)
F_SYS = 0.10                       # relative model floor in the distance and the stage-2 tolerance
COND_ITERS = 25
ASTRO_TYPES = ("Orbital", "OrbitalAlternative", "AstroSpectroSB1", "OrbitalPoorlyConstrained", "OrbitalTargetedSearch",
               "OrbitalTargetedSearchValidated", "JerkColour", "OrbitalAlternativeAcceleration", "OrbitalAlternativeJerk",
               "OrbitalAlternativeMultiple", "Acceleration7", "Acceleration9")
ASTRO_TABLES = ("nss_two_body_orbit", "nss_two_body_orbit_supp", "nss_acceleration_astro", "nss_acceleration_astro_supp",
                "nss_multiple_orbits", "nss_multiple_orbits_supp")
# the record's companion population conventions (DR4TR1 section 1, re-typed here; numbers unchanged)
Q_LO, P_CIRC_D, STAB = 0.1, 12.0, 1.0 / 3.0
T4_YR, T3_YR, NT = 66.0 / 12.0, 34.0 / 12.0, 70
RHO_RES, RHO_IPD, DG_IPD, G_TRIPLE = 1.2, 0.15, 4.0, 20.0
M_MLR_LO, MLR_SLOPE, M_DARK = 0.232, 4.8, 0.075
CR_EDGES = np.array([0.0, 6.0, 8.0, 10.0, 12.0, 14.0, 16.0, 99.0])
PARAMS = ("sf", "muP", "sdP", "gq", "lgain", "lDN", "eps_ipd")          # lDN and eps_ipd: DEPARTURES.md D1
BOUNDS = {"sf": (0.0, 3.0), "muP": (2.5, 7.5), "sdP": (0.8, 3.2), "gq": (-1.0, 2.0), "lgain": (-0.5, 0.5), "lDN": (-1.0, 1.5),
          "eps_ipd": (0.0, 1.0)}

_STOP = [False]


def _term(signum, frame):
    _STOP[0] = True


signal.signal(signal.SIGTERM, _term)


def stopping():
    return _STOP[0]


def jdump(o, path):
    tmp = path + ".tmp"
    with open(tmp, "w") as fh:
        json.dump(o, fh, indent=1, default=lambda x: x.tolist() if hasattr(x, "tolist") else float(x))
    os.replace(tmp, path)


def machine_ok(min_free_pct=30, min_disk_gb=157.0):
    """memory_pressure free %, free disk (decimal GB). Swap is read by the caller across two reads."""
    import subprocess
    try:
        out = subprocess.run(["memory_pressure"], capture_output=True, text=True, timeout=30).stdout.strip().splitlines()[-1]
        pct = float(out.split(":")[-1].strip().rstrip("%"))
    except Exception:
        pct = 100.0
    st = os.statvfs(ROOT)
    disk = st.f_bavail * st.f_frsize / 1e9
    return pct >= min_free_pct and disk >= min_disk_gb, pct, disk


def swap_used_mb():
    import subprocess
    s = subprocess.run(["sysctl", "-n", "vm.swapusage"], capture_output=True, text=True).stdout
    return float(s.split("used =")[1].split("M")[0])


def wait_for_machine(log=print):
    """stop cleanly while the machine is short; resume when it is not (swap must not rise across two reads)."""
    while True:
        ok, pct, disk = machine_ok()
        s1 = swap_used_mb(); time.sleep(5); s2 = swap_used_mb()
        if ok and s2 <= s1 + 50:
            return pct, disk, s2
        log(f"  [machine] waiting: memory free {pct:.0f} %, disk {disk:.1f} GB, swap {s1:.0f} -> {s2:.0f} MB")
        time.sleep(120)


def maxrss_gb():
    import resource
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e9


# ---------------------------------------------------------------- mass-luminosity (Banik+2024 eq. 6 cubic, as the record)
_xg = np.linspace(-1.46, 0.99, 4000)
_MGg = 4.887 - 5.693 * _xg + 0.4164 * _xg ** 2 + 0.9611 * _xg ** 3
_o = np.argsort(_MGg)
_MGs, _xs = _MGg[_o], _xg[_o]


def MG_of_mass(m):
    return np.interp(np.log(m), _xg, _MGg)


def mass_of_MG(MG):
    return np.exp(np.interp(np.clip(MG, 0.6, 11.1), _MGs, _xs))


def mg_of_mass_ext(m):
    m = np.asarray(m, float)
    out = MG_of_mass(np.maximum(m, M_MLR_LO))
    low = m < M_MLR_LO
    out = np.where(low, MG_of_mass(M_MLR_LO) + MLR_SLOPE * np.log(M_MLR_LO / np.maximum(m, 1e-6)), out)
    return np.where(m < M_DARK, np.inf, out)


# ---------------------------------------------------------------- the record's detector gain (H4 calibration, read as numbers)
_DET = {}


def det():
    if not _DET:
        cal = json.load(open(CALIB))
        z = np.load(TAB250)
        _DET.update(c_R=np.asarray(cal["c_R"], float), D_N=float(cal["D_N"]), D_N_any=float(cal["D_N_any_table"]),
                    spm4=np.asarray(z["dr4_spm_med"], float))
    return _DET


def sig_eff(Gm):
    D = det()
    c = D["c_R"][np.clip(np.searchsorted(CR_EDGES, Gm, "right") - 1, 0, len(CR_EDGES) - 2)]
    g = np.clip(np.floor((Gm - 2.0) / 0.5).astype(int), 0, len(D["spm4"]) - 1)
    return c * D["spm4"][g] * T4_YR


# ---------------------------------------------------------------- geometry helpers
def ang_sep_arcsec(ra1, de1, ra2, de2):
    r1, d1, r2, d2 = (np.radians(x) for x in (ra1, de1, ra2, de2))
    s = np.sin((d2 - d1) / 2) ** 2 + np.cos(d1) * np.cos(d2) * np.sin((r2 - r1) / 2) ** 2
    return np.degrees(2 * np.arcsin(np.sqrt(np.clip(s, 0, 1)))) * 3600.0


def ecl_beta(ra, dec):
    eps = np.radians(23.4392911)
    r, d = np.radians(ra), np.radians(dec)
    return np.degrees(np.arcsin(np.sin(d) * np.cos(eps) - np.cos(d) * np.sin(eps) * np.sin(r)))


def half_of(sid1, sid2):
    """0 = fit half, 1 = held-out half: sha256 of the decimal text of the smaller source id, last hex digit parity."""
    lo = np.minimum(sid1, sid2)
    return np.array([int(hashlib.sha256(str(int(x)).encode()).hexdigest()[-1], 16) % 2 for x in lo], int)


# ---------------------------------------------------------------- the real candidates (cuts 1-6 + mass range), per star
def nss_membership(ids):
    from astropy.io import fits
    astro = np.zeros(len(ids), bool); anyt = np.zeros(len(ids), bool); spec = np.zeros(len(ids), bool)
    resolved = np.zeros(len(ids), bool)
    for fn in sorted(os.listdir(NSSDIR)):
        if not fn.endswith("_ids.fits"):
            continue
        tab = fn[:-len("_ids.fits")]
        d = fits.open(os.path.join(NSSDIR, fn))[1].data
        if len(d) == 0:
            continue
        sid = np.asarray(d["source_id"], np.int64)
        st = np.array([str(x).strip() for x in d["solution_type"]]) if "solution_type" in d.names else np.array([""] * len(d))
        if tab in ("nss_masses", "nss_multiplicity", "optical_pair"):   # A17 diagnostic tables: not counted as listings
            continue
        hit = np.isin(ids, sid)
        anyt |= hit
        if tab in ASTRO_TABLES:
            ok = np.isin(st, ASTRO_TYPES)
            astro |= np.isin(ids, sid[ok])
            spec |= np.isin(ids, sid[~ok])
        elif tab.startswith("nss_resolved_pair") or tab == "resolved_pair_orbit":
            resolved |= hit
        else:
            spec |= hit
    return dict(astro=astro, any=anyt, spec=spec, resolved_tab=resolved)


def build_real(cache=True):
    path = os.path.join(WORK, "real_stars.npz")
    if cache and os.path.exists(path):
        z = np.load(path)
        return {k: z[k] for k in z.files}
    A = np.load(os.path.join(EXT, "stage_A.npz"))
    cols = ("source_id", "ra", "dec", "parallax", "parallax_error", "phot_g_mean_mag", "bp_rp", "ruwe", "ipd_frac_multi_peak", "b")
    S = {c: np.asarray(A[c]) for c in cols}
    del A
    F = np.load(os.path.join(SF1, "stage_F.npz"))
    a, b = np.asarray(F["a"]), np.asarray(F["b"])
    del F
    p1, p2 = S["parallax"][a], S["parallax"][b]
    d1, d2 = 1000 / p1, 1000 / p2
    dist = 0.5 * (d1 + d2)
    sd = np.hypot(1000 * S["parallax_error"][a] / p1 ** 2, 1000 * S["parallax_error"][b] / p2 ** 2)
    th = ang_sep_arcsec(S["ra"][a], S["dec"][a], S["ra"][b], S["dec"][b])
    sep_au = 1000 / p1 * th
    g1, g2 = S["phot_g_mean_mag"][a].astype(float), S["phot_g_mean_mag"][b].astype(float)
    flow = []
    keep = np.ones(len(a), bool)
    for name, m in (("|b|>15", np.abs(S["b"][a]) > 15), ("G<17 both", (g1 < 17) & (g2 < 17)), ("d<250", dist < 250),
                    ("plx S/N>=40 both", (p1 / S["parallax_error"][a] >= 40) & (p2 / S["parallax_error"][b] >= 40)),
                    ("plx consistency", np.abs(d1 - d2) < np.minimum(4 * sd, 8)), ("2<s<30 kAU", (sep_au > 2000) & (sep_au < 30000))):
        keep &= m
        flow.append([name, int(keep.sum())])
    MG1, MG2 = g1 - 5 * np.log10(dist / 10), g2 - 5 * np.log10(dist / 10)
    M1, M2 = mass_of_MG(MG1), mass_of_MG(MG2)
    Mt = M1 + M2
    k6 = np.flatnonzero(keep)
    km = k6[(Mt[k6] > 0.464) & (Mt[k6] < 4.31)]
    n = len(km)
    ia, ib = a[km], b[km]
    st = {}
    for t, ii, jj, MM, gg, gp in (("1", ia, ib, M1[km], g1[km], g2[km]), ("2", ib, ia, M2[km], g2[km], g1[km])):
        st["sid" + t] = S["source_id"][ii]
        st["G" + t] = gg
        st["dGp" + t] = gp - gg
        st["col" + t] = S["bp_rp"][ii].astype(float)
        st["ruwe" + t] = S["ruwe"][ii].astype(float)
        st["ipd" + t] = S["ipd_frac_multi_peak"][ii].astype(float)
        st["plx" + t] = S["parallax"][ii].astype(float)
        st["eplx" + t] = S["parallax_error"][ii].astype(float)
        st["beta" + t] = ecl_beta(S["ra"][ii], S["dec"][ii])
        st["M" + t] = MM
        st["MGown" + t] = gg - 5 * np.log10(100.0 / S["parallax"][ii])
    st["d"] = dist[km]; st["s_au"] = sep_au[km]; st["theta"] = th[km]
    st["half"] = half_of(st["sid1"], st["sid2"])
    # NSS membership (queried ids: G5 superset)
    q = np.load(G5IDS)["source_id"]
    ids = np.r_[st["sid1"], st["sid2"]]
    mem = nss_membership(ids)
    cov = np.isin(ids, q)
    for k, v in mem.items():
        st[k + "1"], st[k + "2"] = v[:n], v[n:]
    st["cov1"], st["cov2"] = cov[:n], cov[n:]
    # DR4PMA1 per-star motion-change significance S, kscale and DR3 covariance terms
    Z = np.load(PMA1)
    zs = Z["source_id"]; o = np.argsort(zs)
    j = np.clip(np.searchsorted(zs[o], ids), 0, len(zs) - 1)
    jj = o[j]; hit = zs[jj] == ids
    Sv = np.where(hit, np.asarray(Z["S"])[jj], np.nan)
    kv = np.where(hit, np.asarray(Z["kscale"])[jj], np.nan)
    c3 = np.asarray(Z["cov3"])
    sa = np.where(hit, c3[0][jj], np.nan); sdd = np.where(hit, c3[1][jj], np.nan); rr = np.where(hit, np.nan_to_num(c3[2][jj]), np.nan)
    del Z, c3
    for nm, v in (("S", Sv), ("ks", kv), ("sa", sa), ("sd", sdd), ("rr", rr)):
        st[nm + "1"], st[nm + "2"] = v[:n], v[n:]
    st["flow"] = np.array([f[1] for f in flow])
    st["flow_names"] = np.array([f[0] for f in flow])
    st["n_mass"] = np.array(n)
    os.makedirs(WORK, exist_ok=True)
    tmp = path + ".tmp.npz"
    np.savez(tmp, **st)
    os.replace(tmp, path)
    return st


# ---------------------------------------------------------------- per-star view and the ridge
def stars(st, half=None):
    """concatenate star 1 and star 2 of the pairs of one half (None = all); star j's partner is j +- n."""
    m = np.ones(len(st["d"]), bool) if half is None else (st["half"] == half)
    out = {}
    for k in ("sid", "G", "dGp", "col", "ruwe", "ipd", "plx", "eplx", "beta", "M", "MGown", "astro", "any", "spec", "resolved_tab",
              "cov", "S", "ks", "sa", "sd", "rr"):
        out[k] = np.r_[st[k + "1"][m], st[k + "2"][m]]
    for k in ("d", "s_au", "theta"):
        out[k] = np.r_[st[k][m], st[k][m]]
    out["n"] = int(m.sum())
    return out


RIDGE_C = np.arange(0.5, 3.61, 0.1)


def hsm(x):
    x = np.sort(x)
    while len(x) > 3:
        h = (len(x) + 1) // 2
        w = x[h - 1:] - x[:len(x) - h + 1]
        i = int(np.argmin(w))
        x = x[i:i + h]
    return float(np.mean(x))


def ridge_fit(col, MG):
    """the single-star ridge of the candidate components: half-sample mode of M_G per 0.1 mag of BP-RP, and the faint-side
    width (stars fainter than the ridge are rarely lifted by a companion). Smoothed by a running median of three bins."""
    cen = np.full(len(RIDGE_C) - 1, np.nan); wid = np.full(len(RIDGE_C) - 1, np.nan)
    for i in range(len(RIDGE_C) - 1):
        m = (col >= RIDGE_C[i]) & (col < RIDGE_C[i + 1]) & np.isfinite(MG)
        if m.sum() < 30:
            continue
        c = hsm(MG[m])
        dlt = c - MG[m]
        f = dlt[dlt < 0]
        cen[i] = c
        wid[i] = np.sqrt(np.median(f ** 2) / 0.4549) if len(f) > 10 else np.nan
    def sm(v):
        out = v.copy()
        for i in range(len(v)):
            w = v[max(0, i - 1):i + 2]
            w = w[np.isfinite(w)]
            if len(w):
                out[i] = np.median(w)
        return out
    return sm(cen), sm(wid)


def ridge_delta(col, MG, R):
    cen, wid = R
    i = np.floor(np.nan_to_num(col, nan=-9.0) - RIDGE_C[0]) / 0.1
    i = np.floor((np.nan_to_num(col, nan=-9.0) - RIDGE_C[0]) / 0.1).astype(int)
    ok = np.isfinite(col) & (i >= 0) & (i < len(cen))
    ic = np.clip(i, 0, len(cen) - 1)
    c = np.where(ok, cen[ic], np.nan); w = np.where(ok, wid[ic], np.nan)
    return c - MG, w


# ---------------------------------------------------------------- the observables (the same function for real and mock)
OBS_NAMES = ([f"miss_G{i}" for i in range(3)] + [f"t{t}_G{i}" for t in THR for i in range(3)] + [f"ipd2_G{i}" for i in range(3)]
             + [f"astro_G{i}" for i in range(3)] + ["S3", "S5", "R35", "R75"])
FLOW_NAMES = ["pair_miss", "pair_ruwe14_finite", "pair_ipd2_after_ruwe", "pair_astro_after_ipd"]


def observables(X, ruwe, ipd, astro, S, delta):
    """X: star view (stars()); ruwe (NaN = missing), ipd value, astro-listed flag, S (NaN = no DR4PMA1 entry), ridge delta
    (NaN = outside the ridge's colour range). Returns (values, counts) per OBS_NAMES and the pair-level flow numbers."""
    G = X["G"]; n = X["n"]
    v, c = [], []
    gb = [(G >= lo) & (G < hi) for lo, hi in G_BINS]
    fin = np.isfinite(ruwe)
    for g in gb:
        v.append(np.mean(~fin[g])); c.append(int(g.sum()))
    far = X["theta"] >= THETA_MIN_RUWE
    for t in THR:
        for g in gb:
            m = g & fin & far
            v.append(np.mean(ruwe[m] >= t)); c.append(int(m.sum()))
    for g in gb:
        m = g & fin & (ruwe < 1.4)
        v.append(np.mean(ipd[m] > 2)); c.append(int(m.sum()))
    for g in gb:
        m = g & X["cov"]
        v.append(np.mean(astro[m])); c.append(int(m.sum()))
    ms = np.isfinite(S)
    for t in S_THR:
        v.append(np.mean(S[ms] > t)); c.append(int(ms.sum()))
    md = np.isfinite(delta)
    for t in RIDGE_THR:
        v.append(np.mean(delta[md] >= t)); c.append(int(md.sum()))
    # pair-level flow (cut 7 split into missing / finite, cut 8, then astrometric listing): stage-2 check only
    f1, f2 = fin[:n], fin[n:]
    r1, r2 = np.where(f1, ruwe[:n], 0), np.where(f2, ruwe[n:], 0)
    both = f1 & f2
    pr = both & (r1 < 1.4) & (r2 < 1.4)
    pi = pr & (ipd[:n] <= 2) & (ipd[n:] <= 2)
    cv = X["cov"][:n] & X["cov"][n:]
    fl = [np.mean(~both), np.mean(((r1 >= 1.4) | (r2 >= 1.4))[both]), np.mean(((ipd[:n] > 2) | (ipd[n:] > 2))[pr]),
          np.mean((astro[:n] | astro[n:])[pi & cv])]
    fc = [n, int(both.sum()), int(pr.sum()), int((pi & cv).sum())]
    return np.array(v), np.array(c), np.array(fl), np.array(fc)


def real_observables(st, half, R=None):
    X = stars(st, half)
    if R is None:
        R = ridge_fit(X["col"], X["MGown"])
    delta, _ = ridge_delta(X["col"], X["MGown"], R)
    return observables(X, X["ruwe"], X["ipd"], X["astro"], X["S"], delta), X, R


# ---------------------------------------------------------------- the companion population (frozen family) and its signatures
def frac(m, sf):
    return np.minimum(np.interp(m, [0.6, 0.8], [0.27, 0.46]) * sf, 1.0)


def draw_companions(Mv, s_au, rng, p):
    """the record's draw (DR4TR1 core module draw_companions, re-typed): log-normal P (days), q power law on [0.1, 1], e u09."""
    n = len(Mv)
    u = rng.random(n)
    logP = rng.normal(p["muP"], p["sdP"], n)
    uq = rng.random(n)
    g1 = p["gq"] + 1.0
    q = (Q_LO ** g1 + uq * (1 - Q_LO ** g1)) ** (1 / g1) if abs(g1) > 1e-9 else Q_LO ** (1 - uq)
    ue = rng.random(n)
    e = 0.9 * ue
    ci = rng.uniform(-1, 1, n); Om = rng.uniform(0, 2 * np.pi, n); om = rng.uniform(0, 2 * np.pi, n); M0 = rng.uniform(0, 2 * np.pi, n)
    Pd = 10 ** logP
    e = np.where(Pd < P_CIRC_D, 0.0, e)
    Pyr = Pd / 365.25
    a = (Pyr ** 2 * Mv * (1 + q)) ** (1 / 3)
    has = (u < frac(Mv, p["sf"])) & (a < STAB * s_au)
    if "force_logP" in p:                       # sensitivity runs only: every star gets a companion in one log P bin
        has = a < STAB * s_au
    return dict(has=has, q=q, Mc=q * Mv, Pyr=Pyr, a=a, e=e, ci=ci, Om=Om, om=om, M0=M0, logP=logP)


def orbit_signature(C, idx, rng):
    """DR4TIA1's companion_orbits arithmetic (re-typed; the same 70 DR4 epochs, scan angles, fits): 4-parameter residual
    variance, the photocentre motion of a 5-parameter DR4 fit and of a 4-parameter DR3-window fit, the parallax term, and the
    projected separation at mid-baseline. Units of the relative orbit (a, a / yr)."""
    n = len(idx)
    if n == 0:
        z = np.zeros(0)
        return dict(var4=z, m5=np.zeros((0, 2)), plx5=z, m3=np.zeros((0, 2)), proj=z)
    e, ci, Om, om, M0, Pyr = (C[k][idx] for k in ("e", "ci", "Om", "om", "M0", "Pyr"))
    A = np.cos(om) * np.cos(Om) - np.sin(om) * np.sin(Om) * ci
    Bt = np.cos(om) * np.sin(Om) + np.sin(om) * np.cos(Om) * ci
    F = -np.sin(om) * np.cos(Om) - np.cos(om) * np.sin(Om) * ci
    Gt = -np.sin(om) * np.sin(Om) + np.cos(om) * np.cos(Om) * ci
    t = rng.uniform(0, T4_YR, (n, NT)); psi = rng.uniform(0, np.pi, (n, NT)); phi0 = rng.uniform(0, 2 * np.pi, n)

    def kep(tt):
        Mm = M0[:, None] + 2 * np.pi * tt / Pyr[:, None]
        E = Mm + e[:, None] * np.sin(Mm)
        for _ in range(40):
            E = E - (E - e[:, None] * np.sin(E) - Mm) / (1 - e[:, None] * np.cos(E))
        return E

    def pos(tt):
        E = kep(tt)
        X = np.cos(E) - e[:, None]; Y = np.sqrt(1 - e[:, None] ** 2) * np.sin(E)
        return Bt[:, None] * X + Gt[:, None] * Y, A[:, None] * X + F[:, None] * Y
    east, north = pos(t)
    w = east * np.sin(psi) + north * np.cos(psi)

    def fit(cols, mask):
        Xm = np.stack(cols, -1) * mask[..., None]
        k = Xm.shape[-1]
        Nm = np.einsum("nki,nkj->nij", Xm, Xm) + 1e-12 * np.eye(k)
        bb = np.einsum("nki,nk->ni", Xm, w * mask)
        pp = np.linalg.solve(Nm, bb[..., None])[..., 0]
        res = (w - np.einsum("nki,ni->nk", Xm, pp)) * mask
        dof = np.maximum(mask.sum(1) - k, 1)
        return pp, (res ** 2).sum(1) / dof
    one = np.ones_like(t)
    tc4 = t - T4_YR / 2
    p4, var4 = fit([np.sin(psi), np.cos(psi), tc4 * np.sin(psi), tc4 * np.cos(psi)], one)
    m3 = (t < T3_YR).astype(float); tc3 = t - T3_YR / 2
    p3, _ = fit([np.sin(psi), np.cos(psi), tc3 * np.sin(psi), tc3 * np.cos(psi)], m3)
    pf = np.cos(2 * np.pi * t + phi0[:, None] - psi)
    p5, _ = fit([np.sin(psi), np.cos(psi), tc4 * np.sin(psi), tc4 * np.cos(psi), pf], one)
    em, nm = pos(np.full((n, 1), T4_YR / 2))
    return dict(var4=var4, m5=p5[:, [2, 3]], plx5=p5[:, 4], m3=p3[:, [2, 3]], proj=np.hypot(em[:, 0], nm[:, 0]))


def cell_companions(Mv, s_au, rng, lo, hi, qlo, qhi):
    """sensitivity runs: every star gets one companion with log10 P uniform in [lo, hi) and q uniform in [qlo, qhi)."""
    n = len(Mv)
    logP = rng.uniform(lo, hi, n); q = rng.uniform(qlo, qhi, n); e = 0.9 * rng.random(n)
    ci = rng.uniform(-1, 1, n); Om = rng.uniform(0, 2 * np.pi, n); om = rng.uniform(0, 2 * np.pi, n); M0 = rng.uniform(0, 2 * np.pi, n)
    Pd = 10 ** logP
    e = np.where(Pd < P_CIRC_D, 0.0, e)
    Pyr = Pd / 365.25
    a = (Pyr ** 2 * Mv * (1 + q)) ** (1 / 3)
    return dict(has=a < STAB * s_au, q=q, Mc=q * Mv, Pyr=Pyr, a=a, e=e, ci=ci, Om=Om, om=om, M0=M0, logP=logP)


def star_draw(X, p, rng, sub=None, cell=None):
    """companion terms for stars sub (default all) of the view X. Returns per-star arrays (zeros where no companion).
    cell = (lo, hi, qlo, qhi): sensitivity runs only (every star one companion in that cell)."""
    sub = np.arange(len(X["G"])) if sub is None else sub
    m = len(sub)
    Mv, Gv, dv, s_au = X["M"][sub], X["G"][sub], X["d"][sub], X["s_au"][sub]
    C = draw_companions(Mv, s_au, rng, p) if cell is None else cell_companions(Mv, s_au, rng, *cell)
    out = dict(has=np.zeros(m, bool), exc=np.zeros(m), dplx=np.zeros(m), dm43=np.zeros((m, 2)), lift=np.zeros(m),
               ipdc=np.zeros(m, bool), sel_out=np.zeros(m, bool), logP=np.full(m, np.nan), rho=np.full(m, np.nan),
               q=np.full(m, np.nan))
    idx = np.flatnonzero(C["has"])
    O = orbit_signature(C, idx, rng)
    MGv = Gv - 5 * np.log10(dv / 10.0)
    Mc = C["Mc"][idx]
    MGc = mg_of_mass_ext(Mc)
    lr = np.where(np.isfinite(MGc), 10 ** (-0.4 * (MGc - MGv[idx])), 0.0)
    bet = lr / (1 + lr)
    Bf = C["q"][idx] / (1 + C["q"][idx])
    G2 = np.where(np.isfinite(MGc), MGc + 5 * np.log10(dv[idx] / 10.0), np.inf)
    a_mas = C["a"][idx] * 1000.0 / dv[idx]
    rho = a_mas * O["proj"] / 1000.0
    resolved = rho >= RHO_RES
    fac = np.where(resolved, -Bf, bet - Bf)
    out["has"][idx] = True
    out["logP"][idx] = C["logP"][idx]; out["rho"][idx] = rho; out["q"][idx] = C["q"][idx]
    out["lift"][idx] = np.where(resolved, 0.0, 2.5 * np.log10(1 + lr))
    Gb = Gv[idx] - out["lift"][idx]
    out["exc"][idx] = O["var4"] * (a_mas * fac) ** 2 / sig_eff(Gb) ** 2
    out["dplx"][idx] = O["plx5"] * a_mas * fac
    out["dm43"][idx] = (O["m5"] - O["m3"]) * (a_mas * fac)[:, None]
    out["ipdc"][idx] = (rho >= RHO_IPD) & (rho < RHO_RES) & (G2 - Gv[idx] < DG_IPD)
    out["sel_out"][idx] = resolved & (G2 < G_TRIPLE)      # a detectable resolved companion: the star is not a candidate
    return out


def simulate(X, p, seed, base=None, return_state=False):
    """one mock of the candidate stars of view X under population p (dict with PARAMS); conditioned on candidacy: pairs
    whose draw fails the parallax-consistency cut (noise from each star's own parallax error plus the companion's parallax
    term) or holds a detectable resolved companion are redrawn (up to COND_ITERS times). Detector: DR4RW1's Gaussian core
    (colour, |ecliptic latitude|) under the companion excess times 10^lgain, the partner's blend (RW1), astrometric listing at
    gain*exc > D_N, missing RUWE for a listed star at the half's measured listed-missing share and otherwise at the base share of the half's
    unlisted components (base['m0'] by G bin), ipd > 2 from the companion rule or the partner's blend, S from the star's own
    DR3 covariance and kscale, ridge lift from the companion's light."""
    rng = np.random.default_rng(seed)
    n = X["n"]; N = 2 * n
    gain = 10 ** p["lgain"]
    D = det()
    cs = star_draw(X, p, rng)
    zp = rng.standard_normal(N)

    def pair_bad(cs, zp):
        plx_true = 1000.0 / X["d"]
        pl = plx_true + zp * X["eplx"] + cs["dplx"]
        d1, d2 = 1000 / pl[:n], 1000 / pl[n:]
        sd = np.hypot(1000 * X["eplx"][:n] / pl[:n] ** 2, 1000 * X["eplx"][n:] / pl[n:] ** 2)
        bad = ~(np.abs(d1 - d2) < np.minimum(4 * sd, 8)) | ~(pl[:n] / X["eplx"][:n] >= 40) | ~(pl[n:] / X["eplx"][n:] >= 40)
        return bad | cs["sel_out"][:n] | cs["sel_out"][n:]
    bad = pair_bad(cs, zp)
    n_first_bad = int(bad.sum())
    it = 0
    while bad.any() and it < COND_ITERS:
        todo = np.flatnonzero(bad)
        sub = np.r_[todo, n + todo]
        new = star_draw(X, p, rng, sub)
        for k in cs:
            cs[k][sub] = new[k]
        zp[sub] = rng.standard_normal(len(sub))
        bad2 = pair_bad(cs, zp)
        bad = np.zeros(n, bool); bad[todo] = bad2[todo]
        it += 1
    if bad.any():                                       # left after COND_ITERS: drop their companions (counted)
        todo = np.flatnonzero(bad)
        for k in ("has", "ipdc", "sel_out"):
            cs[k][np.r_[todo, n + todo]] = False
        for k in ("exc", "dplx", "lift"):
            cs[k][np.r_[todo, n + todo]] = 0.0
        cs["dm43"][np.r_[todo, n + todo]] = 0.0
    exc = gain * cs["exc"]
    col = X["col"]; beta = np.abs(X["beta"])
    Gobs = X["G"]
    core = RW.ruwe0(Gobs, rng.standard_normal(N), col, beta)
    ru = np.sqrt(np.maximum(core, 0.0) ** 2 + exc)
    ru = np.fmax(ru, RW.blend_draw(X["theta"], X["dGp"], Gobs, rng))
    astro = (exc > D["D_N"] * 10 ** p.get("lDN", 0.0)) & X["cov"]
    gi = np.clip(np.searchsorted([12.5, 14.5], Gobs, "right"), 0, 2)
    m0 = base["m0"][gi]
    miss = np.where(astro, rng.random(N) < base["p_miss_listed"], rng.random(N) < m0)
    ru = np.where(miss, np.nan, ru)
    b = RW.blend(X["theta"], X["dGp"], Gobs)
    ipd2 = (cs["ipdc"] & (rng.random(N) < p.get("eps_ipd", 1.0))) | (rng.random(N) < b["I2"])
    ipd = np.where(ipd2 & ~miss, 3.0, 0.0)
    # S: DR4PMA1's statistic for the star's own motion change (noise ~ N(0, I) after whitening with the DR3 covariance)
    S = np.full(N, np.nan)
    ok = np.isfinite(X["ks"]) & np.isfinite(X["sa"])
    z = rng.standard_normal((N, 2))
    sa, sd, rr = X["sa"], X["sd"], np.nan_to_num(X["rr"])
    w0 = cs["dm43"][:, 0] / sa
    w1 = (cs["dm43"][:, 1] - rr * sd * w0) / (sd * np.sqrt(np.maximum(1 - rr ** 2, 1e-6)))
    wv = z + np.stack([w0, w1], 1) / np.sqrt(np.where(ok, X["ks"], 1.0))[:, None]
    S[ok] = np.hypot(wv[ok, 0], wv[ok, 1])
    delta = base["ridge_w"] * rng.standard_normal(N) + cs["lift"]       # NaN where the star is outside the ridge range
    res = observables(X, ru, ipd, astro, S, delta)
    if return_state:
        return res, dict(cs=cs, ru=ru, astro=astro, ipd=ipd, S=S, delta=delta, n_first_bad=n_first_bad, n_left=int(bad.sum()))
    return res


def base_inputs(X, R):
    """fixed per-half detector inputs: the missing share of unlisted (astrometric) covered components by G bin, and the ridge
    width at each star's colour (NaN outside the ridge range)."""
    G = X["G"]
    un = X["cov"] & ~X["astro"]
    m0 = []
    for lo, hi in G_BINS:
        g = un & (G >= lo) & (G < hi)
        m0.append(float(np.mean(~np.isfinite(X["ruwe"][g]))))
    la = X["cov"] & X["astro"]
    p_ml = float(np.mean(~np.isfinite(X["ruwe"][la])))
    _, w = ridge_delta(X["col"], X["MGown"], R)
    return dict(m0=np.array(m0), ridge_w=w, p_miss_listed=p_ml)


def chi2(o, c, s):
    """the frozen distance: sum over observables of (o - s)^2 / (2 p (1 - p) / n + (F_SYS o)^2), p = max(o, 1 / n)."""
    pp = np.maximum(o, 1.0 / np.maximum(c, 1))
    v = 2 * pp * (1 - pp) / np.maximum(c, 1) + (F_SYS * o) ** 2
    return float(np.sum((o - s) ** 2 / v))


def theta_of(vec):
    return {k: float(x) for k, x in zip(PARAMS, vec)}


def s_signal(X, dm43):
    """noise-free S signal |L3^-1 dmu43| / sqrt(kscale) (NaN without an S entry)."""
    ok = np.isfinite(X["ks"]) & np.isfinite(X["sa"])
    sa, sd, rr = X["sa"], X["sd"], np.nan_to_num(X["rr"])
    w0 = dm43[:, 0] / sa
    w1 = (dm43[:, 1] - rr * sd * w0) / (sd * np.sqrt(np.maximum(1 - rr ** 2, 1e-6)))
    return np.where(ok, np.hypot(w0, w1) / np.sqrt(np.where(ok, X["ks"], 1.0)), np.nan)


LOGP_CELLS = [(x, x + 0.5) for x in np.arange(0.0, 8.0, 0.5)]
Q_CELLS = [(0.1, 0.3), (0.3, 0.5), (0.5, 0.7), (0.7, 1.0)]


def sensitivity(X, seed, lgain=0.0, lDN=0.0):
    """per (log P, q) cell: share of companions seen by each noise-free signal (FROZEN_CRITERIA section 3; D1)."""
    D = det()
    rng = np.random.default_rng(seed)
    rows = []
    for lo, hi in LOGP_CELLS:
        for qlo, qhi in Q_CELLS:
            cs = star_draw(X, None, rng, cell=(lo, hi, qlo, qhi))
            h = cs["has"]
            if h.sum() == 0:
                rows.append(dict(logP=(lo, hi), q=(qlo, qhi), n=0)); continue
            exc = 10 ** lgain * cs["exc"]
            sig = dict(ruwe=np.sqrt(1 + exc) >= 1.4, listed=exc > D["D_N"] * 10 ** lDN, S=s_signal(X, cs["dm43"]) > 3,
                       ridge=cs["lift"] >= 0.35, selected_out=cs["sel_out"], ipd_rule=cs["ipdc"])
            anyc = sig["ruwe"] | sig["listed"] | sig["S"] | sig["ridge"] | sig["selected_out"]
            r = dict(logP=(lo, hi), q=(qlo, qhi), n=int(h.sum()), seen_any=float(anyc[h].mean()),
                     ipd_or_any=float((anyc | sig["ipd_rule"])[h].mean()))
            for k, v in sig.items():
                r[k] = float(v[h].mean())
            r["rho_med"] = float(np.nanmedian(cs["rho"][h]))
            rows.append(r)
    return rows
