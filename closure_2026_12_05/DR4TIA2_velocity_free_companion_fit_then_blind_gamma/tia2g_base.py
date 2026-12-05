"""DR4TIA2 stage-3 base: DR4TIA1's library (tia1_lib.py at 5ecbbd42fb's tree) copied, with this lane's changes
(FROZEN_CRITERIA.md section 5, DEPARTURES D1): the pipeline copy in THIS lane's ignored pipeline_copy/; the companion
population drawn from the stage-1 posterior (tia2v_lib's draw), optionally plus invisible companions in W_U; the detector of
section 2 (DR4RW1 core and blend, 10^lgain on the excess, listing at D_N 10^lDN feeding the NSS screen, missing RUWE by
replacement, ipd rule at efficiency eps_ipd); the wide orbits from an eccentricity-law pool (alpha 1.371 or thermal).
Below, DR4TIA1's original docstring.

DR4TIA1 library (criteria FROZEN_CRITERIA.md, committed alone first as 21fc17e67b).

The registered pipeline is the byte copy in pipeline_copy/ (sha256 in pipeline_copy/SHA256.txt): build_catalog.frozen_cuts,
build_catalog.vt_error_mc, wide_binary_pipeline.ingest_csv / bin_medians / fit_gamma / model_medians, arithmetic unchanged.
A sky = a mock star table of the registered sample's 14,832 stars (Newtonian orbits, noise, optional hidden companions) fed
to that copy. Read-only reuse: DR4NZ1 orbit_pool / draw_orbits (the registration's orbit law), DR4CS1 systemic_draw and the
H4 detector model (cs1_h4: mg_of_mass_ext, Model with cs1_h4_calib.json), DR4TR1 draw_companions / pop_of.
POST HOC, information only. The registered Gaia DR4 wide-binary label stays UNDECIDED on both footings whatever this lane
reads. kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
"""
import sys
sys.dont_write_bytecode = True
import csv, json, math, os, signal
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
PCOPY = os.path.join(HERE, "pipeline_copy")
WORK = os.path.join(HERE, "work")


def _check_copy():
    """the copy must match pipeline_copy/SHA256.txt (made by make_pipeline_copy.sh; kept out of git)."""
    import hashlib
    for line in open(os.path.join(PCOPY, "SHA256.txt")):
        h, p = line.split()
        if "/pipeline_copy/" in p:
            q = os.path.join(PCOPY, p.split("/pipeline_copy/", 1)[1])
            assert hashlib.sha256(open(q, "rb").read()).hexdigest() == h, f"pipeline copy differs: {q}"


_check_copy()
# the copy is imported FIRST under the module name the builder uses, so every later import of wide_binary_pipeline
# (the builder's own, and the read-only record modules) resolves to these identical bytes
sys.path.insert(0, PCOPY)
import wide_binary_pipeline as W  # noqa: E402
sys.path.insert(0, os.path.join(PCOPY, "catalog_builder"))
import build_catalog as B  # noqa: E402
sys.path.pop(0); sys.path.pop(0)
assert os.path.dirname(os.path.abspath(W.__file__)) == PCOPY and os.path.dirname(os.path.abspath(B.__file__)).endswith("catalog_builder")
sys.path.insert(0, os.path.join(ROOT, "closure_2026_12_03/DR4CS1_shell_250_500pc"))
import cs1_h4 as H4  # noqa: E402  (read-only; imports cs1_harness, which installs the socket guard)
import cs1_mocks as Mk  # noqa: E402  (read-only)
sys.path.pop(0)
sys.path.insert(0, os.path.join(ROOT, "closure_2026_12_03/DR4TR1_hidden_triples_forward_model"))
import tr1_core as T  # noqa: E402  (read-only)
sys.path.pop(0)
import tia2v_lib as V  # noqa: E402  (this lane's velocity-free model: population draw, detector constants, DR4RW1 model)
RW = V.RW
nz = Mk.nz
assert os.path.abspath(sys.modules["wide_binary_pipeline"].__file__) == os.path.abspath(W.__file__)

G, MSUN, KAU, AU = W.G, W.MSUN, W.KAU, W.AU
FOOTS = ("canonical", "alt")
A0 = {"canonical": W.A0_CAN, "alt": W.A0_ALT}
REL = os.path.join(ROOT, "dr4_push_2026_11_05/DP3_release_day/release_2026_12_02")
CSV_REG = os.path.join(REL, "wide_binaries_dr4.csv")
EXT = os.path.join(ROOT, "real_research/data/widebinaries/dr4_extract")
SF1 = os.path.join(ROOT, "real_research/data/widebinaries/dr4_extract_bulk/sf1/dr4_run/real_research/data/widebinaries/dr4_extract")
REG = {"canonical": (1.1375, 0.0475, 0.0629), "alt": (1.1575, 0.0487, 0.0572)}
SEP_EDGES = [(2, 3), (3, 5), (5, 7), (7, 10), (10, 15), (15, 20), (20, 30)]
HDR = V.HDR
SEL_ITERS = 25
T4_YR, T3_YR, NT, NRV = 66.0 / 12.0, 34.0 / 12.0, 70, 40
D_N_ANY = None  # set from the calibration file in model()
FIT_SEED = 20261216            # the copy's main() seed (models)
SEED0 = 20261205800
POPS = {"PREDC": 0, "FIXC": 1, "HIC": 2, "PREDT": 3, "SCAN1": 4, "SCAN2": 5, "SCAN3": 6, "SCAN5": 7, "TBPc": 8, "TBPa": 9,
        "TB0c": 10, "TB0a": 11, "P0C": 12, "P0T": 13}
NSKY = {"PREDC": 64, "FIXC": 24, "HIC": 48, "PREDT": 48, "SCAN1": 16, "SCAN2": 16, "SCAN3": 16, "SCAN5": 16, "TBPc": 24,
        "TBPa": 24, "TB0c": 16, "TB0a": 16, "P0C": 16, "P0T": 16}
ALPHA_C = 1.371

_STOP = [False]


def _term(signum, frame):
    _STOP[0] = True


signal.signal(signal.SIGTERM, _term)


def stopping():
    return _STOP[0]


def rel(p):
    return os.path.relpath(p, ROOT)


def sha256(p):
    import hashlib
    h = hashlib.sha256()
    with open(p, "rb") as fh:
        for blk in iter(lambda: fh.read(1 << 20), b""):
            h.update(blk)
    return h.hexdigest()


def jdump(o, path):
    tmp = path + ".tmp"
    with open(tmp, "w") as fh:
        json.dump(o, fh, indent=1, default=lambda x: x.tolist() if hasattr(x, "tolist") else float(x))
    os.replace(tmp, path)


# ---------------------------------------------------------------- the registered sample (no velocity column read)
def load_sample():
    rows = list(csv.DictReader(open(CSV_REG)))
    c = {k: np.array([float(r[k]) for r in rows]) for k in ("sep_kAU", "M1_msun", "M2_msun", "d_pc", "l_gal", "b_gal", "pa_deg",
                                                            "R_chance")}
    c["sid1"] = np.array([int(r["source_id1"]) for r in rows]); c["sid2"] = np.array([int(r["source_id2"]) for r in rows])
    n = len(rows)
    ids = np.r_[c["sid1"], c["sid2"]]
    A = np.load(os.path.join(EXT, "stage_A.npz"))
    sid = A["source_id"]; o = np.argsort(sid)
    k = o[np.searchsorted(sid[o], ids)]
    assert np.all(sid[k] == ids)
    st = {"source_id": ids}
    for f in ("ra", "dec", "l", "b", "parallax_error", "pmra_error", "pmdec_error", "pmra_pmdec_corr", "phot_g_mean_mag", "ruwe",
              "ipd_frac_multi_peak", "radial_velocity_error"):
        st[f] = np.asarray(A[f][k], float)
    st["has_rv"] = np.isfinite(np.asarray(A["radial_velocity"][k], float))
    st["col"] = np.asarray(A["bp_rp"][k], float)
    st["beta"] = np.abs(V.ecl_beta(st["ra"], st["dec"]))
    del A
    cz = np.load(os.path.join(EXT, "stage_G_corr_primary.npz"))
    cs = cz["source_id"]; co = np.argsort(cs)
    j = co[np.searchsorted(cs[co], ids)]
    assert np.all(cs[j] == ids), "correlation missing"
    st["r_pa"] = np.asarray(cz["parallax_pmra_corr"][j], float); st["r_pd"] = np.asarray(cz["parallax_pmdec_corr"][j], float)
    corr = {"source_id": ids.copy(), "parallax_pmra_corr": st["r_pa"].copy(), "parallax_pmdec_corr": st["r_pd"].copy()}
    av = np.load(os.path.join(EXT, "AV_sfd98.npz"))["av"][k]
    st["av"] = np.asarray(av, float)
    L = chol(st)
    th = B.ang_sep_arcsec(st["ra"][:n], st["dec"][:n], st["ra"][n:], st["dec"][n:])
    edges = {"Mt_median": float(np.median(c["M1_msun"] + c["M2_msun"])),
             "ruwe_terciles": [float(x) for x in np.quantile(np.maximum(st["ruwe"][:n], st["ruwe"][n:]), [1 / 3, 2 / 3])]}
    return dict(c=c, st=st, corr=corr, L=L, th=th, n=n, edges=edges)


def chol(st):
    e = np.vstack([st["parallax_error"], st["pmra_error"], st["pmdec_error"]]).T
    C = np.zeros((len(e), 3, 3))
    C[:, 0, 0], C[:, 1, 1], C[:, 2, 2] = e[:, 0] ** 2, e[:, 1] ** 2, e[:, 2] ** 2
    C[:, 0, 1] = C[:, 1, 0] = st["r_pa"] * e[:, 0] * e[:, 1]
    C[:, 0, 2] = C[:, 2, 0] = st["r_pd"] * e[:, 0] * e[:, 2]
    C[:, 1, 2] = C[:, 2, 1] = st["pmra_pmdec_corr"] * e[:, 1] * e[:, 2]
    return np.linalg.cholesky(C + 1e-18 * np.eye(3))


# ---------------------------------------------------------------- the fit models, exactly as the copy's main() builds them
def models():
    path = os.path.join(WORK, "mods_copy_main.npz")
    if os.path.exists(path):
        z = np.load(path)
        return {"canonical": (z["mc"], z["sc"]), "alt": (z["ma"], z["sa"])}
    rng = np.random.default_rng(FIT_SEED)
    pop_m = W.make_population(3_000_000, rng, dr4=True)
    mc, sc = W.model_medians(pop_m, W.A0_CAN, W.GRID, rng)
    ma, sa = W.model_medians(pop_m, W.A0_ALT, W.GRID, rng)
    del pop_m
    os.makedirs(WORK, exist_ok=True)
    tmp = path + ".tmp.npz"
    np.savez(tmp, mc=mc, sc=sc, ma=ma, sa=sa)
    os.replace(tmp, path)
    return {"canonical": (mc, sc), "alt": (ma, sa)}


def fit_csv(path, mods, rng):
    """the copy's ingest_csv, then bin_medians (boot 200) and fit_gamma per footing (as run_fit does)."""
    gN, vt, _ = W.ingest_csv(path)
    out = {}
    for f in FOOTS:
        med, sig, cnt = W.bin_medians(np.log10(gN / A0[f]), vt, boot=200, rng=rng)
        try:
            g, sg, chi2, nb, kap = W.fit_gamma(med, sig, mods[f], W.GRID)
            out[f] = dict(g=float(g), s=float(sg), kap=float(kap), chi2nb=float(chi2 / max(nb - 2, 1)), nb=int(nb))
        except ValueError:
            out[f] = dict(g=float("nan"), s=float("nan"), kap=float("nan"), chi2nb=float("nan"), nb=0)
    return out, gN, vt


# ---------------------------------------------------------------- hidden companions at the observables
_MOD = {}


def model():
    if not _MOD:
        _MOD["m"] = T.model()
        cal = json.load(open(H4.CALIB))
        _MOD["D_any"] = float(cal["D_N_any_table"])
    return _MOD["m"]


def companion_orbits(C, idx, rng):
    """H4's relative_orbit_fit extended (DEPARTURE named in the criteria): the same 70 DR4 epochs and scan angles; 4-parameter
    fit (H4: residual variance -> RUWE, as calibrated), DR3 4-parameter motion (information), a 5-parameter fit with the
    along-scan parallax factor cos(2 pi t + phi0 - psi) (catalogue proper-motion and parallax biases), mid-baseline projected
    separation, and the line-of-sight velocity at 40 RV epochs (mean and variance). Units: a (relative orbit) and a / yr."""
    n = len(idx)
    if n == 0:
        z = np.zeros(0)
        return dict(var4=z, pm5=np.zeros((0, 2)), plx5=z, pm3=np.zeros((0, 2)), proj=z, vz_mean=z, vz_var=z)
    e, ci, Om, om, M0, Pyr = (C[k][idx] for k in ("e", "ci", "Om", "om", "M0", "Pyr"))
    si = np.sqrt(1 - ci ** 2)
    A = np.cos(om) * np.cos(Om) - np.sin(om) * np.sin(Om) * ci
    Bt = np.cos(om) * np.sin(Om) + np.sin(om) * np.cos(Om) * ci
    F = -np.sin(om) * np.cos(Om) - np.cos(om) * np.sin(Om) * ci
    Gt = -np.sin(om) * np.sin(Om) + np.cos(om) * np.cos(Om) * ci
    Cz, Hz = np.sin(om) * si, np.cos(om) * si
    t = rng.uniform(0, T4_YR, (n, NT)); psi = rng.uniform(0, np.pi, (n, NT)); phi0 = rng.uniform(0, 2 * np.pi, n)
    trv = rng.uniform(0, T4_YR, (n, NRV))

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
        X = np.stack(cols, -1) * mask[..., None]
        k = X.shape[-1]
        Nm = np.einsum("nki,nkj->nij", X, X) + 1e-12 * np.eye(k)
        b = np.einsum("nki,nk->ni", X, w * mask)
        p = np.linalg.solve(Nm, b[..., None])[..., 0]
        res = (w - np.einsum("nki,ni->nk", X, p)) * mask
        dof = np.maximum(mask.sum(1) - k, 1)
        return p, (res ** 2).sum(1) / dof
    one = np.ones_like(t)
    tc4 = t - T4_YR / 2
    p4, var4 = fit([np.sin(psi), np.cos(psi), tc4 * np.sin(psi), tc4 * np.cos(psi)], one)
    m3 = (t < T3_YR).astype(float); tc3 = t - T3_YR / 2
    p3, _ = fit([np.sin(psi), np.cos(psi), tc3 * np.sin(psi), tc3 * np.cos(psi)], m3)
    pf = np.cos(2 * np.pi * t + phi0[:, None] - psi)
    p5, _ = fit([np.sin(psi), np.cos(psi), tc4 * np.sin(psi), tc4 * np.cos(psi), pf], one)
    em, nm = pos(np.full((n, 1), T4_YR / 2))
    E = kep(trv)
    nmot = 2 * np.pi / Pyr[:, None]
    Ed = nmot / (1 - e[:, None] * np.cos(E))
    vz = Cz[:, None] * (-np.sin(E) * Ed) + Hz[:, None] * (np.sqrt(1 - e[:, None] ** 2) * np.cos(E) * Ed)
    return dict(var4=var4, pm5=p5[:, [2, 3]], plx5=p5[:, 4], pm3=p3[:, [2, 3]], proj=np.hypot(em[:, 0], nm[:, 0]),
                vz_mean=vz.mean(1), vz_var=vz.var(1))


def star_state(Mv, Gv, dv, s_au, rng, pop):
    """per-star companion terms (zeros where no companion). pop None -> no companions. pop: the stage-1 parameters plus
    'f_inv' (share of stars given an invisible companion in W_U instead) and 'WU' (the cells)."""
    mod = model()
    n = len(Mv)
    out = dict(has=np.zeros(n, bool), Mc=np.zeros(n), dG=np.zeros(n), pm=np.zeros((n, 2)), dplx=np.zeros(n), exc=np.zeros(n),
               ipd=np.zeros(n, bool), trip=np.zeros(n, bool), res=np.zeros(n, bool), rv_off=np.zeros(n), rv_var=np.zeros(n),
               dpm43=np.zeros((n, 2)), inv=np.zeros(n, bool))
    if pop is None:
        return out
    Cd = V.draw_companions(Mv, s_au, rng, pop)
    # invisible W_U companions (bracket high end, SCAN): with probability f_inv the star's companion is replaced by one drawn
    # uniformly over the W_U cells (log P and q uniform in a uniformly chosen cell); ipd forced off for these
    uinv = rng.random(n)
    WU = pop.get("WU") or []
    cellk = rng.integers(0, max(len(WU), 1), n)
    ul, uq = rng.random(n), rng.random(n)
    inv = np.zeros(n, bool)
    if pop.get("f_inv", 0.0) > 0 and WU:
        inv = uinv < pop["f_inv"]
        lo = np.array([c[0][0] for c in WU])[cellk]; hi = np.array([c[0][1] for c in WU])[cellk]
        qlo = np.array([c[1][0] for c in WU])[cellk]; qhi = np.array([c[1][1] for c in WU])[cellk]
        logP = lo + ul * (hi - lo); q = qlo + uq * (qhi - qlo)
        Pd = 10 ** logP
        Pyr = Pd / 365.25
        a = (Pyr ** 2 * Mv * (1 + q)) ** (1 / 3)
        for kk, vv in (("q", q), ("Mc", q * Mv), ("Pyr", Pyr), ("a", a), ("logP", logP)):
            Cd[kk] = np.where(inv, vv, Cd[kk])
        Cd["e"] = np.where(inv & (Pd < V.P_CIRC_D), 0.0, Cd["e"])
        Cd["has"] = np.where(inv, a < V.STAB * s_au, Cd["has"])
    idx = np.flatnonzero(Cd["has"])
    O = companion_orbits(Cd, idx, rng)
    ueps = rng.random(n)
    MGv = Gv - 5 * np.log10(dv / 10.0)
    Mc = Cd["Mc"][idx]
    MGc = V.mg_of_mass_ext(Mc)
    lr = np.where(np.isfinite(MGc), 10 ** (-0.4 * (MGc - MGv[idx])), 0.0)
    beta = lr / (1 + lr)
    Bf = Cd["q"][idx] / (1 + Cd["q"][idx])
    G2 = np.where(np.isfinite(MGc), MGc + 5 * np.log10(dv[idx] / 10.0), np.inf)
    a_au = Cd["a"][idx]
    a_mas = a_au * 1000.0 / dv[idx]
    rho = a_mas * O["proj"] / 1000.0
    resolved = rho >= V.RHO_RES
    fac = np.where(resolved, -Bf, beta - Bf)
    out["has"][idx] = True
    out["inv"][idx] = inv[idx]
    out["Mc"][idx] = Mc
    out["dG"][idx] = np.where(resolved, 0.0, -2.5 * np.log10(1 + lr))
    out["pm"][idx] = O["pm5"] * (a_mas * fac)[:, None]
    out["dpm43"][idx] = (O["pm5"] - O["pm3"]) * (a_mas * fac)[:, None]
    out["dplx"][idx] = O["plx5"] * a_mas * fac
    Gb = Gv[idx] + out["dG"][idx]
    out["exc"][idx] = O["var4"] * (a_mas * fac) ** 2 / V.sig_eff(Gb) ** 2
    ipdr = (rho >= V.RHO_IPD) & (rho < V.RHO_RES) & (G2 - Gv[idx] < V.DG_IPD) & (ueps[idx] < pop.get("eps_ipd", 1.0))
    out["ipd"][idx] = ipdr & ~inv[idx]
    out["trip"][idx] = resolved & (G2 < V.G_TRIPLE)
    out["res"][idx] = resolved
    kv = 4.74047 * a_au * fac                                       # km/s per (a / yr)
    out["rv_off"][idx] = O["vz_mean"] * kv
    out["rv_var"][idx] = O["vz_var"] * kv ** 2
    return out


def cat_star(a, b):
    return {k: np.concatenate([a[k], b[k]]) for k in a}


# ---------------------------------------------------------------- one sky
class Sky:
    """the per-pair draws of one sky (base: orbit, noise, barycentre, RUWE_0 and RV normals; companions per star)."""

    def __init__(self, S, pool, pop, seed, tmpl=None, shuffle=False):
        self.S, self.pool, self.pop, self.tmpl, self.shuffle = S, pool, pop, tmpl, shuffle
        n = S["n"]
        self.brng = np.random.default_rng([seed, 1])
        self.crng = np.random.default_rng([seed, 2])
        self.prng = np.random.default_rng([seed, 3])
        self.oi = nz.draw_orbits(pool, S["c"]["sep_kAU"], self.brng)
        self.z = self.brng.standard_normal((2 * n, 3))
        self.zv = self.brng.standard_normal((n, 3))
        self.zr = self.brng.standard_normal(2 * n)
        self.zrv = self.brng.standard_normal(2 * n)
        self.um = self.brng.random(2 * n)
        self.rb = self._blend(np.arange(2 * n))
        self.cs = self._comp(np.arange(n))
        if shuffle:
            self.perm = {k: self.prng.permutation(2 * n) for k in ("exc", "nss", "ipd", "rv", "trip")}

    def _comp(self, idx):
        c, st, n = self.S["c"], self.S["st"], self.S["n"]
        s_au = c["sep_kAU"][idx] * 1e3
        d = c["d_pc"][idx]
        r1 = star_state(c["M1_msun"][idx], st["phot_g_mean_mag"][idx], d, s_au, self.crng, self.pop)
        r2 = star_state(c["M2_msun"][idx], st["phot_g_mean_mag"][n + idx], d, s_au, self.crng, self.pop)
        return r1, r2

    def _blend(self, jj):
        S, n = self.S, self.S["n"]
        th2 = np.r_[S["th"], S["th"]][jj]
        G = S["st"]["phot_g_mean_mag"]
        dG = np.r_[G[n:] - G[:n], G[:n] - G[n:]][jj]
        return RW.blend_draw(th2, dG, G[jj], self.brng)

    def redraw(self, todo):
        n = self.S["n"]
        self.oi[todo] = nz.draw_orbits(self.pool, self.S["c"]["sep_kAU"][todo], self.brng)
        both = np.r_[todo, n + todo]
        self.z[both] = self.brng.standard_normal((len(both), 3))
        self.zv[todo] = self.brng.standard_normal((len(todo), 3))
        self.zr[both] = self.brng.standard_normal(len(both))
        self.zrv[both] = self.brng.standard_normal(len(both))
        self.um[both] = self.brng.random(len(both))
        self.rb[both] = self._blend(both)
        r1, r2 = self._comp(todo)
        for k in self.cs[0]:
            self.cs[0][k][todo] = r1[k]; self.cs[1][k][todo] = r2[k]

    def table(self):
        """the mock star table (2n stars: star 1 of every pair, then star 2) and the pair indices, oriented brighter first."""
        S, pool, oi = self.S, self.pool, self.oi
        c, st, n = S["c"], S["st"], S["n"]
        s, d = c["sep_kAU"], c["d_pc"]
        r1, r2 = self.cs
        Ms1, Ms2 = c["M1_msun"] + r1["Mc"], c["M2_msun"] + r2["Mc"]
        Mtot = Ms1 + Ms2
        vscale = np.sqrt(G * Mtot * MSUN / (s * KAU)) / 1e3
        th_pa = np.radians(c["pa_deg"])
        rot = np.arctan2(np.cos(th_pa), np.sin(th_pa)) - pool["phi"][oi]
        vx, vy = pool["vx"][oi], pool["vy"][oi]
        bst = 1.0
        if self.tmpl is not None:
            a0 = A0[self.tmpl[1]]
            u, zl = pool["u"][oi], pool["zl"][oi]
            r3 = (s * KAU / u) * np.sqrt(u ** 2 + zl ** 2)
            bst = W.gamma_of_y(G * Mtot * MSUN / r3 ** 2 / a0, self.tmpl[0], W.y_extN(a0))
        vE = (vx * np.cos(rot) - vy * np.sin(rot)) * vscale * bst
        vN = (vx * np.sin(rot) + vy * np.cos(rot)) * vscale * bst
        k = 4.74047 * d / 1000
        nn = np.einsum("nij,nj->ni", S["L"], self.z)
        n1, n2 = nn[:n], nn[n:]
        mE, mN, rv = Mk.systemic_draw(c["l_gal"], c["b_gal"], d, self.zv)
        zpc = pool["zl"][oi] * (s / pool["u"][oi]) * 1e3 / 206264.806
        d1t, d2t = d - zpc / 2, d + zpc / 2
        thr = (s * 1e3 / 206264.806) / d
        f1, f2 = d / d1t, d / d2t
        rE, rN = rv * thr * np.sin(th_pa) / k, rv * thr * np.cos(th_pa) / k
        q1, q2 = Ms2 / Mtot, Ms1 / Mtot
        R = cat_star(r1, r2)
        exc, nssv, ipdv, rvo, rvv, trip = R["exc"], None, R["ipd"], R["rv_off"], R["rv_var"], R["trip"]
        Gm = st["phot_g_mean_mag"] + R["dG"]
        pp = self.pop or {}
        exc = 10 ** pp.get("lgain", 0.0) * exc
        nssv = exc > V.det()["D_N"] * 10 ** pp.get("lDN", 0.0)
        gi = np.clip(np.searchsorted([12.5, 14.5], Gm, "right"), 0, 2)
        miss = np.where(nssv, self.um < DET["p_miss_listed"], self.um < np.asarray(DET["m0"])[gi])
        core = RW.ruwe0(Gm, self.zr, st["col"], st["beta"])
        ruwe = np.fmax(np.sqrt(np.maximum(core, 0.0) ** 2 + exc), self.rb)
        ruwe = np.where(miss, np.nan, ruwe)
        ipdv = ipdv & ~miss
        pmE = np.r_[mE * f1 + q1 * (-vE / k) + n1[:, 1], mE * f2 - q2 * (-vE / k) - rE + n2[:, 1]] + R["pm"][:, 0]
        pmN = np.r_[mN * f1 + q1 * (-vN / k) + n1[:, 2], mN * f2 - q2 * (-vN / k) - rN + n2[:, 2]] + R["pm"][:, 1]
        plx = np.r_[1000.0 / d1t + n1[:, 0], 1000.0 / d2t + n2[:, 0]] + R["dplx"]
        e_rv = st["radial_velocity_error"]
        rvm = np.where(st["has_rv"], np.r_[rv, rv] + rvo + np.nan_to_num(e_rv) * self.zrv, np.nan)
        ervm = np.where(st["has_rv"], np.sqrt(np.nan_to_num(e_rv) ** 2 + (np.pi / (2 * NRV)) * rvv), np.nan)
        Sx = {"source_id": st["source_id"], "ra": st["ra"], "dec": st["dec"], "l": st["l"], "b": st["b"], "parallax": plx,
              "parallax_error": st["parallax_error"], "pmra": pmE, "pmdec": pmN, "pmra_error": st["pmra_error"],
              "pmdec_error": st["pmdec_error"], "pmra_pmdec_corr": st["pmra_pmdec_corr"], "phot_g_mean_mag": Gm, "ruwe": ruwe,
              "ipd_frac_multi_peak": np.where(miss, 0.0, np.where(ipdv, 3.0, st["ipd_frac_multi_peak"])), "radial_velocity": rvm,
              "radial_velocity_error": ervm, "non_single_star": nssv.astype(int)}
        j = np.arange(n)
        swap = Gm[n:] < Gm[:n]
        a, b = np.where(swap, n + j, j), np.where(swap, j, n + j)
        third = trip[:n] | trip[n:]
        info = dict(ruwe_max=np.fmax(ruwe[:n], ruwe[n:]), inv1=R["inv"][:n], inv2=R["inv"][n:], has1=R["has"][:n], has2=R["has"][n:], Mc=R["Mc"][:n] + R["Mc"][n:],
                    res=R["res"], dpm43=R["dpm43"], dplx=R["dplx"])
        return Sx, a, b, third, info


def vt_ok_of(Sx, a, b, th, table, idx, corr, seed):
    """cut 15 as the driver's stage_g applies it, on pairs idx (the copy's vt_error_mc, seeded build style)."""
    if len(idx) == 0:
        return np.zeros(0, bool)
    sig_vt = B.vt_error_mc(Sx, a[idx], b[idx], th[idx], corr, seed=seed)
    vc0 = np.sqrt(G * (table["M1_msun"][idx] + table["M2_msun"][idx]) * MSUN / (table["sep_kAU"][idx] * 1e3 * AU)) / 1e3
    return sig_vt <= 0.1 * np.maximum(1.0, (table["v_perp_kms"][idx] / vc0) / 2)


def run_sky(S, pool, pop, seed, tmpl=None, shuffle=False, first_only=False):
    """conditioned sky through the copy. Returns (rows_csv_text, kept pair indices, first-draw flow, info)."""
    n = S["n"]
    sky = Sky(S, pool, pop, seed, tmpl, shuffle)
    R = S["c"]["R_chance"]
    AVok = (S["st"]["av"][:n] < 0.5) & (S["st"]["av"][n:] < 0.5)
    passed = np.zeros(n, bool)
    todo = np.arange(n)
    flow0, it = None, 0
    n_redrawn = 0
    first = None
    for it in range(SEL_ITERS):
        Sx, a, b, third, info = sky.table()
        th = S["th"]
        extra = {"third": third, "AV_ok": AVok}
        pre, _, table = B.frozen_cuts(Sx, a, b, R, extra)
        cand = todo[pre[todo]]
        vok = np.zeros(n, bool)
        vok[cand] = vt_ok_of(Sx, a, b, th, table, cand, S["corr"], B.SEED + (seed % 100000) * 32 + it)
        if it == 0:
            ex0 = dict(extra); ex0["vt_err_ok"] = vok
            _, flow0, _ = B.frozen_cuts(Sx, a, b, R, ex0)
            first = dict(has_pairs=int((info["has1"] | info["has2"]).sum()), has_stars=int(info["has1"].sum() + info["has2"].sum()))
            if first_only:
                return None, None, flow0, first
        ok_now = np.zeros(n, bool); ok_now[cand] = vok[cand]
        passed[todo] = ok_now[todo]
        todo = todo[~ok_now[todo]]
        if len(todo) == 0:
            break
        n_redrawn += len(todo)
        sky.redraw(todo)
    Sx, a, b, third, info = sky.table()
    vfin = passed.copy()
    keep, flow, table = B.frozen_cuts(Sx, a, b, R, {"third": third, "AV_ok": AVok, "vt_err_ok": vfin})
    assert np.array_equal(keep, passed), "final cut replay differs from the conditioned decisions"
    cols = list(table)
    lines = [",".join(cols)]
    import io
    buf = io.StringIO(newline="")
    w = csv.writer(buf)
    w.writerow(cols)
    ki = np.flatnonzero(keep)
    for i in ki:
        w.writerow([table[cc][i] for cc in cols])
    out = dict(first=first, n_redrawn=int(n_redrawn), n_left_out=int(len(todo)), iters=it + 1,
               ruwe_max=info["ruwe_max"][ki], has_any=(info["has1"] | info["has2"])[ki], Mc=info["Mc"][ki],
               inv_any=(info["inv1"] | info["inv2"])[ki],
               Mt_table=(table["M1_msun"] + table["M2_msun"])[ki], sep=table["sep_kAU"][ki])
    return buf.getvalue(), ki, flow0, out


# ---------------------------------------------------------------- group statistics (stored per sky; compared later)
def group_medians(sep, Mt, ruwe_max, vt, edges):
    m = vt < W.VTCAP
    out = {"S": [], "nS": [], "M": [], "nM": [], "R": [], "nR": []}
    for lo, hi in SEP_EDGES:
        g = m & (sep >= lo) & (sep < hi)
        out["S"].append(float(np.median(vt[g])) if g.sum() >= 2 else float("nan")); out["nS"].append(int(g.sum()))
    for g in (Mt < edges["Mt_median"], Mt >= edges["Mt_median"]):
        g = g & m
        out["M"].append(float(np.median(vt[g])) if g.sum() >= 2 else float("nan")); out["nM"].append(int(g.sum()))
    t1, t2 = edges["ruwe_terciles"]
    for g in (ruwe_max < t1, (ruwe_max >= t1) & (ruwe_max < t2), ruwe_max >= t2):
        g = g & m
        out["R"].append(float(np.median(vt[g])) if g.sum() >= 2 else float("nan")); out["nR"].append(int(g.sum()))
    return out


def veto_rate(flow):
    """combined companion-veto removal (RUWE, ipd, RV, NSS, triple; mass excluded) from a copy flow list."""
    d = dict((nm, v) for nm, v in flow)
    r = (d["RUWE<1.4 both"] / d["2<s<30 kAU"]) * (d["ipd_frac_multi_peak<=2 both"] / d["RUWE<1.4 both"]) * \
        (d["RV screen"] / d["mass range"]) * (d["NSS screen"] / d["RV screen"]) * (d["triple search"] / d["NSS screen"])
    return 1.0 - r


REAL_FLOW = [["|b|>15", 268288], ["G<17 both", 124347], ["d<250", 104007], ["plx S/N>=40 both", 94624], ["plx consistency", 82920],
             ["2<s<30 kAU", 13141], ["RUWE<1.4 both", 9963], ["ipd_frac_multi_peak<=2 both", 9822], ["mass range", 9816],
             ["RV screen", 9543], ["NSS screen", 8951], ["triple search", 8932], ["R_chance<0.01", 8750], ["A_V<0.5", 7891],
             ["vtilde error", 7416]]


# ---------------------------------------------------------------- this lane's sets (FROZEN_CRITERIA.md section 5)
_POST = {}
DET = {}


def post():
    if not _POST:
        D = json.load(open(os.path.join(HERE, "tia2v_posterior_draws.json")))
        _POST.update(D)
        DET.update(p_miss_listed=float(D["p_miss_listed_fit_half"]), m0=list(D["m0_fit_half"]))
    return _POST


SCAN_F = {"SCAN1": 0.1, "SCAN2": 0.2, "SCAN3": 0.3, "SCAN5": 0.5}


def alpha_of(name):
    return 1.0 if name in ("PREDT", "P0T") else ALPHA_C


def population(name, k):
    """(pop dict or None, template or None, theta index or -1) for a set of the criteria."""
    D = post()
    params = D["params"]
    if name in ("P0C", "P0T"):
        return None, None, -1
    if name == "TB0c":
        return None, (1.10, "canonical"), -1
    if name == "TB0a":
        return None, (1.10, "alt"), -1
    if name == "FIXC":
        th, ii = D["mean"], -1
    else:
        ii = int(np.random.default_rng([20261205980, POPS[name], k]).integers(0, len(D["draws"])))
        th = D["draws"][ii]
    pop = {kk: float(v) for kk, v in zip(params, th)}
    pop["WU"] = D["W_U"]
    pop["f_inv"] = float(D["f_hi"]) if name == "HIC" else SCAN_F.get(name, 0.0)
    tmpl = (1.10, "canonical") if name == "TBPc" else ((1.10, "alt") if name == "TBPa" else None)
    return pop, tmpl, ii


def sky_path(name, k):
    return os.path.join(WORK, "skies", f"sky_{name}_{k:03d}.json")


def do_sky(name, k, S, pool, mods):
    """one sky of a set, written atomically to work/skies (resumable: an existing file is skipped). Returns the dict
    (callers that must stay blind never print it)."""
    path = sky_path(name, k)
    if os.path.exists(path):
        return json.load(open(path))
    os.makedirs(os.path.dirname(path), exist_ok=True)
    post()
    pop, tmpl, ii = population(name, k)
    seed = SEED0 + 1000 * POPS[name] + k
    txt, ki, flow0, out = run_sky(S, pool, pop, seed, tmpl, False)
    cpath = os.path.join(WORK, f"tmp_{name}_{k:03d}_{os.getpid()}.csv")
    with open(cpath, "w", newline="") as fh:
        fh.write(txt)
    fit, gN, vt = fit_csv(cpath, mods, np.random.default_rng([FIT_SEED, 7, POPS[name], k]))
    os.remove(cpath)
    grp = group_medians(out["sep"], out["Mt_table"], out["ruwe_max"], vt, S["edges"])
    comp = dict(share_pairs_with_companion=float(np.mean(out["has_any"])), mean_Mc=float(np.mean(out["Mc"])),
                share_pairs_with_invisible=float(np.mean(out["inv_any"])), first=out["first"])
    res = dict(pop=name, k=k, seed=seed, theta_index=ii, alpha=alpha_of(name), N=int(len(ki)), n_left_out=out["n_left_out"],
               n_redrawn=out["n_redrawn"], iters=out["iters"], fit=fit, grp=grp, flow0=flow0, veto0=veto_rate(flow0), comp=comp)
    jdump(res, path)
    return res


def load_pool(alpha):
    """DR4NZ1's orbit pool (DR4TIA1's seed) with e = u^(1 / (1 + alpha)) (alpha = 1: thermal, DR4NZ1's pool exactly; the
    same random streams as DR4EC1's orbit_pool_alpha)."""
    if alpha == 1.0:
        return nz.orbit_pool(nz.NPOOL, np.random.default_rng(Mk.POOL_SEED))
    n = nz.NPOOL
    rng = np.random.default_rng(Mk.POOL_SEED)
    e = rng.uniform(0, 1, n) ** (1.0 / (1.0 + alpha))
    Ma = rng.uniform(0, 2 * np.pi, n); E = Ma.copy()
    for _ in range(60):
        E -= (E - e * np.sin(E) - Ma) / (1 - e * np.cos(E))
    b_ = np.sqrt(1 - e ** 2)
    xo, yo = np.cos(E) - e, b_ * np.sin(E)
    Ed = 1 / (1 - e * np.cos(E))
    vxo, vyo = -np.sin(E) * Ed, b_ * np.cos(E) * Ed
    del E, Ed, Ma
    Om, w = rng.uniform(0, 2 * np.pi, n), rng.uniform(0, 2 * np.pi, n)
    ci = rng.uniform(-1, 1, n); si = np.sqrt(1 - ci ** 2)
    cO, sO, cw, sw = np.cos(Om), np.sin(Om), np.cos(w), np.sin(w)
    P = np.stack([cO * cw - ci * sO * sw, sO * cw + ci * cO * sw, si * sw])
    Q = np.stack([-cO * sw - ci * sO * cw, -sO * sw + ci * cO * cw, si * cw])
    r3 = xo * P + yo * Q
    v3 = vxo * P + vyo * Q
    del P, Q
    u = np.hypot(r3[0], r3[1])
    o = np.argsort(u)
    u = u[o]
    out = dict(u=u, vx=v3[0][o] * np.sqrt(u), vy=v3[1][o] * np.sqrt(u), phi=np.arctan2(r3[1], r3[0])[o], zl=r3[2][o])
    out["W"] = np.concatenate([[0.0], np.cumsum(u ** 0.6)])
    return out


def disk_free_gb():
    stv = os.statvfs(ROOT)
    return stv.f_bavail * stv.f_frsize / 1e9
