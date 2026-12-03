"""DR4FR1 shared helpers (POST HOC, information only; FROZEN_CRITERIA.md, committed alone first as 20c996ee28).
Signed bright-minus-faint proper-motion differences with perspective terms removed, the magnitude classes, the constant /
rotation / glide fits with sandwich errors, sign flips.  Read-only use of the repository's catalogues and extracts.
kappa = 1/2 and 5.41 FITTED; footings never pooled; Rule 6 stays ADOPTED; adopts nothing.
No line here says data confirm, support or rule out a theory."""
import sys
sys.dont_write_bytecode = True
import csv, hashlib, math, os
import numpy as np
from scipy.stats import chi2 as CHI2, norm

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
WB = os.path.join(ROOT, "real_research/data/widebinaries")
EXT_U = os.path.join(WB, "dr4_extract")
EXT_V = os.path.join(WB, "dr4cs1_shell/side/real_research/data/widebinaries/dr4_extract")
CAT_U = os.path.join(WB, "dr4_extract_bulk/sx1/sx1_sample_U.csv")
WORK = os.environ.get("FR1_WORK", "")
SHA_V = "f1e214a6aaa8221a1621f4629e2184fb207a02c422473bdb0d4349fa330060a3"
K474 = 4.74047
GNEWT, MSUN, AU = 6.674e-11, 1.989e30, 1.495978707e11
VSUN, V_ASYM = (11.1, 12.24, 7.25), 8.0          # DR4CS1's velocity model (mean only)
NCP_GAL = (122.93192, 27.12825)
IV_EDGES = (11.0, 13.0, 16.0)
SCAN = [12.0 + 0.25 * j for j in range(9)]
FLIP_SEED, NFLIP = 20261241, 200
HDR = "kappa = 1/2 and 5.41 FITTED; footings never pooled; Rule 6 stays ADOPTED; adopts nothing. No line here says data confirm, support or rule out a theory."


def rel(p):
    return os.path.relpath(p, ROOT)


def sha256(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for blk in iter(lambda: f.read(1 << 20), b""):
            h.update(blk)
    return h.hexdigest()


def cat_path(sample):
    if sample == "U":
        return CAT_U
    p = os.path.join(WORK, "ux1_sample_V.csv")
    assert sha256(p) == SHA_V, "sample V copy does not match DR4UX1's committed sha256"
    return p


def stars_for(ext, sid1, sid2, fields=("ra", "dec", "pmra", "pmdec", "pmra_error", "pmdec_error", "phot_g_mean_mag",
                                         "radial_velocity", "parallax")):
    S = np.load(os.path.join(ext, "stage_A.npz"))
    sid = S["source_id"]; o = np.argsort(sid)
    out = {}
    for t, x in (("1", sid1), ("2", sid2)):
        k = o[np.searchsorted(sid[o], x)]
        assert np.all(sid[k] == x), "star missing from the extract"
        for f in fields:
            out[f + t] = np.asarray(S[f][k], float)
    return out


def load_sample(sample):
    """sample U or V: catalogue columns + per-star fields."""
    p = cat_path(sample)
    rows = list(csv.DictReader(open(p)))
    c = {k: np.array([float(r[k]) for r in rows]) for k in ("sep_kAU", "v_perp_kms", "M1_msun", "M2_msun", "d_pc", "l_gal", "b_gal", "pa_deg")}
    c["source_id1"] = np.array([int(r["source_id1"]) for r in rows]); c["source_id2"] = np.array([int(r["source_id2"]) for r in rows])
    st = stars_for(EXT_U if sample == "U" else EXT_V, c["source_id1"], c["source_id2"])
    return c, st


def _ehat(ra, dec):
    a, d = np.radians(ra), np.radians(dec)
    r = np.stack([np.cos(d) * np.cos(a), np.cos(d) * np.sin(a), np.sin(d)], -1)
    ea = np.stack([-np.sin(a), np.cos(a), np.zeros_like(a)], -1)
    ed = np.stack([-np.sin(d) * np.cos(a), -np.sin(d) * np.sin(a), np.cos(d)], -1)
    return r, ea, ed


def vr_model(l_deg, b_deg):
    l, b = np.radians(l_deg), np.radians(b_deg)
    r = np.stack([np.cos(b) * np.cos(l), np.cos(b) * np.sin(l), np.sin(b)], -1)
    V = np.array([-VSUN[0], -VSUN[1] - V_ASYM, -VSUN[2]])
    return np.sum(r * V[None, :], 1)


def signed(c, st):
    """bright-minus-faint differences (mas/yr), perspective removed; errors; weights; positions (pair midpoint); K1 check."""
    g1, g2 = st["phot_g_mean_mag1"], st["phot_g_mean_mag2"]
    one_b = g1 <= g2
    pick = lambda f: (np.where(one_b, st[f + "1"], st[f + "2"]), np.where(one_b, st[f + "2"], st[f + "1"]))
    raB, raF = pick("ra"); deB, deF = pick("dec")
    paB, paF = pick("pmra"); pdB, pdF = pick("pmdec")
    eaB, eaF = pick("pmra_error"); edB, edF = pick("pmdec_error")
    gB, gF = pick("phot_g_mean_mag")
    d = c["d_pc"]
    raw_a, raw_d = paB - paF, pdB - pdF
    vchk = K474 * np.hypot(raw_a, raw_d) * d / 1000
    k1 = float(np.max(np.abs(vchk / c["v_perp_kms"] - 1)))
    # perspective: common space velocity from the mean proper motion at the midpoint, the distance and the radial velocity
    rB, eaBv, edBv = _ehat(raB, deB)
    rF, eaFv, edFv = _ehat(raF, deF)
    r0 = rB + rF; r0 /= np.linalg.norm(r0, axis=1, keepdims=True)
    e0a = np.cross(np.array([0.0, 0.0, 1.0]), r0); e0a /= np.linalg.norm(e0a, axis=1, keepdims=True)
    e0d = np.cross(r0, e0a)
    # mean pm expressed as a 3D tangent vector at each star, averaged and projected to the midpoint basis
    t3 = 0.5 * ((paB[:, None] * eaBv + pdB[:, None] * edBv) + (paF[:, None] * eaFv + pdF[:, None] * edFv))
    ma, md = np.sum(t3 * e0a, 1), np.sum(t3 * e0d, 1)
    rv1, rv2 = st["radial_velocity1"], st["radial_velocity2"]
    has = np.isfinite(rv1) | np.isfinite(rv2)
    vr = np.where(np.isfinite(rv1) & np.isfinite(rv2), 0.5 * (rv1 + rv2), np.where(np.isfinite(rv1), rv1, rv2))
    vr = np.where(has, vr, vr_model(c["l_gal"], c["b_gal"]))
    kd = K474 * d / 1000
    V = kd[:, None] * (ma[:, None] * e0a + md[:, None] * e0d) + vr[:, None] * r0
    pBa, pBd = np.sum(V * eaBv, 1) / kd, np.sum(V * edBv, 1) / kd
    pFa, pFd = np.sum(V * eaFv, 1) / kd, np.sum(V * edFv, 1) / kd
    pers_a, pers_d = pBa - pFa, pBd - pFd
    da, dd = raw_a - pers_a, raw_d - pers_d
    err = np.sqrt(0.5 * (eaB ** 2 + eaF ** 2 + edB ** 2 + edF ** 2))
    vc = np.sqrt(GNEWT * (c["M1_msun"] + c["M2_msun"]) * MSUN / (c["sep_kAU"] * 1e3 * AU)) / 1e3
    s_orb = 0.6 * vc / kd
    w = 1.0 / (err ** 2 + s_orb ** 2)
    ra0 = np.degrees(np.arctan2(r0[:, 1], r0[:, 0])) % 360; de0 = np.degrees(np.arcsin(np.clip(r0[:, 2], -1, 1)))
    sgn12 = np.where(one_b, 1.0, -1.0)     # (B - F) = sgn12 * (star1 - star2)
    return dict(da=da, dd=dd, raw_a=raw_a, raw_d=raw_d, pers_a=pers_a, pers_d=pers_d, w=w, err=err, ra=ra0, dec=de0,
                gB=gB, gF=gF, d=d, sk=c["sep_kAU"], k1=k1, has_rv=has, sgn12=sgn12, kd=kd)


def interval(g):
    return np.digitize(g, IV_EDGES)


def classes(gB, gF):
    iB, iF = interval(gB), interval(gF)
    M = {}
    for j in range(4):
        M[f"SS{j}"] = (iB == j) & (iF == j)
    for B in IV_EDGES:
        M[f"X{int(B)}"] = (gB < B) & (gF >= B)
    M["STRADDLE"] = iB != iF
    M["SAME"] = iB == iF
    M["notX13"] = ~M["X13"]
    for i in range(4):
        for j in range(i + 1, 4):
            M[f"I{i}I{j}"] = (iB == i) & (iF == j)
    return M


# ---------------------------------------------------------------- design matrices (rows: alpha*, delta per pair)
def design(ra, dec, kind):
    a, d = np.radians(ra), np.radians(dec)
    sa, ca, sd, cd = np.sin(a), np.cos(a), np.sin(d), np.cos(d)
    n = len(a)
    if kind == "const":
        Xa = np.stack([np.ones(n), np.zeros(n)], -1); Xd = np.stack([np.zeros(n), np.ones(n)], -1)
    elif kind == "rot":      # Delta(B - F) = -(omega x r)
        Xa = -np.stack([-sd * ca, -sd * sa, cd], -1); Xd = -np.stack([sa, -ca, np.zeros(n)], -1)
    elif kind == "rotglide":
        Ra = -np.stack([-sd * ca, -sd * sa, cd], -1); Rd = -np.stack([sa, -ca, np.zeros(n)], -1)
        Ga = np.stack([-sa, ca, np.zeros(n)], -1); Gd = np.stack([-sd * ca, -sd * sa, cd], -1)
        Xa = np.concatenate([Ra, Ga], 1); Xd = np.concatenate([Rd, Gd], 1)
    else:
        raise ValueError(kind)
    return Xa, Xd


def field(ra, dec, omega):
    Xa, Xd = design(ra, dec, "rot")
    omega = np.asarray(omega, float)
    return np.sum(Xa * omega[None, :], 1), np.sum(Xd * omega[None, :], 1)


def prep(D, m, kind):
    Xa, Xd = design(D["ra"][m], D["dec"][m], kind)
    w = D["w"][m]
    g = (Xa * (w * D["da"][m])[:, None] + Xd * (w * D["dd"][m])[:, None])          # per-pair X^T W y
    Hm = np.einsum("ni,nj->nij", Xa * w[:, None], Xa) + np.einsum("ni,nj->nij", Xd * w[:, None], Xd)
    return g, Hm


def solve(g, Hm, s=None):
    A = Hm.sum(0)
    Ai = np.linalg.inv(A)
    gs = g if s is None else g * s[:, None]
    beta = Ai @ gs.sum(0)
    q = gs - np.einsum("nij,j->ni", Hm, beta)
    C = Ai @ (q.T @ q) @ Ai
    chi2 = float(beta @ np.linalg.solve(C, beta))
    return beta, C, chi2


def sig_eq(chi2, k, infl=1.0):
    p = float(CHI2.sf(chi2 / max(1.0, infl), k))
    return float(norm.isf(max(p, 1e-300) / 2)), p


def fit_class(D, m, kind, nflip=NFLIP, seed=FLIP_SEED, y=None):
    """WLS fit, sandwich covariance, flips; y = optional (da, dd) replacement (twins)."""
    if y is not None:
        D = dict(D); D["da"], D["dd"] = y
    g, Hm = prep(D, m, kind)
    beta, C, chi2 = solve(g, Hm)
    k = len(beta)
    fl = []
    if nflip:
        rng = np.random.default_rng(seed)
        for _ in range(nflip):
            s = rng.choice([-1.0, 1.0], len(g))
            fl.append(solve(g, Hm, s)[2])
    fl = np.array(fl)
    mf = float(fl.mean()) if nflip else float(k)
    sg, p = sig_eq(chi2, k, mf / k)
    pe = float((np.sum(fl >= chi2) + 1) / (len(fl) + 1)) if nflip else float("nan")
    return dict(n=int(m.sum()), beta=beta.tolist(), err=np.sqrt(np.diag(C)).tolist(), chi2=chi2, k=k, flip_mean=mf,
                sigma=sg, p=p, p_flip=pe, size=float(np.linalg.norm(beta[:3])) if kind != "const" else float(np.linalg.norm(beta)))


def kms(size, d):
    return K474 * size * d / 1000
