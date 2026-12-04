#!/usr/bin/env python3
"""OORT3D library: real-catalogue structure (counts, dates, q only), geometry, mock catalogues, handle statistics.

Design-and-forecast lane (FROZEN_CRITERIA.md). Information only; adopts nothing.

What this module reads from real files (FROZEN_CRITERIA.md section 1):
  CODE plain-text export: designation, arc1 (first observation), T, q, e, recip(a), drecip(a). The angular elements
  (columns omega, Omega, i) are never parsed. JPL table: through OORT1's parser and its barycentric 1/a proxy (H4 count).
No V, no direction and no handle statistic is computed on any real comet here or anywhere in this lane.
"""
import os, sys, re, hashlib
HERE = os.path.dirname(os.path.abspath(__file__))
OORT1 = os.path.join(HERE, "..", "OORT1_oort_cloud_efe_test")
sys.path.insert(0, OORT1)
import numpy as np
import oort1_common as C
import oort1_stats as S

ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
CODE_TXT = os.path.join(ROOT, "_external_data", "oort1_comets_code", "codec_results_original_preferred.txt")
JPL_JSON = os.path.join(ROOT, "_external_data", "oort1_comets", "sbdb_comets.json")

ELONG_MIN = 45.0          # deg, discovery attempts and the H2 reference
BCUT = 15.0               # deg, the handles' low-latitude cut
POOL_MAX = 60
KGAUSS = 0.01720209895
MU = KGAUSS ** 2          # au^3 / day^2
QBINS_STRAT = (0.0, 1.5, 3.0, 5.0, np.inf)
QBINS_TPL = (0.5, 2.0, 4.0, 6.0, 10.0 + 1e-9)


# ------------------------------------------------------------------ checksums (C4)
def sha256_file(p):
    return hashlib.sha256(open(p, "rb").read()).hexdigest()


def logged(tag):
    m = re.search(re.escape(tag) + r"\s+([0-9a-f]{64})", open(os.path.join(OORT1, "FETCH_LOG.md")).read())
    return m.group(1) if m else None


def manifest_ok(fn):
    want = None
    for line in open(os.path.join(OORT1, "runs", "MANIFEST.txt")):
        p = line.split()
        if len(p) >= 2 and p[1] == fn:
            want = p[0]
    d = np.load(os.path.join(OORT1, "runs", fn))
    h = hashlib.sha256()
    for k in sorted(d.files):
        h.update(k.encode()); h.update(d[k].tobytes())
    return want is not None and h.hexdigest() == want


# ------------------------------------------------------------------ dates
def jd_of_ymd(x):
    """YYYYMMDD(.ddd) (Gregorian) -> Julian date."""
    x = float(x)
    ymd = int(x); frac = x - ymd
    y, m, d = ymd // 10000, (ymd // 100) % 100, ymd % 100
    if m <= 2:
        y -= 1; m += 12
    A = y // 100; B = 2 - A + A // 4
    return int(365.25 * (y + 4716)) + int(30.6001 * (m + 1)) + d + B - 1524.5 + frac


# ------------------------------------------------------------------ real structure (no angles read)
def norm(d):
    return re.sub(r"\s+", "", d.split("(")[0].upper())


def base_of(n):
    return re.sub(r"-[A-Z]+$", "", n)


def read_code_structure():
    """Rows of the CODE export with designation, year, arc1, T, q, e, recip(a), drecip(a). Angles are NOT parsed."""
    if sha256_file(CODE_TXT) != logged("sha256-code-txt"):
        sys.exit("REFUSED: CODE export sha256 does not match OORT1 FETCH_LOG.md")
    rows, bad = [], 0
    for l in open(CODE_TXT, encoding="utf-8", errors="replace").read().split("\n")[1:]:
        if not l.strip() or l.lstrip().startswith("#"):
            continue
        t = l.split()
        if len(t) != 21:
            bad += 1; continue
        des = t[0] + " " + t[1]
        my = re.match(r"^[A-Z]/(\d{4})$", t[0])
        rows.append(dict(desig=des, n=norm(des), year=int(my.group(1)) if my else None, arc1=jd_of_ymd(t[4]),
                         T=jd_of_ymd(t[7]), q=float(t[8]), e=float(t[9]), inva=float(t[13]), dinva=float(t[20])))
    # fragments once (OORT1 A2 rule 2)
    groups = {}
    for r in rows:
        groups.setdefault(base_of(r["n"]), []).append(r)
    out = []
    for b, g in groups.items():
        g = sorted(g, key=lambda r: (r["n"] != b, r["n"]))
        out.append(g[0])
    for r in out:
        if -200.0 <= r["inva"] < 100.0 and r["dinva"] <= 20.0:
            r["cls"] = "N"
        elif r["inva"] >= 100.0 and r["dinva"] <= 20.0:
            r["cls"] = "O"
        else:
            r["cls"] = "X"
    return out, len(rows), bad


def era2(y):
    return 0 if y < 1998 else 1


def era3(y):
    return 0 if y < 1950 else (1 if y < 1998 else 2)


def qbin(q, edges=QBINS_STRAT):
    return np.clip(np.digitize(q, edges) - 1, 0, len(edges) - 2)


def slots_from_rows(rows):
    """Arrays the mocks keep: q, T, tau0 = arc1 - T, class, era (2 and 3), stratum id."""
    q = np.array([r["q"] for r in rows]); T = np.array([r["T"] for r in rows])
    tau0 = np.array([r["arc1"] for r in rows]) - T
    yr = np.array([r["year"] for r in rows])
    e2 = np.array([era2(y) for y in yr]); e3 = np.array([era3(y) for y in yr])
    cls = np.array([r["cls"] for r in rows])
    qb = qbin(q)
    strat = qb * 3 + e3
    pools = {}
    for s in np.unique(strat):
        m = strat == s
        if m.sum() < 10:
            pools[int(s)] = np.nonzero(qb == qb[m][0])[0]      # its q bin over all eras
        else:
            pools[int(s)] = np.nonzero(m)[0]
    return dict(q=q, T=T, tau0=tau0, year=yr, era=e2, era3=e3, cls=cls, strat=strat, pools=pools, n=len(q))


def jpl_old_slots(code_rows, info_lo=3e-4):
    """H4 control from the JPL table (FROZEN_CRITERIA section 2), via OORT1's parser and barycentric proxy."""
    import oort1_data as DJ
    if DJ.sha256(JPL_JSON) != DJ.logged_sha():
        sys.exit("REFUSED: JPL table sha256 does not match OORT1 FETCH_LOG.md")
    recs = DJ.parse(JPL_JSON)
    A = {k: np.array([r[k] for r in recs]) for k in ("epoch", "e", "q", "i", "om", "w", "tp", "arc", "cc")}
    pref = np.array([r["prefix"] for r in recs]); names = np.array([r["pdes"] for r in recs])
    frag = np.array([bool(re.search(r"-[A-Z]+$", n)) for n in names])
    m = (pref == "C") & ~frag & np.isfinite(A["e"]) & np.isfinite(A["q"]) & np.isfinite(A["tp"]) & np.isfinite(A["epoch"])
    m &= (A["q"] >= 0.1) & (np.nan_to_num(A["arc"], nan=0.0) >= 60) & ~(np.nan_to_num(A["cc"], nan=0.0) > 6)
    idx = np.nonzero(m)[0]
    xe, ve, fail = DJ.state_at_epoch(A["q"][idx], A["e"][idx], A["i"][idx], A["om"][idx], A["w"][idx], A["tp"][idx], A["epoch"][idx])
    ib, _ = DJ.bary_inva(xe, ve, A["epoch"][idx])
    code_names = {r["n"] for r in code_rows}
    code_base = {base_of(x) for x in code_names}
    out, n_info = [], 0
    for j, k in enumerate(idx):
        if fail[j]:
            continue
        nn = norm("C/" + names[k])
        if nn in code_names or base_of(nn) in code_base:
            continue
        if info_lo <= ib[j] < 2.9e-2:
            n_info += 1
        if 1e-3 <= ib[j] < 2.9e-2:
            my = re.match(r"^(\d{4})", names[k])
            out.append(dict(n=nn, q=float(A["q"][k]), T=float(A["tp"][k]), year=int(my.group(1)) if my else 2000,
                            inva=float(ib[j]) * 1e6))
    return out, n_info


# ------------------------------------------------------------------ geometry
R_ECL2EQ = C.R_ECL2EQ
R_GAL2EQ = C.R_EQ2GAL.T


def earth_ecl(jd):
    """Heliocentric Earth, ecliptic J2000 (au): low-precision solar formula, precessed by -1.397 deg / century."""
    n = np.asarray(jd, float) - 2451545.0
    L = np.radians(280.460 + 0.9856474 * n)
    g = np.radians(357.528 + 0.9856003 * n)
    lam = L + np.radians(1.915) * np.sin(g) + np.radians(0.020) * np.sin(2 * g) - np.radians(1.397) * n / 36525.0
    R = 1.00014 - 0.01671 * np.cos(g) - 0.00014 * np.cos(2 * g)
    return -np.stack([R * np.cos(lam), R * np.sin(lam), np.zeros_like(R)], -1)


def earth_gal(jd):
    return np.einsum("...j,kj->...k", earth_ecl(jd), C.R_ECL2GAL)


def comet_pos(p, t, q, tau):
    """Parabola of perihelion q (au), perihelion direction p, direction of motion t (Galactic unit vectors),
    tau days from perihelion (Barker). Broadcasts over trailing offsets: p, t (..., 3); q, tau (...)."""
    M = tau * np.sqrt(MU / (2.0 * q ** 3))
    Y = np.cbrt(1.5 * M + np.sqrt(2.25 * M * M + 1.0))
    D = Y - 1.0 / Y
    r = q * (1 + D * D)
    cn, sn = (1 - D * D) / (1 + D * D), 2 * D / (1 + D * D)
    return r[..., None] * (cn[..., None] * p + sn[..., None] * t)


def sky(p, t, q, T, tau):
    """Geocentric sky quantities at date T + tau: dict of b, l (deg), dec, ecliptic beta (deg), elongation (deg)."""
    X = comet_pos(p, t, q, tau)
    E = earth_gal(T + tau)
    g = X - E
    g = g / np.linalg.norm(g, axis=-1, keepdims=True)
    sun = -E / np.linalg.norm(E, axis=-1, keepdims=True)
    el = np.degrees(np.arccos(np.clip(np.sum(g * sun, -1), -1, 1)))
    b = np.degrees(np.arcsin(np.clip(g[..., 2], -1, 1)))
    l = np.degrees(np.arctan2(g[..., 1], g[..., 0])) % 360.0
    eq = np.einsum("...j,kj->...k", g, R_GAL2EQ)
    ec = np.einsum("...j,kj->...k", g, C.R_ECL2GAL.T)
    r = np.linalg.norm(X, axis=-1); R = np.linalg.norm(E, axis=-1)
    # elongation threshold (departure D-OORT3D-01): 45 deg, lowered to 0.8 x the largest elongation the comet can have
    # when it is inside the Earth's orbit (asin(r / R)), so a slot observed near a small perihelion stays reachable
    elmin = np.minimum(ELONG_MIN, 0.8 * np.degrees(np.arcsin(np.clip(r / R, 0, 1))))
    return dict(b=b, l=l, dec=np.degrees(np.arcsin(np.clip(eq[..., 2], -1, 1))),
                beta=np.degrees(np.arcsin(np.clip(ec[..., 2], -1, 1))), el=el, elok=el >= elmin)


# ------------------------------------------------------------------ templates conditional on q
class QTemplate:
    def __init__(self, fn):
        if not manifest_ok(fn):
            sys.exit(f"REFUSED: runs/{fn} does not match OORT1 runs/MANIFEST.txt")
        d = np.load(os.path.join(OORT1, "runs", fn))
        w = d["wres"] * d["jump"]
        m = w > 0
        self.aph, self.q, w = d["aph"][m], d["q"][m], w[m]
        qb = np.clip(np.digitize(self.q, QBINS_TPL) - 1, 0, len(QBINS_TPL) - 2)
        self.idx, self.cw = [], []
        for k in range(len(QBINS_TPL) - 1):
            ii = np.nonzero(qb == k)[0]
            cw = np.cumsum(w[ii]); cw /= cw[-1]
            self.idx.append(ii); self.cw.append(cw)
        self.name = fn

    def draw(self, qreal, rng):
        qb = np.clip(np.digitize(np.clip(qreal, 0.5, 10.0), QBINS_TPL) - 1, 0, len(QBINS_TPL) - 2)
        out = np.empty((len(qreal), 3))
        for k in range(len(QBINS_TPL) - 1):
            m = qb == k
            if m.any():
                j = np.searchsorted(self.cw[k], rng.uniform(size=m.sum()))
                out[m] = self.aph[self.idx[k][np.minimum(j, len(self.idx[k]) - 1)]]
        return out


def perp_unit(p, rng):
    u = C.random_unit(len(p), rng)
    t = u - np.sum(u * p, 1)[:, None] * p
    return t / np.linalg.norm(t, axis=1)[:, None]


# ------------------------------------------------------------------ mocks
def truth(kind, footing="canonical", c=None, fmem=None, w=15.0, p=0.0, r_ac=0.5, era_p=(1.0, 1.0), mech="M1",
          blind_k=0.0, fmem_split=None):
    """A mock truth. kind 'a' (class N erased, O isotropic) or 'b' (N Newton with c, O Newton with f_mem) or
    'e0' (erased, no plane hazard: N0e)."""
    return dict(kind=kind, footing=footing, c=(0.0 if kind != "b" else 0.41) if c is None else c,
                fmem=(0.70 if kind == "b" else 0.0) if fmem is None else fmem, w=w, p=p, r_ac=r_ac, era_p=era_p,
                mech=mech, blind_k=blind_k, fmem_split=fmem_split)


def _orient(sl, idx, tr, TPL, rng):
    """Aphelion directions for the slots idx under truth tr."""
    n = len(idx)
    q = sl["q"][idx]; cls = sl["cls"][idx]
    tN = TPL["newton"] if tr["kind"] == "b" else TPL["U_can" if tr["footing"] == "canonical" else "U_alt"]
    aph = C.random_unit(n, rng)
    u = rng.uniform(size=n)
    useN = (cls == "N") & (u >= tr["c"])
    useX = (cls == "X") & (u < 0.5)
    fm = np.full(n, tr["fmem"])
    if tr["fmem_split"] is not None and "inva" in sl:
        med, hi, lo = tr["fmem_split"]
        fm = np.where(sl["inva"][idx] < med, hi, lo)
    useO = (cls == "O") & (tr["kind"] == "b") & (u < fm)
    m = useN | useX
    if m.any():
        aph[m] = tN.draw(q[m], rng)
    if useO.any():
        aph[useO] = TPL["newton"].draw(q[useO], rng)
    return aph


def _passes(s, era, tr, rng):
    """Hazards at an attempted discovery position s (dict of arrays). Elongation, Galactic plane, Galactic-blind."""
    ok = s["elok"].copy()
    if tr["p"] > 0:
        pe = np.where(era == 0, tr["era_p"][0], tr["era_p"][1]) * tr["p"]
        side = np.where(np.cos(np.radians(s["l"])) > 0, 1.0, tr["r_ac"])
        loss = np.where(np.abs(s["b"]) < tr["w"], np.clip(pe * side, 0, 1), 0.0)
        ok &= rng.uniform(size=ok.shape) >= loss
    k = tr["blind_k"]
    if k > 0:
        a_dec = np.where(era == 0, min(0.6 * k, 0.95), min(0.25 * k, 0.95))
        a_ecl = np.where(era == 0, 0.6 * k, 0.3 * k)
        sdec, cb = np.sin(np.radians(s["dec"])), np.cos(np.radians(s["beta"]))
        sv = (1 + a_ecl * cb ** 2) * (1 + a_dec * sdec)
        sv = sv * np.where((era == 0) & (s["dec"] < -40), max(1 - 0.45 * k, 0.05), 1.0)
        ok &= rng.uniform(size=ok.shape) < sv / ((1 + a_ecl) * (1 + a_dec))
    return ok


FORCED = [0, 0]   # [slots filled without passing (departure D-OORT3D-02), slots in all mocks]


def mock(sl, tr, TPL, rng, max_iter=2000):
    """One mock catalogue on the real slots sl. Returns aph (n,3), p, t, recorded offset tau_rec."""
    n = sl["n"]
    aph = np.zeros((n, 3)); tt = np.zeros((n, 3)); tau_rec = sl["tau0"].copy()
    pending = np.arange(n)
    pre = np.zeros(n, bool); dsel = np.zeros(n)
    if tr["mech"] == "M1-pre":
        pre = rng.uniform(size=n) < 0.30
        dsel = np.where(pre, rng.uniform(30, 300, n), 0.0)
    for _ in range(max_iter):
        if len(pending) == 0:
            break
        a = _orient(sl, pending, tr, TPL, rng)
        p = -a
        t = perp_unit(p, rng)
        q, T, era = sl["q"][pending], sl["T"][pending], sl["era"][pending]
        if tr["mech"] == "M2":
            ts = sl["tau0"][pending] - 30.0 * rng.integers(0, 4, len(pending))
            done = np.zeros(len(pending), bool); rec = np.zeros(len(pending))
            for kk in range(4):
                tau = ts + 30.0 * kk
                s = sky(p, t, q, T, tau)
                ok = _passes(s, era, tr, rng) & ~done
                rec[ok] = tau[ok]; done |= ok
            ok = done
        else:
            tau = sl["tau0"][pending] + dsel[pending]
            s = sky(p, t, q, T, tau)
            ok = _passes(s, era, tr, rng)
            rec = sl["tau0"][pending]
        acc = pending[ok]
        aph[acc] = a[ok]; tt[acc] = t[ok]; tau_rec[acc] = rec[ok]
        last = (pending[~ok], a[~ok], t[~ok])
        pending = pending[~ok]
    FORCED[1] += n
    if len(pending):
        # departure D-OORT3D-02: a slot that cannot pass after max_iter draws (geometrically impossible under the
        # hazard, e.g. a comet seen a few degrees from the Sun while the Sun sits in the Galactic plane, p = 1) keeps
        # its last draw at its real offset; counted in FORCED
        i, a, t = last
        aph[i] = a; tt[i] = t; tau_rec[i] = sl["tau0"][i]
        FORCED[0] += len(i)
    return aph, -aph, tt, tau_rec


# ------------------------------------------------------------------ handle statistics (as a fourth run computes them)
def pool_index(sl, tau_rec, rng):
    """For each comet, up to POOL_MAX first-observation offsets of other comets of its stratum."""
    n = sl["n"]
    P = np.zeros((n, POOL_MAX)); M = np.zeros((n, POOL_MAX), bool)
    for s in np.unique(sl["strat"]):
        mem = np.nonzero(sl["strat"] == s)[0]
        pool = sl["pools"][int(s)]
        for i in mem:
            oth = pool[pool != i]
            k = min(POOL_MAX, len(oth))
            ch = rng.choice(oth, size=k, replace=False)
            P[i, :k] = tau_rec[ch]; M[i, :k] = True
    return P, M


def disc_stats(sl, p, t, tau_rec, rng):
    """H2, H2m, H3d from discovery positions."""
    s0 = sky(p, t, sl["q"], sl["T"], tau_rec)
    P, M = pool_index(sl, tau_rec, rng)
    sp = sky(p[:, None, :], t[:, None, :], sl["q"][:, None] * np.ones_like(P), sl["T"][:, None] + 0 * P, P)
    valid = M & sp["elok"]
    validm = valid & (np.abs(sp["dec"] - s0["dec"][:, None]) <= 20) & (np.abs(sp["beta"] - s0["beta"][:, None]) <= 20)
    low = np.abs(sp["b"]) < BCUT
    cen = np.cos(np.radians(sp["l"])) > 0
    low0 = np.abs(s0["b"]) < BCUT
    cen0 = np.cos(np.radians(s0["l"])) > 0
    out = {}
    for tag, V in (("H2", valid), ("H2m", validm)):
        nv = V.sum(1); use = nv > 0
        pi = np.where(use, (low & V).sum(1) / np.maximum(nv, 1), 0.0)
        O = np.sum(low0 & use); E = pi[use].sum(); Var = np.sum(pi[use] * (1 - pi[use]))
        out[tag] = ((O - E) / E, np.sqrt(Var) / E) if E > 0 else (np.nan, np.nan)
        out[tag + "_n"] = int(use.sum())
        if tag == "H2":
            d = {}
            for side, cm, c0 in (("C", cen, cen0), ("A", ~cen, ~cen0)):
                ps = np.where(use, (low & cm & V).sum(1) / np.maximum(nv, 1), 0.0)
                Os = np.sum(low0 & c0 & use); Es = ps[use].sum(); Vs = np.sum(ps[use] * (1 - ps[use]))
                d[side] = (Os, Es, Vs)
            (OC, EC, VC), (OA, EA, VA) = d["C"], d["A"]
            out["H3d"] = ((OC - EC) / EC - (OA - EA) / EA, np.sqrt(VC / EC ** 2 + VA / EA ** 2))
    return out


def vstat(aph):
    if len(aph) < 3:
        return np.nan, np.nan
    V, _, se = S.V_stat(aph)
    return float(V), float(se)


def aph_stats(sl, aph):
    out = {}
    lo = np.abs(aph[:, 2]) < np.sin(np.radians(BCUT))
    cen = aph[:, 0] > 0
    nC, nA = np.sum(lo & cen), np.sum(lo & ~cen)
    T3 = (nC - nA) / (nC + nA)
    out["H3a"] = (T3, np.sqrt((1 - T3 ** 2) / (nC + nA)))
    mN = sl["cls"] == "N"
    V1, s1 = vstat(aph[mN & (sl["era"] == 0)])
    V2, s2 = vstat(aph[mN & (sl["era"] == 1)])
    out["H1"] = (V2 - V1, np.sqrt(s1 ** 2 + s2 ** 2))
    out["V_N"] = vstat(aph[mN])
    out["V_O"] = vstat(aph[sl["cls"] == "O"])
    return out


def ctrl_stats(slc, aph):
    """H4a, H4b on the union control slots slc (all class O)."""
    V, s = vstat(aph)
    med = np.median(slc["inva"])
    hiA = slc["inva"] < med                         # small 1/a = large a
    V1, s1 = vstat(aph[hiA]); V2, s2 = vstat(aph[~hiA])
    return {"H4a": (V, s), "H4b": (V1 - V2, np.sqrt(s1 ** 2 + s2 ** 2))}
