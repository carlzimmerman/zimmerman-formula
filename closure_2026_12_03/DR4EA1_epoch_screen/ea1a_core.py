"""DR4EA1 phase A core: parse DataLink EPOCH_ASTROMETRY (DATAMODEL_GAIA, ECSV) and fit the AL series (draft section 1).

Per transit: AF1-AF9 entries (array index 1..9; index 0 is the SM entry, never used) with used_by_agis_al true and finite
values. w_k = inverse-variance mean of centroid_pos_al over those entries, sigma_k from centroid_pos_error_al combined the
same way (no excess noise added), theta_k = mean scan_pos_angle of the entries, t_k = mean obs_time_tcb of the entries
+ obs_time_bary_corr (the Romer delay, ESA eq. 4.141), in Julian years from J2017.5. parallax_factor_al = f_w.
Model (ESA eq. 4.144): w = s a + c d + t s mu_a + t c mu_d + f_w plx [5p] + t^2/2 (s g_a + c g_d) [7p] + t^3/6 (s j_a + c j_d) [9p]
with s = sin(theta), c = cos(theta). D1 = chi2_5 - chi2_7, D2 = chi2_7 - chi2_9, D3 = chi2_9 with nu = N - 9.
A star with fewer than 20 usable transits is NOT EVALUABLE.
"""
import csv, gzip, io, json, math
import numpy as np

NS_PER_YR = 365.25 * 86400e9
T_REF_NS = 7.5 * NS_PER_YR                 # J2017.5 - J2010.0
MIN_TRANSITS = 20
SWAP_SIN_COS = False                       # twin T3 (code mutation) sets this True


def _arr(s, dtype=float):
    if s is None or s == "":
        return None
    s = s.replace("null", "NaN")
    if dtype is bool:
        return np.array(json.loads(s.replace("NaN", "false")), dtype=bool)
    return np.array(json.loads(s), dtype=np.float64)


def _f(s):
    try:
        return float(s)
    except (TypeError, ValueError):
        return float("nan")


def parse_ecsv(text):
    """ECSV text -> {source_id: dict of per-transit arrays}. Rows of one source may be anywhere in the file."""
    lines = (ln for ln in io.StringIO(text) if not ln.startswith("#"))
    rd = csv.reader(lines)
    head = next(rd)
    ix = {k: i for i, k in enumerate(head)}
    need = ["source_id", "obs_time_tcb", "obs_time_bary_corr", "scan_pos_angle", "parallax_factor_al",
            "centroid_pos_al", "centroid_pos_error_al", "used_by_agis_al"]
    for k in need:
        if k not in ix:
            raise ValueError(f"column {k} missing")
    acc = {}
    for row in rd:
        if not row:
            continue
        sid = int(row[ix["source_id"]])
        tt = _arr(row[ix["obs_time_tcb"]]); th = _arr(row[ix["scan_pos_angle"]])
        w = _arr(row[ix["centroid_pos_al"]]); e = _arr(row[ix["centroid_pos_error_al"]])
        u = _arr(row[ix["used_by_agis_al"]], bool)
        rec = acc.setdefault(sid, {"t": [], "w": [], "s": [], "th": [], "fw": [], "nused": [], "n_rows": 0,
                                   "mp": 0, "bl": 0, "exn": float("nan"), "ra0": float("nan"), "dec0": float("nan")})
        rec["n_rows"] += 1
        if "multipeak" in ix and row[ix["multipeak"]].lower() == "true":
            rec["mp"] += 1
        if "blended" in ix and row[ix["blended"]].lower() == "true":
            rec["bl"] += 1
        if "agis_source_excess_noise" in ix:
            rec["exn"] = _f(row[ix["agis_source_excess_noise"]])
        if "ra0" in ix:
            rec["ra0"], rec["dec0"] = _f(row[ix["ra0"]]), _f(row[ix["dec0"]])
        if tt is None or w is None or e is None or u is None or th is None or len(w) < 10:
            continue
        sel = np.zeros(len(w), bool)
        sel[1:10] = True                                   # AF1..AF9 only
        sel &= u[:len(w)] if len(u) >= len(w) else np.pad(u, (0, len(w) - len(u)))
        sel &= np.isfinite(w) & np.isfinite(e) & (e > 0) & np.isfinite(tt) & np.isfinite(th)
        if not sel.any():
            continue
        iv = 1.0 / e[sel] ** 2
        wk = np.sum(w[sel] * iv) / np.sum(iv)
        sk = 1.0 / math.sqrt(np.sum(iv))
        bc = _f(row[ix["obs_time_bary_corr"]])
        tk = (np.mean(tt[sel]) + (bc if np.isfinite(bc) else 0.0) - T_REF_NS) / NS_PER_YR
        rec["t"].append(tk); rec["w"].append(wk); rec["s"].append(sk)
        rec["th"].append(np.radians(np.mean(th[sel]))); rec["fw"].append(_f(row[ix["parallax_factor_al"]]))
        rec["nused"].append(int(sel.sum()))
    out = {}
    for sid, r in acc.items():
        o = np.argsort(r["t"]) if r["t"] else np.zeros(0, int)
        out[sid] = {k: np.asarray(r[k], dtype=np.float64)[o] for k in ("t", "w", "s", "th", "fw")}
        out[sid]["nused"] = np.asarray(r["nused"], dtype=np.int16)[o]
        for k in ("n_rows", "mp", "bl", "exn", "ra0", "dec0"):
            out[sid][k] = r[k]
    return out


def read_batch(path):
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as f:
        return parse_ecsv(f.read())


def design(t, th, fw, npar):
    s, c = np.sin(th), np.cos(th)
    if SWAP_SIN_COS:
        s, c = c, s
    cols = [s, c, t * s, t * c, fw]
    if npar >= 7:
        cols += [0.5 * t ** 2 * s, 0.5 * t ** 2 * c]
    if npar >= 9:
        cols += [t ** 3 / 6 * s, t ** 3 / 6 * c]
    return np.vstack(cols).T


def wls(A, y, sig):
    Aw = A / sig[:, None]; yw = y / sig
    q, r = np.linalg.qr(Aw)
    beta = np.linalg.solve(r, q.T @ yw)
    res = yw - Aw @ beta
    rinv = np.linalg.inv(r)
    cov = rinv @ rinv.T
    return beta, float(res @ res), cov


def scan_strength_k2(th):
    """|mean exp(2 i theta)| over the transits (the k = 2 scan-direction strength, from the star's own epoch rows)."""
    return float(abs(np.mean(np.exp(2j * th)))) if len(th) else float("nan")


def fit_star(d, w=None, t=None):
    """Returns a dict with 5p parameters (a, d, pmra, pmdec, plx) and errors, chi2_5/7/9, D1-D3, nu, the 7p g and its
    covariance. NOT EVALUABLE (ok = False) below MIN_TRANSITS usable transits."""
    t = d["t"] if t is None else t
    w = d["w"] if w is None else w
    n = len(t)
    out = {"n_tr": n, "ok": n >= MIN_TRANSITS}
    if not out["ok"]:
        return out
    sig, th, fw = d["s"], d["th"], d["fw"]
    b5, c5, cov5 = wls(design(t, th, fw, 5), w, sig)
    b7, c7, cov7 = wls(design(t, th, fw, 7), w, sig)
    b9, c9, _ = wls(design(t, th, fw, 9), w, sig)
    out.update(a=b5[0], d=b5[1], pmra=b5[2], pmdec=b5[3], plx=b5[4],
               e_pmra=math.sqrt(cov5[2, 2]), e_pmdec=math.sqrt(cov5[3, 3]), e_plx=math.sqrt(cov5[4, 4]),
               chi2_5=c5, chi2_7=c7, chi2_9=c9, D1=c5 - c7, D2=c7 - c9, D3=c9, nu=n - 9,
               ga=b7[5], gd=b7[6], e_ga=math.sqrt(cov7[5, 5]), e_gd=math.sqrt(cov7[6, 6]),
               k2s=scan_strength_k2(th))
    return out


def ledger_update(path, kind, nbytes, what=None):
    """Add bytes to the lane's transfer ledger under an exclusive file lock (fetch, NSS and A4 readers share it).
    kind: 'datalink_bytes' or 'bulk_bytes'. Returns the ledger after the update."""
    import fcntl, os, time
    lock = open(str(path) + ".lock", "a")
    try:
        fcntl.flock(lock, fcntl.LOCK_EX)
        L = json.loads(open(path).read()) if os.path.exists(path) else {"bulk_bytes": 0, "datalink_bytes": 0, "events": []}
        L[kind] = L.get(kind, 0) + int(nbytes)
        if what:
            L["events"].append({"utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()), "what": what, "bytes": int(nbytes)})
        tmp = str(path) + ".tmp"
        with open(tmp, "w") as f:
            f.write(json.dumps(L, indent=1))
        os.replace(tmp, path)
        return L
    finally:
        fcntl.flock(lock, fcntl.LOCK_UN); lock.close()
