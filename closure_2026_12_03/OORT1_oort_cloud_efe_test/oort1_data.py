#!/usr/bin/env python3
"""OORT1 step F: the frozen test on the one fetched catalogue (JPL SBDB query API JSON).

Untrusted input: parsed with json only (run with python3 -I); nothing in it is executed; text
fields are used only as identifiers.  The file's sha256 must equal the one in FETCH_LOG.md, or
the run refuses (the mutated-orbit twin checks that refusal on a one-character mutation).

Usage: oort1_data.py CATALOGUE_JSON [--twin-mutate]
"""
import os, sys, json, hashlib, re
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import numpy as np
import oort1_common as C
import oort1_stats as S

J2000 = 2451545.0
# giant planets, circular coplanar mean orbits (PROVISIONAL, from memory): a [AU], L(J2000) [deg],
# mean motion [deg/day], mass [Msun]
PLANETS = [(5.2026, 34.396, 0.0830853, 9.5479e-4), (9.5549, 49.954, 0.0334442, 2.8588e-4),
           (19.218, 313.232, 0.0117258, 4.366e-5), (30.110, 304.880, 0.0059810, 5.151e-5)]
# frozen cuts (FROZEN_CRITERIA.md section 3)
E_MIN, Q_MIN, INVA_LO, INVA_HI, ARC_MIN, CC_MAX = 0.98, 3.0, -2e-4, 1e-4, 60.0, 6


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def logged_sha():
    t = open(os.path.join(HERE, "FETCH_LOG.md")).read()
    m = re.search(r"sha256[^0-9a-f]*([0-9a-f]{64})", t)
    return m.group(1) if m else None


def fnum(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return np.nan


def parse(path):
    d = json.load(open(path))
    fields = d["fields"]
    rows = d["data"]
    col = {f: i for i, f in enumerate(fields)}
    get = lambda r, f: r[col[f]] if f in col else None
    recs = []
    for r in rows:
        recs.append(dict(name=str(get(r, "full_name")).strip()[:60], pdes=str(get(r, "pdes"))[:40],
                         prefix=str(get(r, "prefix")), epoch=fnum(get(r, "epoch")), e=fnum(get(r, "e")),
                         q=fnum(get(r, "q")), i=fnum(get(r, "i")), om=fnum(get(r, "om")), w=fnum(get(r, "w")),
                         tp=fnum(get(r, "tp")), arc=fnum(get(r, "data_arc")), nobs=fnum(get(r, "n_obs_used")),
                         cc=fnum(get(r, "condition_code"))))
    return recs


def state_at_epoch(q, e, i, om, w, tp, epoch):
    """Heliocentric ecliptic state at epoch from perihelion elements (universal Kepler drift)."""
    P = C.perihelion_dir_ecl(i, om, w)
    # velocity direction at perihelion: Q = h_hat x P
    ii, O = np.radians(i), np.radians(om)
    h = np.stack([np.sin(O) * np.sin(ii), -np.cos(O) * np.sin(ii), np.cos(ii)], -1)
    Qv = np.cross(h, P)
    vq = np.sqrt(C.GM * (1 + e) / q)
    x = P * q[:, None]
    v = Qv * vq[:, None]
    dt = (epoch - tp) / 365.25
    xe, ve, fail = C.kepler_drift(x, v, dt)
    return xe, ve, fail


def bary_inva(xe, ve, epoch):
    Rs = np.zeros_like(xe)
    Vs = np.zeros_like(ve)
    msum = 0.0
    for a, L0, n, m in PLANETS:
        L = np.radians(L0 + n * (epoch - J2000))
        rp = np.stack([a * np.cos(L), a * np.sin(L), np.zeros_like(L)], -1)
        vc = np.sqrt(C.GM * (1 + m) / a)
        vp = np.stack([-vc * np.sin(L), vc * np.cos(L), np.zeros_like(L)], -1)
        Rs -= m * rp
        Vs -= m * vp
        msum += m
    Rs /= (1 + msum)
    Vs /= (1 + msum)
    xb, vb = xe + Rs, ve + Vs
    rb = np.linalg.norm(xb, axis=1)
    return 2.0 / rb - np.einsum("ij,ij->i", vb, vb) / (C.GM * (1 + msum)), 2.0 / np.linalg.norm(xe, axis=1) - np.einsum("ij,ij->i", ve, ve) / C.GM


def main(path, mutate=False):
    if mutate:
        raw = open(path, "rb").read()
        k = raw.find(b'"0.9')
        raw = raw[:k + 3] + (b"8" if raw[k + 3:k + 4] != b"8" else b"7") + raw[k + 4:]
        tmp = os.path.join(os.path.dirname(path), "mutated_copy.json")
        open(tmp, "wb").write(raw)
        ok = sha256(tmp) == logged_sha()
        os.remove(tmp)
        print(f"TWIN mutated orbit: sha256 matches log? {ok} -> {'FAIL (not caught)' if ok else 'PASS (caught; run refused)'}")
        return
    sh = sha256(path)
    if sh != logged_sha():
        sys.exit(f"REFUSED: sha256 {sh} does not match FETCH_LOG.md")
    recs = parse(path)
    n0 = len(recs)
    A = {k: np.array([r[k] for r in recs]) for k in ("epoch", "e", "q", "i", "om", "w", "tp", "arc", "nobs", "cc")}
    pref = np.array([r["prefix"] for r in recs])
    names = np.array([r["pdes"] for r in recs])
    frag = np.array([bool(re.search(r"-[A-Z]+$", n)) for n in names])
    base = (pref == "C") & ~frag & np.isfinite(A["e"]) & np.isfinite(A["q"]) & np.isfinite(A["tp"]) & np.isfinite(A["epoch"])
    cut = {"rows": int(n0), "prefix C, not a fragment, elements present": int(base.sum())}
    m = base & (A["e"] >= E_MIN)
    cut[f"e >= {E_MIN}"] = int(m.sum())
    m &= A["q"] >= Q_MIN
    cut[f"q >= {Q_MIN} AU"] = int(m.sum())
    m &= np.nan_to_num(A["arc"], nan=0.0) >= ARC_MIN
    cut[f"data arc >= {ARC_MIN:.0f} d"] = int(m.sum())
    m &= ~(np.nan_to_num(A["cc"], nan=0.0) > CC_MAX)
    cut[f"condition code <= {CC_MAX} (or absent)"] = int(m.sum())
    idx = np.nonzero(m)[0]
    xe, ve, fail = state_at_epoch(A["q"][idx], A["e"][idx], A["i"][idx], A["om"][idx], A["w"][idx], A["tp"][idx], A["epoch"][idx])
    ib, ih = bary_inva(xe, ve, A["epoch"][idx])
    keep = (~fail) & (ib >= INVA_LO) & (ib < INVA_HI)
    cut[f"barycentric 1/a in [{INVA_LO:g}, {INVA_HI:g})"] = int(keep.sum())
    sel = idx[keep]
    # aphelion directions, two independent paths
    p1 = C.perihelion_dir_ecl(A["i"][sel], A["om"][sel], A["w"][sel])
    p2 = C.perihelion_dir_ecl_rot(A["i"][sel], A["om"][sel], A["w"][sel])
    dmax = float(np.abs(p1 - p2).max()) if len(sel) else 0.0
    assert dmax < 1e-12, "direction paths disagree"
    aph = -np.einsum("ij,kj->ik", p1, C.R_ECL2GAL)
    N = len(aph)
    res = dict(cuts=cut, N=N, direction_two_path_maxdiff=dmax, sha256=sh)
    # power gate at this N (frozen procedure: 1000 unscreened mocks per footing, seed 20261204)
    tpl = {k: S.load_template(os.path.join(HERE, "runs", f), k) for k, f in
           [("newton", "tpl_newton.npz"), ("U_can", "tpl_unscreened_canonical.npz"), ("U_alt", "tpl_unscreened_alt.npz"),
            ("S_can", "tpl_slight_canonical.npz"), ("S_alt", "tpl_slight_alt.npz")]}
    rng = np.random.default_rng(20261204)
    power = {}
    for fo, U in (("canonical", "U_can"), ("alt", "U_alt")):
        s3 = []
        for _ in range(1000):
            a = S.mock(tpl[U], N, rng)
            V, _, se = S.V_stat(a)
            s3.append((V - (1 - S.C_MAX) * S.V_pred(tpl["newton"], a)) / se <= -3)
        power[fo] = float(np.mean(s3))
    res["power_seen3"] = power
    V, s_iso, s_emp = S.V_stat(aph)
    VN = S.V_pred(tpl["newton"], aph)
    preds = {k: float(S.V_pred(t, aph)) for k, t in tpl.items()}
    res.update(V=float(V), sigma=float(s_emp), sigma_iso=float(s_iso), predictions=preds,
               newton_band=[float((1 - S.C_MAX) * VN), float(VN)])
    words = {}
    for fo, U, Sl in (("canonical", "U_can", "S_can"), ("alt", "U_alt", "S_alt")):
        wd, dU, dNlo, dNhi = S.word(V, s_emp, VN, preds[U], power_ok=power[fo] >= 0.5)
        words[fo] = dict(word=wd, d_unscreened=float(dU), d_newton_floor=float(dNlo), d_newton_top=float(dNhi),
                         d_slight=float((V - preds[Sl]) / s_emp), d_formB=float(dNhi))
    res["words"] = words
    eh, es = S.eta_fit(aph, tpl["newton"])
    eU = np.mean([S.eta_fit(S.mock(tpl["U_can"], N, rng), tpl["newton"])[0] for _ in range(100)])
    res["second_path_eta"] = dict(eta=float(eh), sigma=float(es), eta_newton_band=[1 - S.C_MAX, 1.0], eta_unscreened_can_mock_mean=float(eU))
    G, sG = S.G_stat(aph)
    res["info_G_gc_axis_index"] = dict(G=float(G), sigma=float(sG), pred={k: float(np.mean([S.G_stat(S.mock(t, N, rng))[0] for _ in range(50)])) for k, t in tpl.items()})
    l, b = C.lb_of(aph)
    hb = np.histogram(np.abs(np.sin(np.radians(b))), bins=6, range=(0, 1))[0]
    res["info_abs_sinb_counts"] = hb.tolist()
    res["info_bary_inva_quantiles_1e5"] = (np.percentile(ib[keep], [5, 25, 50, 75, 95]) * 1e5).round(2).tolist() if N else []
    res["info_frac_bary_inva_negative"] = float(np.mean(ib[keep] < 0)) if N else None
    res["info_helio_minus_bary_inva_median_abs_1e5"] = float(np.median(np.abs(ih - ib)) * 1e5) if len(ib) else None
    json.dump(res, open(os.path.join(HERE, "oort1_data_result.json"), "w"), indent=1)
    print(json.dumps(res, indent=1))


if __name__ == "__main__":
    main(sys.argv[1], mutate="--twin-mutate" in sys.argv)
