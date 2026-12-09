#!/usr/bin/env python3
"""RAW2 build: raw DR4 rows (R0) -> candidate edges on the real sky and nine shifted skies (one search on the loosest
star list; every configuration is a subset) -> per-configuration pair sets (isolation, cluster rule, domain, mass cut)
-> work/build.npz and the id list for the R1 covariance fetch.

python3 -I -B raw2_build.py <path to stage_A_nss0.npz>
Pass 1 (no work/nss_flags.npz yet): writes work/edge_ids.npy (every star of an exact edge, real and shifted) and stops.
Pass 2: reads the fetched NSS flags (D3) and builds every configuration.
"""
import hashlib
import json
import os
import sys
import time
import multiprocessing as mp

import numpy as np
from sklearn.neighbors import BallTree

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import raw2_lib as L  # noqa: E402

WORK = os.path.join(HERE, "work")
os.makedirs(WORK, exist_ok=True)
SHA_R0 = "2bc0ea726dd7da275c4eecc3091913e7496abf46cf4f72815e7babf64c916e4e"
SHIFT_PAS = [0, 45, 90, 135, 180, 225, 270, 315, 22.5]      # the ninth is the controls' own chance sky
CONFIGS = {
    "primary": dict(snr=40, ruwe=1.4, ipd=True, nss=True),
    "F7": dict(snr=40, ruwe=1.2, ipd=True, nss=True),
    "F8": dict(snr=40, ruwe=2.0, ipd=True, nss=True),
    "F9": dict(snr=40, ruwe=1.4, ipd=True, nss=False),
    "F12": dict(snr=20, ruwe=1.4, ipd=True, nss=True),
    "F13": dict(snr=40, ruwe=1.4, ipd=False, nss=True),
}
_G = {}


def sha256(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for blk in iter(lambda: f.read(1 << 22), b""):
            h.update(blk)
    return h.hexdigest()


def _search_chunk(args):
    ch, pa = args
    S, idx, tree = _G["S"], _G["idx"], _G["tree"]
    ra, dec, w = S["ra"][idx[ch]], S["dec"][idx[ch]], S["parallax"][idx[ch]]
    if pa is not None:
        p = np.radians(pa)
        dec_s = np.clip(dec + 0.5 * np.cos(p), -89.999, 89.999)
        ra_s = (ra + 0.5 * np.sin(p) / np.cos(np.radians(dec))) % 360
    else:
        ra_s, dec_s = ra, dec
    thmax = 50_000.0 / L.PC_AU * w / 1000.0
    inds = tree.query_radius(np.vstack([np.radians(dec_s), np.radians(ra_s)]).T, r=thmax)
    lens = np.array([len(x) for x in inds])
    if lens.sum() == 0:
        return [np.zeros(0, np.int64)] * 2 + [np.zeros(0)] * 2
    I = np.repeat(np.arange(len(ch)), lens)
    J = np.concatenate(inds)
    gi, gj = idx[ch][I], idx[J]
    m = gi != gj
    if pa is None:
        m &= gi < gj
    I, gi, gj = I[m], gi[m], gj[m]
    if pa is not None:   # D2: a shifted star must not re-find its own real neighbours
        th0 = L.ang_sep_rad(S["ra"][gi], S["dec"][gi], S["ra"][gj], S["dec"][gj])
        m = th0 > 50_000.0 / L.PC_AU * S["parallax"][gi] / 1000.0
        I, gi, gj = I[m], gi[m], gj[m]
    # cheap prefilter: depth-aware parallax test and a generous proper-motion bound
    wi, wj = S["parallax"][gi], S["parallax"][gj]
    sw = np.hypot(S["parallax_error"][gi], S["parallax_error"][gj])
    th = L.ang_sep_rad(ra_s[I], dec_s[I], S["ra"][gj], S["dec"][gj])
    d = 1000.0 / np.maximum(wi, 1e-3)
    s_pc = d * th
    ok = np.abs(wi - wj) < 3 * sw + wi ** 2 * 3 * s_pc / 1000.0 * 1.2 + 1e-3
    dmu = np.hypot(S["pmra"][gi] - S["pmra"][gj], S["pmdec"][gi] - S["pmdec"][gj])
    vcmax = np.sqrt(L.G_SI * 4.31 * L.MSUN / np.maximum(s_pc * L.PC_AU * L.AU, 1.0)) / 1e3
    mu_sys = np.hypot(S["pmra"][gi], S["pmdec"][gi])
    smu = np.sqrt(S["pmra_error"][gi] ** 2 + S["pmra_error"][gj] ** 2 + S["pmdec_error"][gi] ** 2
                  + S["pmdec_error"][gj] ** 2)
    ok &= dmu < 10 * vcmax / (L.K474 * d) + mu_sys * th * 1.5 + 200.0 * th / (L.K474 * d) + 5 * smu
    return gi[ok], gj[ok], ra_s[I][ok], dec_s[I][ok]


def search(S, idx, pa, nproc=4):
    tree = BallTree(np.vstack([np.radians(S["dec"][idx]), np.radians(S["ra"][idx])]).T, leaf_size=40,
                    metric="haversine")
    _G.update(S=S, idx=idx, tree=tree)
    chunks = [(c, pa) for c in np.array_split(np.arange(len(idx)), 200)]
    with mp.get_context("fork").Pool(nproc) as pool:
        res = pool.map(_search_chunk, chunks)
    return tuple(np.concatenate([r[k] for r in res]) for k in range(4))


def exact_edges(S, gi, gj, ra_i, dec_i, shifted):
    """Exact candidate-edge test (2.5 + D1). For the real sky the brighter star is put first. For shifted skies the
    shifted star (gi, at ra_i/dec_i) is kept as given, partner gj unshifted."""
    if shifted:
        Q = L.pair_quantities(S, gj, gi, ra_b=ra_i, dec_b=dec_i)
        a, b = gj, gi
    else:
        sw = S["phot_g_mean_mag"][gi] > S["phot_g_mean_mag"][gj]
        a, b = np.where(sw, gj, gi), np.where(sw, gi, gj)
        Q = L.pair_quantities(S, a, b)
    sv = np.sqrt((S["pmra_error"][a].astype(float) ** 2 + S["pmra_error"][b].astype(float) ** 2
                  + S["pmdec_error"][a].astype(float) ** 2 + S["pmdec_error"][b].astype(float) ** 2) / 2)
    svt = L.K474 * Q["d"] * sv / Q["vc"]
    keep = (Q["s_au"] < 50_000.0) & L.depth_ok(Q["dw"], Q["sdw"], Q["w"], Q["s_au"]) & (Q["vt"] < 6.0 + 3 * svt)
    return a[keep], b[keep], (ra_i[keep] if shifted else None), (dec_i[keep] if shifted else None)


def _cluster_chunk(k):
    S, tree, a, b = _G["S"], _G["treeR0"], _G["ca"], _G["cb"]
    out = np.zeros(len(k), int)
    w = S["parallax"][a[k]]
    inds = tree.query_radius(np.vstack([np.radians(S["dec"][a[k]]), np.radians(S["ra"][a[k]])]).T, r=3.0 * w / 1000.0)
    for t, js in enumerate(inds):
        i = k[t]
        js = js[(js != a[i]) & (js != b[i])]
        if not len(js):
            continue
        wk = w[t]
        ok = np.abs(S["parallax"][js] - wk) < 3 * np.hypot(S["parallax_error"][js], S["parallax_error"][a[i]]) \
            + wk ** 2 * 3.0 / 1000.0
        dpm = np.hypot(S["pmra"][js] - S["pmra"][a[i]], S["pmdec"][js] - S["pmdec"][a[i]])
        ok &= L.K474 * (1000.0 / wk) * dpm < 3.0
        out[t] = int(ok.sum())
    return out


def cluster_counts(S, a, b, nproc=4):
    _G.update(ca=a, cb=b)
    with mp.get_context("fork").Pool(nproc) as pool:
        res = pool.map(_cluster_chunk, np.array_split(np.arange(len(a)), 100))
    return np.concatenate(res)


def main():
    t0 = time.time()
    p_r0 = sys.argv[1]
    sha = sha256(p_r0)
    assert sha == SHA_R0, "R0 sha256 mismatch"
    Z = np.load(p_r0)
    S = {k: Z[k] for k in Z.files}
    nssf = os.path.join(WORK, "nss_flags.npz")
    have_nss = os.path.exists(nssf)
    if have_nss:
        Fz = np.load(nssf)
        nss_ids = Fz["source_id"][Fz["non_single_star"] > 0]
    else:
        nss_ids = np.zeros(0, np.int64)
    print(f"R0 {len(S['source_id']):,} rows, sha ok; NSS-flagged ids {len(nss_ids):,} (pass {2 if have_nss else 1})",
          flush=True)
    # loosest star list; per-config flags
    loose = L.star_mask(S, snr=20, ruwe=2.0, ipd=False, nss=False)
    flags = {}
    for c, kw in CONFIGS.items():
        flags[c] = np.zeros(len(S["source_id"]), bool)
        flags[c][L.star_mask(S, nss_ids=nss_ids, **kw)] = True
    print(f"loose star list {len(loose):,}; " + ", ".join(f"{c} {flags[c].sum():,}" for c in CONFIGS), flush=True)
    _G["S"] = S
    _G["treeR0"] = BallTree(np.vstack([np.radians(S["dec"]), np.radians(S["ra"])]).T, leaf_size=40,
                            metric="haversine")
    out = {}
    report = {"R0_sha256": sha, "configs": {}, "shifted_pas": SHIFT_PAS}
    # real sky
    gi, gj, ri, di = search(S, loose, None)
    print(f"[real] prefilter edges {len(gi):,} ({time.time()-t0:.0f}s)", flush=True)
    a, b, _, _ = exact_edges(S, gi, gj, ri, di, False)
    print(f"[real] exact edges {len(a):,}", flush=True)
    if not have_nss:
        ids = [S["source_id"][a], S["source_id"][b]]
        for pa in SHIFT_PAS:
            g1, g2, r1, d1 = search(S, loose, pa)
            x, y, _, _ = exact_edges(S, g1, g2, r1, d1, True)
            ids += [S["source_id"][x], S["source_id"][y]]
        ids = np.unique(np.concatenate(ids))
        np.save(os.path.join(WORK, "edge_ids.npy"), ids)
        print(f"pass 1: {len(ids):,} edge stars written; fetch NSS flags and correlations, then rerun", flush=True)
        return
    for c in CONFIGS:
        m = flags[c][a] & flags[c][b]
        ca, cb = a[m], b[m]
        iso = L.isolate(ca, cb)
        ca, cb = ca[iso], cb[iso]
        Q = L.pair_quantities(S, ca, cb)
        dom = (Q["s_au"] >= 1000) & (Q["s_au"] < 30000) & (Q["M"] > 0.464) & (Q["M"] < 4.31)
        ca, cb = ca[dom], cb[dom]
        ncl = cluster_counts(S, ca, cb)
        keep = ncl < 3
        out[f"{c}_a"], out[f"{c}_b"] = ca[keep], cb[keep]
        Q = L.pair_quantities(S, ca[keep], cb[keep])
        n2 = int(((Q["s_au"] >= 2000) & (Q["s_au"] < 30000)).sum())
        n1 = int((Q["s_au"] < 2000).sum())
        report["configs"][c] = dict(edges=int(m.sum()), isolated=int(iso.sum()), domain=int(dom.sum()),
                                    cluster_dropped=int((~keep).sum()), G2_pairs=n2, P1_pairs=n1)
        print(f"[real] {c}: {report['configs'][c]}", flush=True)
    # shifted skies
    for k, pa in enumerate(SHIFT_PAS):
        gi, gj, ri, di = search(S, loose, pa)
        a, b, ra_s, dec_s = exact_edges(S, gi, gj, ri, di, True)
        for c in CONFIGS:
            m = flags[c][a] & flags[c][b]
            Q = L.pair_quantities(S, a[m], b[m], ra_b=ra_s[m], dec_b=dec_s[m])
            dom = (Q["s_au"] >= 1000) & (Q["s_au"] < 30000) & (Q["M"] > 0.464) & (Q["M"] < 4.31)
            sel = np.nonzero(m)[0][dom]
            out[f"{c}_sh{k}_a"], out[f"{c}_sh{k}_b"] = a[sel], b[sel]
            out[f"{c}_sh{k}_ra"], out[f"{c}_sh{k}_dec"] = ra_s[sel], dec_s[sel]
            report["configs"][c][f"shift{k}"] = int(len(sel))
        print(f"[shift {pa}] exact edges {len(a):,}; primary in domain {report['configs']['primary'][f'shift{k}']}"
              f" ({time.time()-t0:.0f}s)", flush=True)
    # ids for the R1 fetch: every star of every configuration's real pairs
    ids = np.unique(np.concatenate([S["source_id"][out[f"{c}_{x}"]] for c in CONFIGS for x in "ab"]))
    np.save(os.path.join(WORK, "r1_ids.npy"), ids)
    np.savez_compressed(os.path.join(WORK, "build.npz"), **out)
    report["r1_ids"] = int(len(ids))
    report["seconds"] = round(time.time() - t0, 1)
    json.dump(report, open(os.path.join(HERE, "raw2_build.json"), "w"), indent=1)
    print(f"R1 ids {len(ids):,}; done in {time.time()-t0:.0f}s", flush=True)


if __name__ == "__main__":
    main()
