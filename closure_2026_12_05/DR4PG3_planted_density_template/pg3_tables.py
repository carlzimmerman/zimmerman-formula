#!/usr/bin/env python3
"""DR4PG3 node tables (criteria section 3.3).  Mock skies only: no data vtilde.
- check0: node 0 rebuilt from DR4PG1's D skies with this lane's code must equal DR4PG1's TN (DR4PG2's copy N_TN).
- zero:   DR4PG2's companion construction on its T skies 0-255 (A = 0 partner of the control variate), per sample.
- delta:  D2, per-pair per-state median paired shifts at the nodes (run also at the end of tmpl).
- tmpl:   per template, NA (n, NG, K, 3) and NCZ (n, NG + 1, K) for the no-companion state (node 0 = DR4PG2's N_TN / N_CZ),
          DS / DB (n NB, NG, K) and DSCZ / DBCZ (n NB, NG + 1, K), float16, = S_256(A_k) - S_256(0) (0 at node 0).
  caffeinate -i nice -n 17 python3 -I -B pg3_tables.py --stage check0|zero|tmpl [--tm TP6c]
POST HOC (the data velocities were seen by DR4PG1), information only. Registered label UNDECIDED on both footings.
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
"""
import sys
sys.dont_write_bytecode = True
import argparse, json, os, time
import numpy as np
from numpy.lib.format import open_memmap
from scipy.ndimage import gaussian_filter1d
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import pg3_lib as R  # noqa: E402
sys.path.pop(0)
Q, P = R.Q, R.P
NG, NB, DX = R.NG, R.NB, R.DX
BLK = 3000
lines = []


def out(s=""):
    print(s, flush=True); lines.append(s)


def hist_add(counts, x):
    """DR4PG1's hist_add: x (k, n) -> add bin counts per pair."""
    n = counts.shape[0]
    b = np.clip(np.floor((x - (P.X0 - P.DX / 2)) / P.DX).astype(np.int64), 0, P.NG - 1)
    flat = (np.arange(n)[None, :] * P.NG + b).ravel()
    counts += np.bincount(flat, minlength=n * P.NG).reshape(n, P.NG)


def n_tables(chunks, ix):
    """DR4PG1's construction: counts over every density sky, smooth_tables and cum_table."""
    n = len(ix); cN = np.zeros((n, NG), np.int64); K = 0
    for V in chunks:
        V = V[:, ix].astype(np.float64)
        hist_add(cN, np.log(np.maximum(V, 1e-30))); K += V.shape[0]
    d0, d1, d2 = P.smooth_tables(cN, K, P.HK / P.DX)
    return np.stack([d0, d1, d2], -1).astype(np.float32), P.cum_table(cN, K), K


def comp_tables(chunks, ix):
    """DR4PG2's stage_comp arithmetic (state split, RUWE bin, kernel h, shrinkage m = 16, unit mass below ln 6), value channel
    and cumulative table, for one sample from an iterable of (vt, code, rb) chunks."""
    nt = len(ix)
    H = {"S": np.zeros((nt * NB * NG,), np.int64), "B": np.zeros((nt * NB * NG,), np.int64)}
    cnt = np.zeros((nt, 4, NB), np.int64)
    K = 0
    for vt, code, rb in chunks:
        vt = vt[:, ix].astype(np.float64); code = code[:, ix].astype(np.int64); rb = rb[:, ix].astype(np.int64)
        K += vt.shape[0]
        ok = vt < Q.L.VTCAP
        x = np.log(np.maximum(vt, 1e-30))
        gb = np.clip(np.floor((x - (Q.X0 - DX / 2)) / DX).astype(np.int64), 0, NG - 1)
        pid = np.broadcast_to(np.arange(nt)[None, :], vt.shape)
        np.add.at(cnt, (pid[ok], code[ok], rb[ok]), 1)
        for cls, msk in (("S", ok & ((code == 1) | (code == 2))), ("B", ok & (code == 3))):
            flat = (pid[msk] * NB + rb[msk]) * NG + gb[msk]
            H[cls] += np.bincount(flat, minlength=nt * NB * NG)
    res = {}
    sig = Q.HK / DX
    below = Q.XGRID < Q.LN6
    for cls in ("S", "B"):
        Hc = H[cls].reshape(nt, NB, NG)
        dens = np.empty((nt, NB, NG), np.float32); czs = np.empty((nt, NB, NG + 1), np.float32)
        for i0 in range(0, nt, BLK):
            i1 = min(nt, i0 + BLK)
            h = Hc[i0:i1].astype(np.float64)
            ncell = h.sum(2); hall = h.sum(1); nall = hall.sum(1)
            sm0 = gaussian_filter1d(h, sig, axis=2, order=0, mode="constant", truncate=6.0) / DX
            sa0 = gaussian_filter1d(hall, sig, axis=1, order=0, mode="constant", truncate=6.0) / DX
            na = np.maximum(nall, 1.0)[:, None, None]
            den = (ncell + np.where(nall > 0, Q.SHRINK_M, 0.0)[:, None])[:, :, None]
            den = np.where(den > 0, den, 1.0)
            d0 = np.maximum((sm0 + Q.SHRINK_M * (sa0[:, None, :] / na)) / den, 0.0)
            mass = (d0 * below).sum(2) * DX
            mass = np.where(mass > 0, mass, 1.0)[:, :, None]
            dens[i0:i1] = (d0 / mass).astype(np.float32)
            cz = np.zeros((i1 - i0, NB, NG + 1))
            raw = h + Q.SHRINK_M * (hall[:, None, :] / na)
            cz[:, :, 1:] = np.cumsum(raw, 2) / den
            czs[i0:i1] = cz.astype(np.float32)
        res[cls] = dens; res[cls + "CZ"] = czs
    res["cnt"] = cnt; res["K"] = K
    return res


def zpath(t, name):
    return os.path.join(R.TAB, f"zero256_{t}_{name}.npy")


def stage_check0(cfg):
    o = 0
    TN = np.load(Q.tab("N_TN"), mmap_mode="r")
    worst = 0.0
    for t in R.TAGS:
        ix = cfg[t]["idx"]; nt = len(ix)
        chunks = (np.load(P.sky_path(t, "D", ch)) for ch in range(P.NSKY["D"] // P.CHUNK))
        tn, cz, K = n_tables(chunks, ix)
        ref = np.asarray(TN[o:o + nt])
        d = float(np.max(np.abs(tn - ref)) / np.max(np.abs(ref)))
        worst = max(worst, d)
        out(f"check0 {t}: node 0 rebuilt from DR4PG1's {K} D skies vs DR4PG1's TN: max |diff| / max |TN| = {d:.2e}")
        o += nt
    ok = worst <= 1e-5
    out(f"check0: {'PASS' if ok else 'FAIL'} (mark 1e-5)")
    return dict(check0_worst=worst, check0_pass=ok)


def stage_zero(cfg):
    summ = {}
    for t in R.TAGS:
        if os.path.exists(zpath(t, "cnt")):
            continue
        ix = cfg[t]["idx"]
        chunks = []
        for ch in range(R.NC_SKY // R.CHUNK):
            z = np.load(Q.sky_path(t, "T", ch))
            chunks.append((z["vt"], z["code"], z["rb"]))
        r = comp_tables(chunks, ix)
        for k in ("S", "B", "SCZ", "BCZ", "cnt"):
            tmp = zpath(t, k)[:-4] + ".tmp.npy"
            np.save(tmp, r[k]); os.replace(tmp, zpath(t, k))
        fr = r["cnt"].sum(2).sum(0) / r["cnt"].sum()
        out(f"zero {t}: DR4PG2's T skies 0-{r['K'] - 1}: state fractions (none / star 1 / star 2 / both) {np.round(fr, 4).tolist()}")
        summ[t] = fr.tolist()
    return summ


def stage_tmpl(cfg, tm):
    nodes = R.NODES[tm]; K = len(nodes); k0 = R.K0[tm]
    n = sum(len(cfg[t]["idx"]) for t in R.TAGS)
    names = {"NA": ((n, NG, K, 3), np.float32), "NCZ": ((n, NG + 1, K), np.float32), "DS": ((n * NB, NG, K), np.float16),
             "DB": ((n * NB, NG, K), np.float16), "DSCZ": ((n * NB, NG + 1, K), np.float16),
             "DBCZ": ((n * NB, NG + 1, K), np.float16)}
    if all(os.path.exists(R.tab(tm, k)) for k in names):
        return {}
    tmps = {k: R.tab(tm, k)[:-4] + ".tmp.npy" for k in names}
    mm = {k: open_memmap(tmps[k], mode="w+", dtype=dt, shape=shp) for k, (shp, dt) in names.items()}
    TN = np.load(Q.tab("N_TN"), mmap_mode="r"); CZN = np.load(Q.tab("N_CZ"), mmap_mode="r")
    for i0 in range(0, n, 4000):
        i1 = min(n, i0 + 4000)
        mm["NA"][i0:i1, :, k0, :] = TN[i0:i1]; mm["NCZ"][i0:i1, :, k0] = CZN[i0:i1]
        for k in ("DS", "DB", "DSCZ", "DBCZ"):
            mm[k][i0 * NB:i1 * NB, :, k0] = 0
    summ = {"state_frac": {}, "dmax": {}}
    o = 0
    for t in R.TAGS:
        ix = cfg[t]["idx"]; nt = len(ix)
        z0 = {k: np.load(zpath(t, k)) for k in ("S", "B", "SCZ", "BCZ", "cnt")}
        fr0 = z0["cnt"].sum(2).sum(0) / z0["cnt"].sum()
        for kn in range(K):
            if kn == k0:
                continue
            A = float(nodes[kn])
            chunks = (np.load(R.nsky_path(t, tm, kn, ch)) for ch in range(R.NN_SKY // R.CHUNK))
            tn, cz, KK = n_tables(chunks, ix)
            assert KK == R.NN_SKY
            mm["NA"][o:o + nt, :, kn, :] = tn; mm["NCZ"][o:o + nt, :, kn] = cz
            del tn, cz
            chunks = []
            for ch in range(R.NC_SKY // R.CHUNK):
                z = np.load(R.csky_path(t, tm, kn, ch))
                chunks.append((z["vt"], z["code"], z["rb"]))
            r = comp_tables(chunks, ix)
            for cls, key in (("S", "DS"), ("B", "DB"), ("SCZ", "DSCZ"), ("BCZ", "DBCZ")):
                dl = (r[cls] - z0[cls]).reshape(nt * NB, -1)
                mm[key][o * NB:(o + nt) * NB, :, kn] = dl.astype(np.float16)
                summ["dmax"][f"{t}_{key}_{A:g}"] = float(np.max(np.abs(dl)))
            fr = r["cnt"].sum(2).sum(0) / r["cnt"].sum()
            summ["state_frac"][f"{t}_{A:g}"] = fr.tolist()
            out(f"{tm} {t} node A = {A:+.3f}: no-companion table from {R.NN_SKY} skies; companion difference from {r['K']} skies; "
                f"state fractions {np.round(fr, 4).tolist()} (A = 0: {np.round(fr0, 4).tolist()}); max |Delta S| "
                f"{summ['dmax'][f'{t}_DS_{A:g}']:.3f}, |Delta B| {summ['dmax'][f'{t}_DB_{A:g}']:.3f}")
        o += nt
    for k in mm:
        mm[k].flush()
    del mm
    for k in names:
        os.replace(tmps[k], R.tab(tm, k))
    return summ


def stage_delta(cfg, tm):
    """D2: per pair, the median paired shift x(A_k) - x(0) by companion state over the 256 common-seed table skies, with
    shrinkage (m = 20) of delta_S toward delta_0 and of delta_B toward delta_S.  DEL (n, K, 3): delta_0, delta_S, delta_B;
    DELN (n, K, 3): matched draw counts."""
    if os.path.exists(R.tab(tm, "DEL")):
        return {}
    nodes = R.NODES[tm]; K = len(nodes); k0 = R.K0[tm]
    n = sum(len(cfg[t]["idx"]) for t in R.TAGS)
    DEL = np.zeros((n, K, 3)); CNT = np.zeros((n, K, 3), np.int64)
    summ = {}
    o = 0
    for t in R.TAGS:
        ix = cfg[t]["idx"]; nt = len(ix)
        z0 = [np.load(Q.sky_path(t, "T", ch)) for ch in range(R.NC_SKY // R.CHUNK)]
        v0 = np.concatenate([z["vt"] for z in z0])[:, ix].astype(np.float64)
        c0 = np.concatenate([z["code"] for z in z0])[:, ix]
        for kn in range(K):
            if kn == k0:
                continue
            zA = [np.load(R.csky_path(t, tm, kn, ch)) for ch in range(R.NC_SKY // R.CHUNK)]
            vA = np.concatenate([z["vt"] for z in zA])[:, ix].astype(np.float64)
            cA = np.concatenate([z["code"] for z in zA])[:, ix]
            ok = (v0 < Q.L.VTCAP) & (vA < Q.L.VTCAP) & (c0 == cA)
            dx = np.log(np.maximum(vA, 1e-30)) - np.log(np.maximum(v0, 1e-30))
            med, cnt = [], []
            for msk in (ok & (c0 == 0), ok & ((c0 == 1) | (c0 == 2)), ok & (c0 == 3)):
                cnt.append(msk.sum(0))
                with np.errstate(all="ignore"):
                    import warnings
                    with warnings.catch_warnings():
                        warnings.simplefilter("ignore")
                        m_ = np.nanmedian(np.where(msk, dx, np.nan), axis=0)
                med.append(np.where(cnt[-1] > 0, m_, 0.0))
            d0 = med[0]
            dS = (cnt[1] * med[1] + 20.0 * d0) / (cnt[1] + 20.0)
            dB = (cnt[2] * med[2] + 20.0 * dS) / (cnt[2] + 20.0)
            DEL[o:o + nt, kn] = np.stack([d0, dS, dB], 1)
            CNT[o:o + nt, kn] = np.stack(cnt, 1)
            A = float(nodes[kn])
            summ[f"{t}_{A:g}"] = dict(med_d0=float(np.median(d0)), med_dS=float(np.median(dS)), med_dB=float(np.median(dB)),
                                      med_cnt=[float(np.median(c)) for c in cnt])
            out(f"{tm} {t} node A = {A:+.3f}: median over pairs of delta_0 {np.median(d0):+.5f}, delta_S {np.median(dS):+.5f}, "
                f"delta_B {np.median(dB):+.5f}; matched draws per pair (median) none / one / both "
                f"{[int(np.median(c)) for c in cnt]}")
        o += nt
    for name, arr in (("DELN", CNT), ("DEL", DEL)):
        tmp = R.tab(tm, name)[:-4] + ".tmp.npy"
        np.save(tmp, arr); os.replace(tmp, R.tab(tm, name))
    return summ


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--stage", default="tmpl"); ap.add_argument("--tm", default="")
    a = ap.parse_args()
    os.makedirs(R.TAB, exist_ok=True)
    t0 = time.time(); c0 = time.process_time()
    out("DR4PG3 tables (mock skies only; no data vtilde). " + R.HDR)
    smp, cfg, edges = R.setup()
    summ = {}
    if a.stage == "check0":
        summ = stage_check0(cfg)
    elif a.stage == "zero":
        summ = stage_zero(cfg)
    elif a.stage == "tmpl":
        summ = stage_tmpl(cfg, a.tm)
        summ["delta"] = stage_delta(cfg, a.tm)
    elif a.stage == "delta":
        summ = stage_delta(cfg, a.tm)
    out(f"wall {time.time() - t0:.0f} s, cpu {time.process_time() - c0:.0f} s. " + R.HDR)
    tag = a.stage + (("_" + a.tm) if a.tm else "")
    fn = os.path.join(R.HERE, f"pg3_tables_{tag}.out")
    open(fn, "w").write("\n".join(lines) + "\n")
    json.dump(summ, open(fn[:-4] + ".json", "w"), indent=1, default=R.jdump)


if __name__ == "__main__":
    main()
