#!/usr/bin/env python3
"""DR4PG2 per-pair tables (criteria section 3).  Mock skies only: no data vtilde.
- N_TN, N_CZ, I: DR4PG1's Newton tables for U then V (copied into one memory-mappable file each; DR4PG1's files untouched).
- aj: frac(M_j) x st_j per star (st_j: dynamically allowed companion, a < s / 3, central shape).
- counts (n, 4 states, NB bins): passing table-sky draws with vtilde < 6 per state (none, star 1, star 2, both) and RUWE bin.
- S_T / B_T (n, NB, NG, 3): density of x (and its first two derivatives) for one-star / both-star companion states in each
  RUWE bin, kernel h = 0.12, shrunk toward the pair's all-bin density of that state with m = 16 pseudo-draws, unit mass
  below ln 6; S_CZ / B_CZ: the matching unsmoothed cumulative tables.
- b_<T>: the score-matched template response from 1,024 paired skies (DR4PG1's density skies and this lane's PT skies).
  caffeinate -i nice -n 17 python3 -I -B pg2_tables.py [--stage all|n|comp|b]
POST HOC, information only.  kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
"""
import sys
sys.dont_write_bytecode = True
import argparse, json, os, time
import numpy as np
from numpy.lib.format import open_memmap
from scipy.ndimage import gaussian_filter1d
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import pg2_lib as Q  # noqa: E402
import pg2_skies as SK  # noqa: E402
sys.path.pop(0)
P = Q.P
NG, NB, DX = Q.NG, Q.NB, Q.DX
lines = []
BLK = 3000


def out(s=""):
    print(s, flush=True); lines.append(s)


def atomic_save(name, arr):
    tmp = Q.tab(name)[:-4] + ".tmp.npy"
    np.save(tmp, arr); os.replace(tmp, Q.tab(name))


def stage_n(cfg):
    if os.path.exists(Q.tab("aj")):
        return
    n = sum(len(cfg[t]["idx"]) for t in Q.TAGS)
    for name, shp in (("N_TN", (n, NG, 3)), ("N_CZ", (n, NG + 1))):
        tmp = Q.tab(name)[:-4] + ".tmp.npy"
        mm = open_memmap(tmp, mode="w+", dtype=np.float32, shape=shp)
        o = 0
        for t in Q.TAGS:
            src = np.load(P.tab_path(t, "TN" if name == "N_TN" else "CZN"), mmap_mode="r")
            mm[o:o + src.shape[0]] = src; o += src.shape[0]
        mm.flush(); del mm
        os.replace(tmp, Q.tab(name))
    atomic_save("I", np.concatenate([np.load(P.tab_path(t, "I")) for t in Q.TAGS]))
    aj = []
    for t in Q.TAGS:
        c = cfg[t]["GLs"]["c"]; ix = cfg[t]["idx"]
        s_au = c["sep_kAU"][ix] * 1e3
        a = [Q.frac1(c[k][ix]) * Q.stab(c[k][ix], s_au) for k in ("M1_msun", "M2_msun")]
        aj.append(np.stack(a, 1))
    aj = np.concatenate(aj)
    atomic_save("aj", aj)
    out(f"N tables copied (n = {n:,d}); a_j = frac x st: median {np.median(aj):.3f}, 10/90 % "
        f"{np.round(np.percentile(aj, [10, 90]), 3).tolist()}")


def stage_comp(cfg):
    if os.path.exists(Q.tab("counts")):
        return
    n = sum(len(cfg[t]["idx"]) for t in Q.TAGS)
    tmps = {}
    mms = {}
    for name, shp in (("S_T", (n, NB, NG, 3)), ("B_T", (n, NB, NG, 3)), ("S_CZ", (n, NB, NG + 1)), ("B_CZ", (n, NB, NG + 1))):
        tmps[name] = Q.tab(name)[:-4] + ".tmp.npy"
        mms[name] = open_memmap(tmps[name], mode="w+", dtype=np.float32, shape=shp)
    counts = np.zeros((n, 4, NB), np.int64)
    sig = Q.HK / DX
    below = Q.XGRID < Q.LN6
    o = 0
    summ = {}
    for t in Q.TAGS:
        ix = cfg[t]["idx"]; nt = len(ix)
        H = {"S": np.zeros((nt * NB * NG,), np.int32), "B": np.zeros((nt * NB * NG,), np.int32)}
        cnt = np.zeros((nt, 4, NB), np.int64)
        K = Q.NSKY["T"]
        for ch in range(K // Q.CHUNK):
            z = np.load(Q.sky_path(t, "T", ch))
            vt = z["vt"][:, ix].astype(np.float64); code = z["code"][:, ix].astype(np.int64); rb = z["rb"][:, ix].astype(np.int64)
            ok = vt < Q.L.VTCAP
            x = np.log(np.maximum(vt, 1e-30))
            gb = np.clip(np.floor((x - (Q.X0 - DX / 2)) / DX).astype(np.int64), 0, NG - 1)
            pid = np.broadcast_to(np.arange(nt)[None, :], vt.shape)
            np.add.at(cnt, (pid[ok], code[ok], rb[ok]), 1)
            for cls, msk in (("S", ok & ((code == 1) | (code == 2))), ("B", ok & (code == 3))):
                flat = (pid[msk] * NB + rb[msk]) * NG + gb[msk]
                H[cls] += np.bincount(flat, minlength=nt * NB * NG).astype(np.int32)
        counts[o:o + nt] = cnt
        for cls in ("S", "B"):
            Hc = H[cls].reshape(nt, NB, NG)
            for i0 in range(0, nt, BLK):
                i1 = min(nt, i0 + BLK)
                h = Hc[i0:i1].astype(np.float64)                        # (m, NB, NG)
                ncell = h.sum(2)                                         # (m, NB)
                hall = h.sum(1)                                          # (m, NG)
                nall = hall.sum(1)                                       # (m,)
                sm = [gaussian_filter1d(h, sig, axis=2, order=k, mode="constant", truncate=6.0) / DX ** (k + 1)
                      for k in range(3)]
                sa = [gaussian_filter1d(hall, sig, axis=1, order=k, mode="constant", truncate=6.0) / DX ** (k + 1)
                      for k in range(3)]
                na = np.maximum(nall, 1.0)[:, None, None]
                den = (ncell + np.where(nall > 0, Q.SHRINK_M, 0.0)[:, None])[:, :, None]
                den = np.where(den > 0, den, 1.0)
                dd = [(sm[k] + Q.SHRINK_M * (sa[k][:, None, :] / na)) / den for k in range(3)]
                dd[0] = np.maximum(dd[0], 0.0)
                mass = (dd[0] * below).sum(2) * DX
                mass = np.where(mass > 0, mass, 1.0)[:, :, None]
                arr = np.stack([dd[k] / mass for k in range(3)], -1).astype(np.float32)
                mms[cls + "_T"][o + i0:o + i1] = arr
                cz = np.zeros((i1 - i0, NB, NG + 1))
                raw = h + Q.SHRINK_M * (hall[:, None, :] / na)
                cz[:, :, 1:] = np.cumsum(raw, 2) / den
                mms[cls + "_CZ"][o + i0:o + i1] = cz.astype(np.float32)
        frs = cnt.sum(2).sum(0) / max(cnt.sum(), 1)
        binfr = cnt.sum(1).sum(0) / max(cnt.sum(), 1)
        summ[t] = dict(state_frac=frs.tolist(), bin_frac=binfr.tolist(), draws_per_pair=float(cnt.sum() / nt))
        out(f"{t}: table skies {K}, passing draws with vtilde < 6 per pair {cnt.sum() / nt:.0f}; state fractions (none / star 1 / "
            f"star 2 / both) {np.round(frs, 3).tolist()} at f = {Q.F_T}; RUWE-bin fractions {np.round(binfr, 3).tolist()}")
        cS = cnt[:, 1:3].sum(1); cB = cnt[:, 3]
        out(f"   one-star draws per pair and bin: median {np.median(cS, 0).tolist()}; both-star {np.median(cB, 0).tolist()}")
        o += nt
    for name, mm in mms.items():
        mm.flush()
    del mms
    for name in tmps:
        os.replace(tmps[name], Q.tab(name))
    atomic_save("counts", counts)
    return summ


def stage_b(cfg):
    if all(os.path.exists(Q.tab("b_" + tm)) for tm in Q.TM):
        return
    res = {}
    TN = np.load(Q.tab("N_TN"), mmap_mode="r")
    o = 0
    num = {tm: [] for tm in Q.TM}; den = {tm: [] for tm in Q.TM}; nuse = {tm: [] for tm in Q.TM}
    for t in Q.TAGS:
        ix = cfg[t]["idx"]; nt = len(ix)
        rows = np.arange(o, o + nt)
        E = Q.HK * np.random.default_rng([Q.SEED_BJ, Q.TAGS.index(t)]).standard_normal((nt, 4))
        acc = {tm: [np.zeros(nt), np.zeros(nt), np.zeros(nt)] for tm in Q.TM}
        for ch in range(Q.NPT // Q.CHUNK):
            VN = np.load(P.sky_path(t, "D", ch))[:, ix].astype(np.float64)
            for tm in Q.TM:
                VT = np.load(SK.pt_path(t, tm, ch))[:, ix].astype(np.float64)
                for j in range(VN.shape[0]):
                    ok = (VN[j] < Q.L.VTCAP) & (VT[j] < Q.L.VTCAP)
                    xn = np.log(np.maximum(VN[j], 1e-30)); xt = np.log(np.maximum(VT[j], 1e-30))
                    gn = P._gather(TN, rows, xn[:, None] + E)
                    gt = P._gather(TN, rows, xt[:, None] + E)
                    good = (gn[..., 0] > 1e-4) & (gt[..., 0] > 1e-4) & ok[:, None]
                    with np.errstate(divide="ignore", invalid="ignore"):
                        psn = gn[..., 1] / gn[..., 0]; pst = gt[..., 1] / gt[..., 0]
                        dpn = (gn[..., 2] * gn[..., 0] - gn[..., 1] ** 2) / gn[..., 0] ** 2
                    acc[tm][0] += np.where(good, pst - psn, 0.0).sum(1)
                    acc[tm][1] += np.where(good, dpn, 0.0).sum(1)
                    acc[tm][2] += good.sum(1)
        for tm in Q.TM:
            num[tm].append(acc[tm][0]); den[tm].append(acc[tm][1]); nuse[tm].append(acc[tm][2])
        o += nt
    for tm in Q.TM:
        nu = np.concatenate(num[tm]); de = np.concatenate(den[tm]); nn = np.concatenate(nuse[tm])
        bmed = np.concatenate([np.load(P.tab_path(t, "b_" + tm)) for t in Q.TAGS])
        with np.errstate(divide="ignore", invalid="ignore"):
            dl = nu / de
        bad = ~np.isfinite(dl) | (de >= -1.0) | (nn < 400)
        dl = np.where(bad, np.log(bmed), dl)
        dl = np.clip(dl, -0.3, 1.0)
        b = np.exp(dl)
        atomic_save("b_" + tm, b)
        res[tm] = dict(median=float(np.median(b)), med_pg1=float(np.median(bmed)), fallback=int(bad.sum()),
                       ratio_med=float(np.median((b - 1) / np.where(np.abs(bmed - 1) > 1e-9, bmed - 1, np.nan))))
        out(f"b_{tm}: score-matched median {np.median(b):.4f} (DR4PG1 median-ratio {np.median(bmed):.4f}); median of "
            f"(b - 1) / (b_PG1 - 1) {res[tm]['ratio_med']:.3f}; 10/50/90 % of b - 1 {np.round(np.percentile(b - 1, [10, 50, 90]), 4).tolist()}; "
            f"fallback to DR4PG1's b in {bad.sum()} pairs")
    return res


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--stage", default="all")
    a = ap.parse_args()
    os.makedirs(Q.TAB, exist_ok=True)
    t0 = time.time()
    out("DR4PG2 tables (mock skies only; no data vtilde). " + Q.HDR)
    smp, cfg, edges = Q.setup()
    summ = {}
    if a.stage in ("all", "n"):
        stage_n(cfg)
    if a.stage in ("all", "comp"):
        summ["comp"] = stage_comp(cfg)
    if a.stage in ("all", "b"):
        summ["b"] = stage_b(cfg)
    out(f"wall {time.time() - t0:.0f} s. " + Q.HDR)
    fn = os.path.join(Q.HERE, f"pg2_tables_{a.stage}.out")
    open(fn, "w").write("\n".join(lines) + "\n")
    json.dump(summ, open(fn[:-4] + ".json", "w"), indent=1, default=Q.jdump)


if __name__ == "__main__":
    main()
