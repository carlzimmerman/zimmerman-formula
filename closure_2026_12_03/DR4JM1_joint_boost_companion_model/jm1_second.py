#!/usr/bin/env python3
"""DR4JM1 second path (independent code; imports nothing from jm1_lib / jm1_fit or the other lanes).

TP6 canonical headline A: data cells re-binned from the catalogue columns and the DR4 extract, the stored library histograms
interpolated multilinearly at continuous (k, A, alpha, v_c), f_t integrated on a fine grid, and the posterior integrated by
Monte Carlo over a box (A over its full range; k, alpha, ln v_c within +-5 sigma of the main fit, the only number taken from it).
It shares the mock library with the main path (declared).  POST HOC, information only.
kappa = 1/2 and 5.41 FITTED; footings never pooled; Rule 6 stays ADOPTED; adopts nothing.
"""
import sys
sys.dont_write_bytecode = True
import csv, json, os, time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
CAT = os.path.join(ROOT, "real_research/data/widebinaries/dr4_extract_bulk/sx1/sx1_sample_U.csv")
EXTA = os.path.join(ROOT, "real_research/data/widebinaries/dr4_extract/stage_A.npz")
GRAV, SUN, KILOAU = 6.674e-11, 1.989e30, 1e3 * 1.496e11
SEPE = np.array([0.3, 0.5, 0.75, 1.0, 1.5, 2.0, 3.0, 5.0, 7.0, 10.0, 15.0, 20.0, 30.0])


def my_cells():
    rows = list(csv.DictReader(open(CAT)))
    g = lambda k: np.array([float(r[k]) for r in rows])
    d = g("d_pc")
    assert d.max() < 250.0
    s, vp, m = g("sep_kAU"), g("v_perp_kms"), g("M1_msun") + g("M2_msun")
    vt = vp * 1e3 / np.sqrt(GRAV * m * SUN / (s * KILOAU))
    use = (s >= 0.3) & (s < 30.0) & (vt < 6.0)
    a1 = np.array([int(r["source_id1"]) for r in rows]); a2 = np.array([int(r["source_id2"]) for r in rows])
    Z = np.load(EXTA)
    sid = Z["source_id"]; order = np.argsort(sid)
    pos = lambda x: order[np.searchsorted(sid[order], x)]
    i1, i2 = pos(a1), pos(a2)
    assert np.all(sid[i1] == a1) and np.all(sid[i2] == a2)
    de = Z["pmra"][i1] - Z["pmra"][i2]; dn = Z["pmdec"][i1] - Z["pmdec"][i2]
    pa = np.radians(g("pa_deg"))
    cosang = np.abs(np.sin(pa) * de + np.cos(pa) * dn) / np.sqrt(de ** 2 + dn ** 2)
    ang = np.degrees(np.arccos(np.minimum(cosang, 1.0)))
    ru = g("ruwe_max")
    t = (ru > 1.0127).astype(int) + (ru > 1.0386).astype(int)
    sb = np.digitize(s, SEPE) - 1
    vbin = np.minimum(np.maximum(np.floor(14 * np.log(np.maximum(vt, 1e-9) / 0.1) / np.log(60.0)), 0), 13).astype(int)
    abin = np.minimum((ang // 15).astype(int), 5)
    cell = ((sb * 3 + t) * 84 + vbin * 6 + abin)[use]
    return np.bincount(cell, minlength=3024).astype(float)


def interp_lin(grids, arr, pts):
    """multilinear interpolation of arr[..., cells] at points (S x d) on the leading d axes."""
    S, dd = pts.shape
    lo, fr = [], []
    for j in range(dd):
        gj = grids[j]
        i = np.clip(np.searchsorted(gj, pts[:, j]) - 1, 0, len(gj) - 2)
        lo.append(i); fr.append((pts[:, j] - gj[i]) / (gj[i + 1] - gj[i]))
    out = 0.0
    for corner in range(2 ** dd):
        w = np.ones(S); ix = []
        for j in range(dd):
            b = (corner >> j) & 1
            w = w * (fr[j] if b else 1 - fr[j]); ix.append(lo[j] + b)
        out = out + w[:, None] * arr[tuple(ix)]
    return out


def main():
    t0 = time.time()
    n = my_cells()
    Zm = np.load(os.path.join(HERE, "lib", "model_TP6_canonical.npz"))
    kg, ag, alg, vcg = Zm["KG"], Zm["AG"], Zm["ALG"], np.log(Zm["VCG"])
    idx = np.flatnonzero(n > 0)
    M0 = Zm["M0_all"][..., idx].astype(np.float64); Mc = Zm["Mc_all"][..., idx].astype(np.float64)
    blk = idx // 84; terc = blk % 3; nn = n[idx]
    main_fit = json.load(open(os.path.join(HERE, "out", "fit_TP6_canonical.json")))
    box = []
    for nm, g in (("k", kg), ("alpha", alg)):
        q = main_fit[nm]; s_ = max(q["med"] - q["q16"], q["q84"] - q["med"])
        box.append((max(g[0], q["med"] - 5 * s_), min(g[-1], q["med"] + 5 * s_)))
    q = main_fit["vc"]; lv = np.log([q["q16"], q["med"], q["q84"]]); s_ = max(lv[1] - lv[0], lv[2] - lv[1])
    box.append((max(vcg[0], lv[1] - 5 * s_), min(vcg[-1], lv[1] + 5 * s_)))
    rng = np.random.default_rng(424242)
    S = int(sys.argv[1]) if len(sys.argv) > 1 else 24000
    P = np.column_stack([rng.uniform(*box[0], S), rng.uniform(ag[0], ag[-1], S), rng.uniform(*box[1], S), rng.uniform(*box[2], S)])
    fgrid = np.linspace(0, 0.7, 141)
    lw = np.zeros(S)
    for b0 in range(0, S, 40):
        pp = P[b0:b0 + 40]
        m0 = interp_lin((kg, ag, alg), M0, pp[:, :3])
        mc = interp_lin((kg, ag, alg, vcg), Mc, pp)
        tot = 0.0
        for t in range(3):
            sel = terc == t
            x = np.log(np.maximum((1 - fgrid)[None, :, None] * m0[:, None, sel] + fgrid[None, :, None] * mc[:, None, sel], 1e-9)) @ nn[sel]
            mx = x.max(1)
            tot = tot + mx + np.log(np.exp(x - mx[:, None]).sum(1))
        lw[b0:b0 + 40] = tot
    w = np.exp(lw - lw.max()); w /= w.sum()
    o = np.argsort(P[:, 1]); cw = np.cumsum(w[o])
    qA = [float(P[o, 1][np.searchsorted(cw, q)]) for q in (0.16, 0.5, 0.84)]
    sig = 0.5 * (qA[2] - qA[0])
    mA = main_fit["A"]["med"]; ms = main_fit["sigA"]
    ess = float(1 / np.sum(w ** 2))
    res = dict(A_q16_med_q84=qA, sigA=sig, main_A=mA, main_sigA=ms, diff_in_main_sigma=(qA[1] - mA) / ms, ess=ess, box=box,
               n_pairs=int(n.sum()), passes=bool(abs(qA[1] - mA) < 0.2 * ms), sec=time.time() - t0)
    json.dump(res, open(os.path.join(HERE, "jm1_second.json"), "w"), indent=1)
    line = (f"DR4JM1 second path (TP6 canonical): A = {qA[1]:+.3f} (q16 {qA[0]:+.3f}, q84 {qA[2]:+.3f}); main {mA:+.3f} +- {ms:.3f}; "
            f"difference {(qA[1] - mA) / ms:+.2f} sigma; ESS {ess:.0f}; pairs {int(n.sum())}; {'PASS' if res['passes'] else 'FAIL'}")
    print(line)
    open(os.path.join(HERE, "jm1_second.out"), "w").write(line + "\n")


if __name__ == "__main__":
    main()
