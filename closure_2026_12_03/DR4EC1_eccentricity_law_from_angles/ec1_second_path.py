#!/usr/bin/env python3
"""DR4EC1 second path (criteria section 7): independent code, no imports from this repository, no shared functions.
Fits f(e) ~ e^alpha to the folded separation / relative-proper-motion angle in two word bins (0.5-0.75 and 5-7 kAU) of
DR4SX1's sample U (d < 250 pc only, asserted).  Own Kepler solver, own orientation sampler, u^0.6 semi-major-axis weighting
over u in [s/200, s/0.15], per-star Gaussian proper-motion noise with pmra_pmdec_corr, no perspective, no cut conditioning
beyond S/N >= 5.  POST HOC, information only.  kappa = 1/2 FITTED; footings never pooled; adopts nothing.
  caffeinate -i nice -n 17 python3 -I -B ec1_second_path.py
"""
import csv, json, math, os, sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
CATU = os.path.join(ROOT, "real_research/data/widebinaries/dr4_extract_bulk/sx1/sx1_sample_U.csv")
STA = os.path.join(ROOT, "real_research/data/widebinaries/dr4_extract/stage_A.npz")
BINS = [(0.5, 0.75), (5.0, 7.0)]
AGRID = np.round(np.arange(-0.8, 3.0001, 0.05), 4)
NG, SNR = 18, 5.0
K4740 = 4.74047
GM_SUN_AU = 887.1          # sqrt(G Msun / 1 AU) = 29.78 km/s -> (29.78)^2 = 887 (km/s)^2 AU


def fold_angle(ux, uy, vx, vy):
    c = np.abs(ux * vx + uy * vy) / np.maximum(np.hypot(ux, uy) * np.hypot(vx, vy), 1e-300)
    return np.degrees(np.arccos(np.minimum(c, 1.0)))


def snr_of(dx, dy, ex1, ey1, ex2, ey2):
    m = np.hypot(dx, dy)
    s = np.sqrt((ex1 ** 2 + ex2 ** 2) * dx ** 2 + (ey1 ** 2 + ey2 ** 2) * dy ** 2) / np.maximum(m, 1e-300)
    return m / s


def kepler(M, e):
    E = M + e * np.sin(M)
    for _ in range(50):
        f = E - e * np.sin(E) - M
        E = E - f / (1.0 - e * np.cos(E))
    return E


def orbit_draws(n, rng):
    e = rng.random(n)                                   # flat proposal; reweighted by (1+a) e^a
    E = kepler(rng.uniform(0, 2 * np.pi, n), e)
    q = np.sqrt(1 - e * e)
    X, Y = np.cos(E) - e, q * np.sin(E)                 # position in units of a
    den = 1 - e * np.cos(E)
    VX, VY = -np.sin(E) / den, q * np.cos(E) / den      # velocity in units of sqrt(GM/a)
    # random orientation: rotation by Euler angles (node, inclination, periapsis); sky plane = first two rows
    node, per = rng.uniform(0, 2 * np.pi, (2, n))
    cosi = rng.uniform(-1, 1, n); sini = np.sqrt(1 - cosi ** 2)
    a11 = np.cos(node) * np.cos(per) - np.sin(node) * np.sin(per) * cosi
    a12 = -np.cos(node) * np.sin(per) - np.sin(node) * np.cos(per) * cosi
    a21 = np.sin(node) * np.cos(per) + np.cos(node) * np.sin(per) * cosi
    a22 = -np.sin(node) * np.sin(per) + np.cos(node) * np.cos(per) * cosi
    rx, ry = a11 * X + a12 * Y, a21 * X + a22 * Y
    vx, vy = a11 * VX + a12 * VY, a21 * VX + a22 * VY
    return e, rx, ry, vx, vy


def main():
    rows = list(csv.DictReader(open(CATU)))
    g = lambda k: np.array([float(r[k]) for r in rows])
    s, d, pa, m1, m2 = g("sep_kAU"), g("d_pc"), g("pa_deg"), g("M1_msun"), g("M2_msun")
    assert np.all(d < 250.0)
    i1 = np.array([int(r["source_id1"]) for r in rows]); i2 = np.array([int(r["source_id2"]) for r in rows])
    A = np.load(STA)
    sid = A["source_id"]; o = np.argsort(sid)
    col = {}
    for t, ids in (("1", i1), ("2", i2)):
        k = o[np.searchsorted(sid[o], ids)]
        assert np.all(sid[k] == ids)
        for f in ("pmra", "pmdec", "pmra_error", "pmdec_error", "pmra_pmdec_corr"):
            col[f + t] = np.asarray(A[f][k], float)
    del A
    dx, dy = col["pmra1"] - col["pmra2"], col["pmdec1"] - col["pmdec2"]
    ux, uy = np.sin(np.radians(pa)), np.cos(np.radians(pa))
    snr_d = snr_of(dx, dy, col["pmra_error1"], col["pmdec_error1"], col["pmra_error2"], col["pmdec_error2"])
    gam_d = fold_angle(ux, uy, dx, dy)
    out = {}
    lines = ["DR4EC1 second path (independent code). POST HOC, information only. kappa = 1/2 FITTED; footings never pooled; adopts nothing."]
    for bi, (lo, hi) in enumerate(BINS):
        idx = np.flatnonzero((s >= lo) & (s < hi))
        nb = len(idx)
        K = max(300, int(math.ceil(1.2e6 / nb)))
        rng = np.random.default_rng([20261208000, bi])
        Hs = np.zeros((len(AGRID), nb, NG))
        for c0 in range(0, nb, max(1, 300000 // K)):
            sub = idx[c0:c0 + max(1, 300000 // K)]
            m = len(sub) * K
            loc = np.repeat(np.arange(c0, c0 + len(sub)), K)
            pi = idx[loc]
            e, rx, ry, vx, vy = orbit_draws(m, rng)
            u = np.hypot(rx, ry)
            sk = s[pi]
            okA = (u >= sk / 200.0) & (u <= sk / 0.15)
            wa = np.where(okA, u ** 0.6, 0.0)
            a_au = sk * 1e3 / np.maximum(u, 1e-12)
            vs = np.sqrt(GM_SUN_AU * (m1[pi] + m2[pi]) / a_au)          # km/s
            # rotate the sky frame so the projected separation points along (sin PA, cos PA) = (East, North)
            phi = np.arctan2(ry, rx); tgt = np.arctan2(uy[pi], ux[pi]); rot = tgt - phi
            vE = (vx * np.cos(rot) - vy * np.sin(rot)) * vs
            vN = (vx * np.sin(rot) + vy * np.cos(rot)) * vs
            f = K4740 * d[pi] / 1000.0
            mx, my = vE / f, vN / f
            nz = np.zeros((m, 2))
            for t in ("1", "2"):
                ex, ey, rho = col["pmra_error" + t][pi], col["pmdec_error" + t][pi], col["pmra_pmdec_corr" + t][pi]
                z1, z2 = rng.standard_normal(m), rng.standard_normal(m)
                nx = ex * z1
                ny = ey * (rho * z1 + np.sqrt(np.maximum(1 - rho ** 2, 0)) * z2)
                nz[:, 0] += nx if t == "1" else -nx
                nz[:, 1] += ny if t == "1" else -ny
            mx, my = mx + nz[:, 0], my + nz[:, 1]
            sn = snr_of(mx, my, col["pmra_error1"][pi], col["pmdec_error1"][pi], col["pmra_error2"][pi], col["pmdec_error2"][pi])
            gb = np.minimum((fold_angle(ux[pi], uy[pi], mx, my) / 5.0).astype(int), NG - 1)
            p = (sn >= SNR) & okA
            key = loc[p] * NG + gb[p]
            for ia, a in enumerate(AGRID):
                w = (wa * (1 + a) * e ** a)[p]
                Hs[ia] += np.bincount(key, weights=w, minlength=nb * NG).reshape(nb, NG)
        sel = snr_d[idx] >= SNR
        tot = Hs.sum(2)
        val = sel & np.all(tot > 0, axis=0)
        hn = Hs[:, val, :] / tot[:, val][:, :, None]
        mix = hn.mean(1)
        cnt = np.bincount(np.minimum((gam_d[idx][val] / 5.0).astype(int), NG - 1), minlength=NG)
        lnL = np.log(np.maximum(mix, 1e-300)) @ cnt
        fine = np.linspace(AGRID[0], AGRID[-1], 3801)
        lf = np.interp(fine, AGRID, lnL)
        j = int(np.argmax(lf)); ah = float(fine[j])
        okf = fine[lf >= lf[j] - 0.5]
        res = dict(bin=[lo, hi], n_bin=int(nb), n_used=int(val.sum()), K=K, alpha=ah, sigma=float((okf.max() - okf.min()) / 2),
                   lo=float(okf.min()), hi=float(okf.max()), counts=cnt.tolist())
        out[f"{lo}-{hi}"] = res
        lines.append(f"  bin {lo}-{hi} kAU: n {nb}, used (S/N >= 5) {val.sum()}, K {K}: alpha2 = {ah:.3f} +- {res['sigma']:.3f} "
                     f"[{res['lo']:.3f}, {res['hi']:.3f}]")
        print(lines[-1], flush=True)
    json.dump(out, open(os.path.join(HERE, "ec1_second_path.json"), "w"), indent=1)
    open(os.path.join(HERE, "ec1_second_path.out"), "w").write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
