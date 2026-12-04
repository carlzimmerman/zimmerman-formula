#!/usr/bin/env python3
"""DR4PG1 per-pair tables from the density skies (criteria section 3).  Mock skies only: no data vtilde.
For each sample: Newton density N_i (histogram on the x = ln vtilde grid, Gaussian kernel h = 0.12, normalised below ln 6)
with its first two derivatives; the location information I_i (at h and h/2); the histogram CDF; the companion densities C_i at
the 7 kick nodes (each density draw given an isotropic 2-D Gaussian kick of v_c per axis, in vtilde units with the pair's
configuration velocity scale); the template responses b_T,i = exp(median ln(vtilde_T / vtilde_N)) over 256 paired skies.
  nice -n 10 python3 -I -B pg1_tables.py
POST HOC, information only.  kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
"""
import sys
sys.dont_write_bytecode = True
import json, os, time
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import pg1_lib as P  # noqa: E402
sys.path.pop(0)
lines = []


def out(s=""):
    print(s, flush=True); lines.append(s)


def hist_add(counts, x):
    """x (k, n) -> add bin counts per pair."""
    n = counts.shape[0]
    b = np.clip(np.floor((x - (P.X0 - P.DX / 2)) / P.DX).astype(np.int64), 0, P.NG - 1)
    flat = (np.arange(n)[None, :] * P.NG + b).ravel()
    counts += np.bincount(flat, minlength=n * P.NG).reshape(n, P.NG)


def main():
    t0 = time.time()
    os.makedirs(os.path.join(P.WORK, "tables"), exist_ok=True)
    out("DR4PG1 tables (density skies only; no data vtilde). " + P.HDR)
    smp, cfg, edges = P.setup()
    out(f"star-type cell edges (fainter star M_abs, U + V fitted pairs): {np.round(edges[1:-1], 3).tolist()}")
    summ = {"edges": edges[1:-1].tolist()}
    for t in P.TAGS:
        ix = cfg[t]["idx"]; n = len(ix)
        vs = cfg[t]["conf"]["vscale"][ix]
        K = P.NSKY["D"]
        cN = np.zeros((n, P.NG), np.int64)
        cC = np.zeros((len(P.VC_NODES), n, P.NG), np.int64)
        for ch in range(K // P.CHUNK):
            V = np.load(P.sky_path(t, "D", ch))[:, ix].astype(np.float64)
            x = np.log(np.maximum(V, 1e-30))
            hist_add(cN, x)
            rng = np.random.default_rng([P.SEED_K, P.TAGS.index(t), ch])
            z = rng.standard_normal((V.shape[0], n, 2))
            for kk, vc in enumerate(P.VC_NODES):
                s = vc / vs
                vk = np.hypot(V + s * z[..., 0], s * z[..., 1])
                hist_add(cC[kk], np.log(np.maximum(vk, 1e-30)))
        sig = P.HK / P.DX
        d0, d1, d2 = P.smooth_tables(cN, K, sig)
        I = P.fisher_info(d0, d1)
        h0, h1, _ = P.smooth_tables(cN, K, sig / 2)
        Ih = P.fisher_info(h0, h1)
        np.save(P.tab_path(t, "TN"), np.stack([d0, d1, d2], -1).astype(np.float32))
        np.save(P.tab_path(t, "I"), I); np.save(P.tab_path(t, "Ihalf"), Ih)
        np.save(P.tab_path(t, "CZN"), P.cum_table(cN, K))
        TC = np.empty((len(P.VC_NODES), n, P.NG, 2), np.float32)
        CZC = np.empty((len(P.VC_NODES), n, P.NG + 1), np.float32)
        for kk in range(len(P.VC_NODES)):
            e0, e1, _ = P.smooth_tables(cC[kk], K, sig)
            TC[kk, ..., 0], TC[kk, ..., 1] = e0, e1
            CZC[kk] = P.cum_table(cC[kk], K)
        np.save(P.tab_path(t, "TC"), TC); np.save(P.tab_path(t, "CZC"), CZC)
        del TC, CZC, cC
        VN = P.load_skies(t, "D", P.NPAIRED)[:, ix].astype(np.float64)
        bs = {}
        for tm in P.TEMPL:
            VT = P.load_skies(t, "PD_" + tm, P.NPAIRED)[:, ix].astype(np.float64)
            r = np.log(np.maximum(VT, 1e-30)) - np.log(np.maximum(VN, 1e-30))
            b = np.exp(np.median(r, 0))
            np.save(P.tab_path(t, "b_" + tm), b)
            bs[tm] = b
        wide = cfg[t]["conf"]["s"][ix] >= 2.0
        out(f"{t}: {n:,d} pairs fitted (0.3-30 kAU; wide {wide.sum():,d}); I_i median {np.median(I):.2f} "
            f"(h/2: {np.median(Ih):.2f}); 1/sqrt(sum I) = {1 / np.sqrt(I.sum()):.5f} (statistical floor on a common shift)")
        for tm, b in bs.items():
            out(f"   b_{tm}: median {np.median(b):.4f}; 10/50/90 % {np.round(np.percentile(b - 1, [10, 50, 90]), 4).tolist()} "
                f"(b - 1); wide median {np.median(b[wide]):.4f}, close median {np.median(b[~wide]):.4f}")
        summ[t] = dict(n=int(n), nwide=int(wide.sum()), I_med=float(np.median(I)), Ih_med=float(np.median(Ih)),
                       b_med={k: float(np.median(v)) for k, v in bs.items()})
    out(f"wall {time.time() - t0:.0f} s. " + P.HDR)
    json.dump(summ, open(os.path.join(P.HERE, "pg1_tables.json"), "w"), indent=1)
    open(os.path.join(P.HERE, "pg1_tables.out"), "w").write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
