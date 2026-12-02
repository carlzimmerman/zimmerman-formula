#!/usr/bin/env python3
"""DR4HC1 departure X1 (POST RESULT, information only, not in the frozen criteria): are the H1 / H2 signals the mass split seen
again? Crossed splits RUWE tercile x mass half and H1 flag x mass half, and the RUWE x eta cross. Data side only (DP8's registered
r_b); the Newton + noise prediction lies between -0.002 and +0.005 in every frozen sub-sample of this lane, so measured r_b equals
measured minus predicted to within that. Writes hc1_crosstab.out here. kappa = 1/2 FITTED; footings never pooled; adopts nothing.
"""
import sys
sys.dont_write_bytecode = True
import os
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import hc1_run as h  # noqa: E402

OUT = []


def P(s=""):
    print(s, flush=True); OUT.append(s)


def main():
    S = np.load(os.path.join(h.EXT, "stage_A.npz")); S = {k: S[k] for k in S.files}
    o = np.argsort(S["source_id"], kind="stable")
    cz = np.load(os.path.join(h.EXT, "stage_G_corr_primary.npz"))
    c, star, _ = h.load_pairs(h.CAT, S, o, cz)
    del S
    n = len(c["sep_kAU"])
    Mt = c["M1_msun"] + c["M2_msun"]
    low = Mt < h.MSPLIT
    rmax = np.fmax(star["ruwe1"], star["ruwe2"])
    q1, q2 = np.quantile(rmax, [1 / 3, 2 / 3])
    rt = np.digitize(rmax, [q1, q2], right=True)
    sdmu = np.sqrt(0.5 * (star["pmra_error1"] ** 2 + star["pmra_error2"] ** 2 + star["pmdec_error1"] ** 2 + star["pmdec_error2"] ** 2))
    eta = 4.74047 * sdmu * c["d_pc"] / 1000 / (np.sqrt(h.G * Mt * h.MSUN / (c["sep_kAU"] * h.KAU)) / 1e3)
    et = np.digitize(eta, np.quantile(eta, [1 / 3, 2 / 3]), right=True)
    Gf = np.maximum(star["phot_g_mean_mag1"], star["phot_g_mean_mag2"])
    _, skm, vt1 = h.dp8.model_population()
    s_d, vt_d = h.dp8.read_catalogue(h.CAT)

    def wm(m):
        rows = h.dp8.sepbins_data(s_d[m], vt_d[m], skm, vt1)
        rr = [r for r in rows if r["n"] >= 5 and r["sig_med"] > 0]     # bins with < 5 pairs or zero bootstrap spread dropped
        return h.wmean([r["ratio"] for r in rr], [r["sig_med"] for r in rr])
    P("DR4HC1 X1 (post result, information only): crossed splits, measured weighted mean r_b (prediction within -0.002..+0.005)")
    P(f"RUWE_max tercile edges {q1:.4f} {q2:.4f}")
    for t in range(3):
        m = rt == t
        P(f"  RUWE tercile {t + 1}: n {m.sum()}, low-mass fraction {low[m].mean():.3f}, median G_faint {np.median(Gf[m]):.2f}, median eta {np.median(eta[m]):.4f}")
    P("RUWE tercile x mass half:")
    for t in range(3):
        for nm, hm in (("low", low), ("high", ~low)):
            m = (rt == t) & hm
            v, e = wm(m)
            P(f"  RUWE t{t + 1} x mass {nm:4s}: n {m.sum():4d}: {v:+.4f} +- {e:.4f}")
    P("RUWE tercile x eta tercile:")
    for t in range(3):
        for u in range(3):
            m = (rt == t) & (et == u)
            v, e = wm(m)
            P(f"  RUWE t{t + 1} x eta t{u + 1}: n {m.sum():4d}: {v:+.4f} +- {e:.4f}")
    # H1 flag recomputed exactly as hc1_run does
    MG = {t: star["phot_g_mean_mag" + t] + 5 * np.log10(star["parallax" + t] / 100.0) for t in "12"}
    col = {t: star["bp_rp" + t] for t in "12"}
    allc = np.concatenate([col["1"], col["2"]]); allm = np.concatenate([MG["1"], MG["2"]])
    ok = np.isfinite(allc) & np.isfinite(allm)
    edges = np.round(np.arange(-0.5, 5.0001, 0.1), 3)
    cen, med = [], []
    for lo, hi in zip(edges[:-1], edges[1:]):
        mm = ok & (allc >= lo) & (allc < hi)
        if mm.sum() >= 20:
            cen.append(0.5 * (lo + hi)); med.append(float(np.median(allm[mm])))
    cen, med = np.array(cen), np.array(med)
    elig = np.ones(n, bool); fl = np.zeros(n, bool)
    for t in "12":
        inr = np.isfinite(col[t]) & (col[t] >= cen[0]) & (col[t] <= cen[-1]) & np.isfinite(MG[t])
        elig &= inr
        fl |= inr & (MG[t] < np.interp(np.where(inr, col[t], cen[0]), cen, med) - 0.35)
    P(f"H1 flag x mass half (flag fraction: low {fl[low & elig].mean():.3f}, high {fl[~low & elig].mean():.3f}):")
    for nm, hm in (("low", low), ("high", ~low)):
        for fn, fm in (("flagged", fl), ("unflagged", ~fl)):
            m = elig & hm & fm
            v, e = wm(m)
            P(f"  mass {nm:4s} x {fn:9s}: n {m.sum():4d}: {v:+.4f} +- {e:.4f}")
    P(f"Spearman-free check: median RUWE_max low-mass {np.median(rmax[low]):.4f}, high-mass {np.median(rmax[~low]):.4f}")
    open(os.path.join(HERE, "hc1_crosstab.out"), "w").write("\n".join(OUT) + "\n")


if __name__ == "__main__":
    main()
