#!/usr/bin/env python3
"""DR4PZ1 Q1: DR4 minus DR3 parallax for stars like ours, on disk (criteria FROZEN_CRITERIA.md, eda2ff84b7).

POST HOC, information only.  Matched by identical source_id with a G and position check; model M1 Delta = c1 + (s1 - 1) pbar,
weighted, MAD-clipped; HEALPix level-5 block bootstrap.  DR4 relative to DR3 only; the DR3 absolute point is a symmetric scan.
kappa = 1/2 and 5.41 FITTED; footings never pooled; adopts nothing.  No line here says data confirm, support or rule out a theory.
  caffeinate -i nice -n 17 python3 -I -B pz1_q1.py
"""
import sys
sys.dont_write_bytecode = True
import csv, json, math, os, time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
F3 = os.path.join(ROOT, "real_research/data/widebinaries/dr3_extract/stage_A.npz")
F4 = os.path.join(ROOT, "real_research/data/widebinaries/dr4_extract/stage_A.npz")
CAT_U = os.path.join(ROOT, "real_research/data/widebinaries/dr4_extract_bulk/sx1/sx1_sample_U.csv")
NB, SEED_B = 200, 20261242000
HDR = "kappa = 1/2 and 5.41 FITTED; footings never pooled; adopts nothing. No line here says data confirm, support or rule out a theory."
B3 = 0.040


def load(path, cols):
    z = np.load(path)
    return {k: np.asarray(z[k]) for k in cols}


def fit_m1(dl, pb, w, extra=None, clip=True):
    """WLS Delta = c1 + (s1-1) pbar [+ extra columns]; iterated 5 x 1.4826 MAD clipping (<= 5 rounds). Returns params, mask."""
    m = np.ones(len(dl), bool)
    for _ in range(5 if clip else 1):
        X = np.column_stack([np.ones(m.sum()), pb[m]] + ([e[m] for e in extra] if extra else []))
        W = w[m]
        A = X.T @ (X * W[:, None]); p = np.linalg.solve(A, X.T @ (W * dl[m]))
        Xa = np.column_stack([np.ones(len(dl)), pb] + (list(extra) if extra else []))
        r = dl - Xa @ p
        mad = 1.4826 * np.median(np.abs(r[m] - np.median(r[m])))
        mn = np.abs(r) <= 5 * mad
        if not clip or np.array_equal(mn, m):
            break
        m = mn
    return p, m


def main():
    t0 = time.time()
    out, R = [], {"criteria_commit": "eda2ff84b7"}
    P = lambda s="": (print(s, flush=True), out.append(s))
    P("DR4PZ1 Q1: DR4 - DR3 parallax for stars like ours (POST HOC, information only). " + HDR)
    cols = ["source_id", "ra", "dec", "parallax", "parallax_error", "pmra", "pmdec", "phot_g_mean_mag", "bp_rp", "ruwe",
            "ipd_frac_multi_peak", "b"]
    a3 = load(F3, cols)
    a4 = load(F4, cols)
    n3, n4 = len(a3["source_id"]), len(a4["source_id"])
    common, i3, i4 = np.intersect1d(a3["source_id"], a4["source_id"], assume_unique=False, return_indices=True)
    P(f"  DR3 extract {n3:,d} stars, DR4 extract {n4:,d} stars; identical source_id in both: {len(common):,d}")
    s3 = {k: v[i3] for k, v in a3.items()}; s4 = {k: v[i4] for k, v in a4.items()}
    del a3, a4
    # match check: G and position (DR3 propagated by its pm over 1.5 yr)
    dG = np.abs(s4["phot_g_mean_mag"].astype(float) - s3["phot_g_mean_mag"].astype(float))
    dt = 1.5
    dec3 = s3["dec"] + s3["pmdec"] * dt / 3.6e6
    ra3 = s3["ra"] + s3["pmra"] * dt / 3.6e6 / np.cos(np.radians(s3["dec"]))
    dra = (s4["ra"] - ra3) * np.cos(np.radians(s4["dec"])) * 3600
    ddec = (s4["dec"] - dec3) * 3600
    dpos = np.hypot(dra, ddec)
    mok = (dG < 0.2) & (dpos < 0.3)
    P(f"  match check |dG| < 0.2 and position < 0.3 arcsec after 1.5 yr: {mok.sum():,d} kept ({(~mok).sum():,d} dropped; "
      f"median position offset {np.median(dpos):.4f} arcsec)")
    R["n_dr3"], R["n_dr4"], R["n_id_match"], R["n_match_kept"] = n3, n4, int(len(common)), int(mok.sum())
    # quality: stars like ours
    q = mok.copy()
    for s in (s3, s4):
        q &= (s["phot_g_mean_mag"] < 17) & (s["ruwe"] < 1.4) & (s["ipd_frac_multi_peak"] <= 2) & (np.abs(s["b"]) > 15)
    q &= (s4["parallax"] / s4["parallax_error"] >= 40) & (s3["parallax"] >= 4.0)
    P(f"  quality cuts (G < 17, RUWE < 1.4, ipd <= 2, |b| > 15 both; DR4 S/N >= 40; DR3 parallax >= 4.0): {q.sum():,d} stars")
    R["n_quality"] = int(q.sum())
    p3 = s3["parallax"][q].astype(float); p4 = s4["parallax"][q].astype(float)
    e3 = s3["parallax_error"][q].astype(float); e4 = s4["parallax_error"][q].astype(float)
    G = s4["phot_g_mean_mag"][q].astype(float); C = s4["bp_rp"][q].astype(float)
    sid = s4["source_id"][q]
    pix = (sid // (2 ** 35)) // (4 ** 7)
    dl = p4 - p3; pb = 0.5 * (p3 + p4); w = 1 / (e3 ** 2 + e4 ** 2)
    P(f"  median Delta {np.median(dl) * 1000:+.2f} microarcsec; median e3 {np.median(e3):.4f}, e4 {np.median(e4):.4f} mas; "
      f"median parallax {np.median(p3):.3f} mas; {len(np.unique(pix))} level-5 pixels")
    p, m = fit_m1(dl, pb, w)
    c1, s1 = p[0], 1 + p[1]
    P(f"  M1: Delta = c1 + (s1 - 1) pbar: c1 {c1 * 1000:+.2f} microarcsec, s1 - 1 = {(s1 - 1) * 1e3:+.3f} x 1e-3 "
      f"({m.sum():,d} kept after clipping, {(~m).sum():,d} clipped)")

    # block bootstrap and star bootstrap
    upix, inv = np.unique(pix, return_inverse=True)
    rng = np.random.default_rng(SEED_B)
    BB = np.empty((NB, 2)); BS = np.empty((NB, 2))
    order = np.argsort(inv); starts = np.searchsorted(inv[order], np.arange(len(upix)))
    ends = np.r_[starts[1:], len(inv)]
    for k in range(NB):
        pk = rng.integers(0, len(upix), len(upix))
        idx = np.concatenate([order[starts[j]:ends[j]] for j in pk])
        BB[k] = fit_m1(dl[idx], pb[idx], w[idx])[0]
        ik = rng.integers(0, len(dl), len(dl))
        BS[k] = fit_m1(dl[ik], pb[ik], w[ik])[0]
    sc1, ss1 = BB[:, 0].std(ddof=1), BB[:, 1].std(ddof=1)
    corr = np.corrcoef(BB.T)[0, 1]
    P(f"  errors, block bootstrap (level-5 pixels, {NB}): c1 +- {sc1 * 1000:.2f} microarcsec, s1 +- {ss1 * 1e3:.3f} x 1e-3, corr {corr:+.2f}; "
      f"star bootstrap: c1 +- {BS[:, 0].std(ddof=1) * 1000:.2f}, s1 +- {BS[:, 1].std(ddof=1) * 1e3:.3f} x 1e-3")
    R["M1"] = dict(c1=c1, s1=s1, sigma_c1=sc1, sigma_s1=ss1, corr=corr, sigma_c1_star=BS[:, 0].std(ddof=1),
                   sigma_s1_star=BS[:, 1].std(ddof=1), n_kept=int(m.sum()))

    # delta_Q1 at the samples' median member parallaxes (U from the catalogue's stars; V's median from the shell catalogue)
    def dq(pp, c, s):
        return (pp - c) / s - pp
    meds = {}
    for t, cat in (("U", CAT_U), ("V", os.path.join(ROOT, "_external_data/dr4pz1_inputs/asx1_sample_V_copy.csv"))):
        d = np.array([float(r["d_pc"]) for r in csv.DictReader(open(cat))])
        meds[t] = float(np.median(1000.0 / d))
    R["median_parallax"] = meds
    rng_ = {}
    for t, pp in meds.items():
        v = dq(pp, c1, s1); sv = np.std([dq(pp, b[0], 1 + b[1]) for b in BB], ddof=1)
        rng_[t] = (v, sv)
        P(f"  delta_Q1 at sample {t}'s median parallax {pp:.3f} mas (pair mean distance): {v * 1000:+.2f} +- {sv * 1000:.2f} microarcsec"
          + ("  [extrapolated below 4 mas]" if pp < 4 else ""))
    lo = min(v - 2 * s for v, s in rng_.values()) - B3
    hi = max(v + 2 * s for v, s in rng_.values()) + B3
    P(f"  ALLOWED RANGE (Q1 +- 2 sigma, plus the symmetric DR3 scan +-{B3:.3f}): [{lo:+.4f}, {hi:+.4f}] mas")
    R["delta_Q1"] = {t: dict(value=v, sigma=s) for t, (v, s) in rng_.items()}
    R["allowed"] = [lo, hi]
    R["scan"] = dict(S1=[1 / s1, -c1 / s1], S2=[1 / s1, -c1 / s1 - B3], S3=[1 / s1, -c1 / s1 + B3])

    # information rows
    P("\n  information (no word):")
    pM2, mM2 = fit_m1(dl, pb, w, extra=[G - 13, np.nan_to_num(C, nan=1.0) - 1])
    P(f"  M2: c1 {pM2[0] * 1000:+.2f} muas, s1-1 {pM2[1] * 1e3:+.3f}e-3, g {pM2[2] * 1000:+.2f} muas/mag, k {pM2[3] * 1000:+.2f} muas/mag(bp_rp)")
    R["M2"] = dict(c1=pM2[0], s1m1=pM2[1], g=pM2[2], k=pM2[3])

    def tab(name, x, edges):
        rows = []
        for lo_, hi_ in zip(edges[:-1], edges[1:]):
            mm = m & (x >= lo_) & (x < hi_)
            if mm.sum() < 20:
                rows.append((lo_, hi_, int(mm.sum()), float("nan"), float("nan"), float("nan"))); continue
            ww = w[mm]; mu = np.sum(ww * dl[mm]) / np.sum(ww)
            # block SD of the bin mean
            bm = []
            pp_ = pix[mm]; u_, iv = np.unique(pp_, return_inverse=True)
            sw = np.bincount(iv, ww, len(u_)); sx = np.bincount(iv, ww * dl[mm], len(u_))
            rr = np.random.default_rng(SEED_B + 7)
            for _ in range(100):
                j = rr.integers(0, len(u_), len(u_)); bm.append(sx[j].sum() / sw[j].sum())
            rows.append((lo_, hi_, int(mm.sum()), float(mu), float(np.std(bm, ddof=1)), float(np.median(dl[mm]))))
        P(f"  {name}: " + "; ".join(f"[{a:g},{b:g}) N {n:,d} mean {mu * 1000:+.1f}+-{se * 1000:.1f} med {md * 1000:+.1f}" for a, b, n, mu, se, md in rows))
        R["bins_" + name] = rows
    tab("G", G, [0, 10, 12, 14, 16, 17])
    tab("bp_rp", np.nan_to_num(C, nan=-9), [-5, 0.8, 1.2, 1.8, 2.5, 9])
    tab("parallax_DR3", p3, [4, 5, 7, 10, 20, 50, 1e4])
    for nm, mk in (("DR3 parallax >= 5.0", p3 >= 5.0), ("pbar >= 4.0 (and DR4 >= 3.5)", pb >= 4.0)):
        pp_, _ = fit_m1(dl[mk], pb[mk], w[mk])
        P(f"  truncation check M1 with {nm}: c1 {pp_[0] * 1000:+.2f} muas, s1-1 {pp_[1] * 1e3:+.3f}e-3 (N {mk.sum():,d})")
        R["trunc_" + nm] = [pp_[0], pp_[1]]
    # U's member stars
    sidU = set()
    for r in csv.DictReader(open(CAT_U)):
        sidU.add(int(r["source_id1"])); sidU.add(int(r["source_id2"]))
    mu_ = np.isin(sid, np.fromiter(sidU, np.int64))
    if mu_.sum() > 50:
        pp_, _ = fit_m1(dl[mu_], pb[mu_], w[mu_])
        P(f"  M1 on U's member stars passing the Q1 cuts: N {mu_.sum():,d}, c1 {pp_[0] * 1000:+.2f} muas, s1-1 {pp_[1] * 1e3:+.3f}e-3, "
          f"median Delta {np.median(dl[mu_]) * 1000:+.2f} muas")
        R["M1_U_members"] = dict(n=int(mu_.sum()), c1=pp_[0], s1m1=pp_[1], median=float(np.median(dl[mu_])))
    P(f"\nQ1 (POST HOC): p_DR4 = s1 p_DR3 + c1 with c1 = {c1 * 1000:+.2f} +- {sc1 * 1000:.2f} microarcsec and s1 = {s1:.5f} +- {ss1:.5f} "
      f"on {m.sum():,d} matched stars like ours. DR4 relative to DR3 only. wall {time.time() - t0:.0f} s. " + HDR)

    def dflt(o):
        if isinstance(o, np.ndarray):
            return o.tolist()
        if isinstance(o, (np.integer,)):
            return int(o)
        return float(o)
    json.dump(R, open(os.path.join(HERE, "pz1_q1.json"), "w"), indent=1, default=dflt)
    open(os.path.join(HERE, "pz1_q1.out"), "w").write("\n".join(out) + "\n")


if __name__ == "__main__":
    main()
