#!/usr/bin/env python3
"""DR4RW1 stage S: the lane's star and pair samples (no statistic of RUWE is formed here).

Information only; the registered Gaia DR4 wide-binary label stays UNDECIDED on both footings; kappa = 1/2 and 5.41 FITTED;
adopts nothing.

Writes work/samples.npz:
  per evaluable star (G < 17, |b| > 14.5; rows of work/nbr.npz): star index, G, bp_rp, ruwe, ipd, parallax, parallax_error,
  |b|, ecliptic latitude, split half, nearest-neighbour separation / G / parallax / parallax_error, second-neighbour
  separation, membership flags (component of any stage-D candidate pair; component of U or V);
  pairs: U and V (registered definitions, non-velocity columns) and the stage-D candidate pairs after the non-velocity
  cuts C1-C5 of FROZEN_CRITERIA.md section 2, each with both stars' indices and the partner separation.
  python3 -I -B rw1_samples.py
"""
import sys
sys.dont_write_bytecode = True
import os, time
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import rw1_io as IO  # noqa: E402


def ang_sep(ra1, dec1, ra2, dec2):
    r1, d1, r2, d2 = map(np.radians, (ra1, dec1, ra2, dec2))
    s = np.sin((d2 - d1) / 2) ** 2 + np.cos(d1) * np.cos(d2) * np.sin((r2 - r1) / 2) ** 2
    return np.degrees(2 * np.arcsin(np.sqrt(s))) * 3600.0


class Lazy(dict):
    """star columns read one at a time from stage A on first use (keeps the resident size low)."""
    def __missing__(self, c):
        v = IO.load_stars((c,))[c]
        self[c] = v
        return v


def candidate_pairs(S):
    """stage-D pairs with the record's non-velocity cuts (cs1_field.candidate_cut_flow cuts 1, 2, 4, 5) plus d < 500 pc and
    0.3 <= s < 30 kAU (s = theta x 1000 / parallax of star a). No RUWE or ipd cut. Returns a, b, theta, s_kAU, d_pc, flow."""
    a, b, th = IO.load_candidates()
    p1, p2 = S["parallax"][a], S["parallax"][b]
    e1, e2 = S["parallax_error"][a], S["parallax_error"][b]
    d1, d2 = 1000 / p1, 1000 / p2
    dist = 0.5 * (d1 + d2)
    sd = np.hypot(1000 * e1 / p1 ** 2, 1000 * e2 / p2 ** 2)
    sk = (1000 / p1) * th / 1000.0
    g1, g2 = S["phot_g_mean_mag"][a], S["phot_g_mean_mag"][b]
    cuts = [("C1 |b|>15", np.abs(S["b"][a]) > 15), ("C2 G<17 both", (g1 < 17) & (g2 < 17)),
            ("C3 plx S/N>=40 both", (p1 / e1 >= 40) & (p2 / e2 >= 40)),
            ("C4 plx consistency", np.abs(d1 - d2) < np.minimum(4 * sd, 8)),
            ("C5 d<500 pc and 0.3<=s<30 kAU", (dist < 500) & (sk >= 0.3) & (sk < 30))]
    keep = np.ones(len(a), bool)
    flow = [("stage D", len(a))]
    for nm, m in cuts:
        keep &= m
        flow.append((nm, int(keep.sum())))
    return a[keep], b[keep], th[keep], sk[keep], dist[keep], flow, np.unique(np.concatenate([a, b]))


def main():
    t0 = time.time()
    S = Lazy()
    sid = S["source_id"]
    o = np.argsort(sid); ss = sid[o]
    nsid = len(sid)
    pairs = {}
    in_uv = np.zeros(nsid, bool)
    for t in ("U", "V"):
        P = IO.load_pairs(t)
        k1, ok1 = IO.index_of(ss, o, P["source_id1"]); k2, ok2 = IO.index_of(ss, o, P["source_id2"])
        assert ok1.all() and ok2.all()
        in_uv[k1] = True; in_uv[k2] = True
        th = ang_sep(S["ra"][k1], S["dec"][k1], S["ra"][k2], S["dec"][k2])
        pairs[t] = dict(k1=k1, k2=k2, th=th, th_csv=P["theta_arcsec"], s=P["sep_kAU"], d=P["d_pc"], M1=P["M1_msun"],
                        M2=P["M2_msun"], reg=P["in_registered"], ph=IO.half(P["source_id1"]))
    del o, ss
    N = np.load(os.path.join(IO.WORK, "nbr.npz"))
    i, j, d1, d2 = N["i"], N["j"], N["d1"], N["d2"]
    out = dict(i=i, d1=d1, d2=d2, j=j, in_UV=in_uv[i])
    del in_uv
    out["beta"] = IO.ecl_lat(S["ra"][i], S["dec"][i]).astype(np.float32)
    S.pop("ra"); S.pop("dec")
    out["half"] = IO.half(sid[i])
    out["sid"] = sid[i]
    ca, cb, cth, csk, cd, flow, dall = candidate_pairs(S)
    out.update(C_k1=ca, C_k2=cb, C_th=cth, C_s=csk, C_d=cd, C_ph=IO.half(sid[ca]))
    del sid
    in_candD = np.zeros(nsid, bool); in_candD[dall] = True
    out["in_candD"] = in_candD[i]
    del in_candD
    out["absb"] = np.abs(S["b"][i]).astype(np.float32)
    S.pop("b")
    jj = np.clip(j, 0, None)
    for c in ("phot_g_mean_mag", "parallax", "parallax_error", "bp_rp", "ruwe", "ipd_frac_multi_peak"):
        out[c] = S[c][i]
        if c in ("phot_g_mean_mag", "parallax", "parallax_error"):
            nm = {"phot_g_mean_mag": "nbr_G", "parallax": "nbr_plx", "parallax_error": "nbr_plxe"}[c]
            out[nm] = np.where(j >= 0, S[c][jj], np.nan).astype(np.float32)
        S.pop(c)
    for t in ("U", "V"):
        for k, v in pairs[t].items():
            out[f"{t}_{k}"] = v
    out["flow_names"] = np.array([f[0] for f in flow]); out["flow_counts"] = np.array([f[1] for f in flow])
    row = np.full(nsid, -1, np.int32); row[i] = np.arange(len(i))
    out["row_of_star"] = row
    IO.atomic_savez(os.path.join(IO.WORK, "samples.npz"), **out)
    print(f"{IO.HDR}\n[S] evaluable {len(i)}; candidate flow " + "; ".join(f"{a}: {b}" for a, b in flow) +
          f"; U {len(pairs['U']['k1'])}, V {len(pairs['V']['k1'])}; theta vs CSV max |diff| "
          f"U {np.max(np.abs(pairs['U']['th'] - pairs['U']['th_csv'])):.4f}, V {np.max(np.abs(pairs['V']['th'] - pairs['V']['th_csv'])):.4f} "
          f"arcsec; rss {IO.rss_gb():.2f} GB; {time.time() - t0:.0f} s", flush=True)


if __name__ == "__main__":
    main()
