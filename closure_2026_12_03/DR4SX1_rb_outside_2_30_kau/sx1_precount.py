#!/usr/bin/env python3
"""DR4SX1 pre-criteria look (run BEFORE FROZEN_CRITERIA.md was written): counts only, NO velocity.

What it reads: the builder's stage F (a, b, th, R for 307,244 candidates) and, from stage A, ONLY the non-velocity columns
(source_id, ra, dec, parallax, parallax_error, phot_g_mean_mag, ruwe, ipd_frac_multi_peak, b); the SFD A_V file; the G5 NSS
superset ids; the stage-G correlation cache ids.  It never reads pmra, pmdec or radial_velocity, and forms no v_perp, vtilde,
r_b or gamma.  The distance cut d < 250 pc (d = (1000/p1 + 1000/p2)/2, the builder's distance) is applied FIRST and asserted;
nothing at d >= 250 pc is used beyond that one comparison.

Prints, per projected-separation bin (0.1-200 kAU), the pairs left after each non-velocity cut of the frozen list (cuts 1-5,
6 = the bin itself, 7 RUWE, 8 ipd, 9 mass, A_V, R_chance), the angular separations, the RUWE / ipd failure fractions, the
expected chance pairs (sum of R) and whether cut 12 (G5 superset) and the vtilde-error cut (correlation cache) are covered.
kappa = 1/2 FITTED; footings never pooled; adopts nothing.  No line here says data confirm, support or rule out a theory.
"""
import sys
sys.dont_write_bytecode = True
import json, os, socket
import numpy as np


def _no_net(*a, **k):
    raise RuntimeError("network access forbidden (DR4SX1)")


socket.socket.connect = socket.socket.connect_ex = socket.create_connection = socket.getaddrinfo = _no_net
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
EXT = os.path.join(ROOT, "real_research/data/widebinaries/dr4_extract")
REL = os.path.join(ROOT, "dr4_push_2026_11_05/DP3_release_day/release_2026_12_02")
sys.path.insert(0, os.path.join(ROOT, "prep_2026/gaia_dr4_prep"))
import wide_binary_pipeline as wbp  # noqa: E402  (read-only: mass_of_MG)
sys.path.insert(0, os.path.join(ROOT, "prep_2026/gaia_dr4_prep/catalog_builder"))
import build_catalog as B  # noqa: E402  (read-only: ang_sep_arcsec)

EDGES = [0.1, 0.3, 0.5, 0.75, 1.0, 1.5, 2.0, 3.0, 5.0, 7.0, 10.0, 15.0, 20.0, 30.0, 40.0, 50.0, 70.0, 100.0, 200.0]
NONVEL = ("source_id", "ra", "dec", "parallax", "parallax_error", "phot_g_mean_mag", "ruwe", "ipd_frac_multi_peak", "b")


def main():
    out = {}
    F = np.load(os.path.join(EXT, "stage_F.npz"))
    a_all, b_all, R_all = F["a"], F["b"], F["R"]
    Az = np.load(os.path.join(EXT, "stage_A.npz"))
    S = {k: Az[k] for k in NONVEL}                       # non-velocity columns only
    p1, p2 = S["parallax"][a_all], S["parallax"][b_all]
    dist_all = 0.5 * (1000 / p1 + 1000 / p2)
    near = dist_all < 250.0                               # THE distance cut, first
    a, b, R = a_all[near], b_all[near], R_all[near]
    del p1, p2
    p1, p2 = S["parallax"][a], S["parallax"][b]
    dist = 0.5 * (1000 / p1 + 1000 / p2)
    assert np.all(dist < 250.0), "distance cut not applied"
    out["n_candidates"] = int(len(a_all)); out["n_d_lt_250"] = int(len(a))
    e1, e2 = S["parallax_error"][a], S["parallax_error"][b]
    sd = np.hypot(1000 * e1 / p1 ** 2, 1000 * e2 / p2 ** 2)
    th = B.ang_sep_arcsec(S["ra"][a], S["dec"][a], S["ra"][b], S["dec"][b])
    sk = 1000 / p1 * th / 1e3
    g1, g2 = S["phot_g_mean_mag"][a], S["phot_g_mean_mag"][b]
    M1 = wbp.mass_of_MG(g1 - 5 * np.log10(dist / 10)); M2 = wbp.mass_of_MG(g2 - 5 * np.log10(dist / 10))
    Mt = M1 + M2
    av = np.load(os.path.join(EXT, "AV_sfd98.npz"))["av"]
    sup = np.load(os.path.join(REL, "G5_superset_ids.npz"))["source_id"]
    cor = np.load(os.path.join(EXT, "stage_G_corr_primary.npz"))["source_id"]
    sid1, sid2 = S["source_id"][a], S["source_id"][b]
    cuts = [("|b|>15", np.abs(S["b"][a]) > 15), ("G<17 both", (g1 < 17) & (g2 < 17)),
            ("plx S/N>=40 both", (p1 / e1 >= 40) & (p2 / e2 >= 40)),
            ("plx consistency", np.abs(1000 / p1 - 1000 / p2) < np.minimum(4 * sd, 8)),
            ("RUWE<1.4 both", (S["ruwe"][a] < 1.4) & (S["ruwe"][b] < 1.4)),
            ("ipd<=2 both", (S["ipd_frac_multi_peak"][a] <= 2) & (S["ipd_frac_multi_peak"][b] <= 2)),
            ("mass range", (Mt > 0.464) & (Mt < 4.31)),
            ("A_V<0.5", (av[a] < 0.5) & (av[b] < 0.5)),
            ("R_chance<0.01", R < 0.01)]
    base5 = cuts[0][1] & cuts[1][1] & cuts[2][1] & cuts[3][1]
    rows = []
    lines = ["DR4SX1 pre-criteria counts (NO velocity read; d < 250 pc applied first and asserted)",
             f"  candidates {len(a_all):,d}; d < 250 pc {len(a):,d}",
             "  bin kAU      | after cuts 1-5 | +RUWE | +ipd | +mass | +A_V | +R<0.01 | theta med (5%) arcsec | RUWE fail | ipd fail | sum R (final) | cut12 cov | corr cov"]
    for lo, hi in zip(EDGES[:-1], EDGES[1:]):
        inb = (sk >= lo) & (sk < hi)
        m = inb.copy(); seq = {}
        for name, c in cuts:
            m = m & c; seq[name] = int(m.sum())
        m5 = inb & base5
        ruwe_fail = float(np.mean(~cuts[4][1][m5])) if m5.any() else float("nan")
        ipd_fail = float(np.mean(~cuts[5][1][m5 & cuts[4][1]])) if (m5 & cuts[4][1]).any() else float("nan")
        thm = th[m] if m.any() else np.array([np.nan])
        cov12 = float(np.mean(np.isin(sid1[m], sup) & np.isin(sid2[m], sup))) if m.any() else float("nan")
        covc = float(np.mean(np.isin(sid1[m], cor) & np.isin(sid2[m], cor))) if m.any() else float("nan")
        r = dict(lo=lo, hi=hi, after_1_5=int(m5.sum()), seq=seq, n_final=int(m.sum()), theta_med=float(np.median(thm)),
                 theta_p05=float(np.percentile(thm, 5)), ruwe_fail=ruwe_fail, ipd_fail=ipd_fail, sumR=float(np.sum(R[m])),
                 cut12_coverage=cov12, corr_coverage=covc, d_med=float(np.median(dist[m])) if m.any() else float("nan"))
        rows.append(r)
        lines.append(f"  {lo:6.2f}-{hi:6.2f} | {m5.sum():7d} | {seq['RUWE<1.4 both']:6d} | {seq['ipd<=2 both']:6d} | {seq['mass range']:6d} | "
                     f"{seq['A_V<0.5']:6d} | {seq['R_chance<0.01']:6d} | {r['theta_med']:7.2f} ({r['theta_p05']:6.2f}) | {ruwe_fail:5.3f} | "
                     f"{ipd_fail:5.3f} | {r['sumR']:7.2f} | {cov12:5.3f} | {covc:5.3f}")
    # RUWE / ipd failure against angular separation (cuts 1-5 passed, any separation 0.1-30 kAU)
    lines.append("  RUWE / ipd failure fraction by angular separation (pairs past cuts 1-5, 0.1 <= s < 30 kAU):")
    tb = [0.5, 1.0, 1.5, 2.0, 3.0, 4.0, 6.0, 10.0, 20.0, 1e9]
    m5 = base5 & (sk >= 0.1) & (sk < 30)
    out["theta_rows"] = []
    for lo, hi in zip(tb[:-1], tb[1:]):
        mm = m5 & (th >= lo) & (th < hi)
        if not mm.any():
            continue
        rf = float(np.mean(~cuts[4][1][mm])); jf = float(np.mean(~cuts[5][1][mm]))
        out["theta_rows"].append(dict(lo=lo, hi=hi, n=int(mm.sum()), ruwe_fail=rf, ipd_fail=jf))
        lines.append(f"    theta {lo:5.1f}-{hi:7.1f} arcsec: n {mm.sum():6d}  RUWE>=1.4 (either) {rf:5.3f}  ipd>2 (either) {jf:5.3f}")
    out["rows"] = rows
    out["note"] = "counts only; no velocity read; kappa = 1/2 FITTED; footings never pooled; adopts nothing"
    json.dump(out, open(os.path.join(HERE, "sx1_precount.json"), "w"), indent=1)
    lines.append("kappa = 1/2 FITTED; footings never pooled; adopts nothing. No line here says data confirm, support or rule out a theory.")
    open(os.path.join(HERE, "sx1_precount.out"), "w").write("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
