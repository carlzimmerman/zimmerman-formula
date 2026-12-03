#!/usr/bin/env python3
"""DR4CP1 common machinery (criteria FROZEN_CRITERIA.md).  POST HOC, information only.

Loads sample U (250 pc, DR4SX1's sx1_sample_U.csv) or sample V (250-500 pc, DR4UX1's ux1_sample_V.csv), the per-star columns
for the mocks, and the NON-VELOCITY columns that define the cells and the clean set: RUWE_max, the fainter star's G, the
angular separation, and DR4CS1's Q2 over-luminosity flag (cs1_field.query_cuts' formula, from DR4CS1's committed field tables).
Mock skies: DR4SX1's conditioned-sky machinery (sx1_run imported via DR4SR1's sr1_skies, never edited; for V the conditioning
function cut_ok is replaced in memory by DR4UX1's shell version, distance window only).  This lane's hypotheses are added by
wrapping boost_add in memory: CMP (RUWE-linked companions, DR4OF1's term (d) at its joint fit sigma_d 0.100 km/s per axis,
mu 0.26) and BCMP (TP6 canonical boost on top of CMP).
kappa = 1/2 and 5.41 FITTED; footings never pooled; adopts nothing.
"""
import sys
sys.dont_write_bytecode = True
import csv, math, os
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, os.path.join(ROOT, "closure_2026_12_03/DR4SR1_slight_rise_templates"))
import sr1_skies as SK  # noqa: E402
sys.path.pop(0)
sys.path.insert(0, os.path.join(ROOT, "closure_2026_12_03/DR4CS1_shell_250_500pc"))
import cs1_field as CF  # noqa: E402  (read-only: load_tables, raw_bins, ridge_lookup, OVERLUM)
sys.path.pop(0)
SR, CM, H, wbp, nz = SK.SR, SK.CM, SK.H, SK.wbp, SK.nz
G, MSUN = SR.G, SR.MSUN

SCR = os.environ.get("CP1_SCR", "")
CAT = {"U": os.path.join(ROOT, "real_research/data/widebinaries/dr4_extract_bulk/sx1/sx1_sample_U.csv"),
       "V": os.path.join(SCR, "..", "..", "DR4UX1", "work", "ux1_sample_V.csv")}
EXTS = {"U": os.path.join(ROOT, "real_research/data/widebinaries/dr4_extract"),
        "V": os.path.join(ROOT, "real_research/data/widebinaries/dr4cs1_shell/side/real_research/data/widebinaries/dr4_extract")}
TABLES = {"U": os.path.join(ROOT, "closure_2026_12_03/DR4CS1_shell_250_500pc/cs1_field_250pc_tables.npz"),
          "V": os.path.join(ROOT, "closure_2026_12_03/DR4CS1_shell_250_500pc/post_build/out/cs1_field_shell_tables.npz")}
WIN = {"U": (0.0, 250.0), "V": (250.0, 500.0)}
EDGES = SR.EDGES_W[:13]          # 0.3 ... 30 kAU: 12 bins
CLOSE, MID = list(range(0, 5)), list(range(5, 12))
CMP_SIG, CMP_MU = 0.100, 0.26
NMIN_CLOSE, NMIN_MID = 150, 300   # frozen minimum counts per cell (pairs with 0.3-2 and 2-30 kAU)
THETA_CLEAN = 4.0


def rel(p):
    return os.path.relpath(p, ROOT) if p.startswith(ROOT) else os.path.basename(p)


def cut_ok_shell(o, star):
    """DR4UX1's cut_ok_shell, verbatim: DR4SX1's cut_ok with the distance window 250 <= d < 500."""
    p1, p2 = o["p1"], o["p2"]
    e1, e2 = star["parallax_error1"], star["parallax_error2"]
    with np.errstate(invalid="ignore", divide="ignore"):
        sd = np.hypot(1000 * e1 / p1 ** 2, 1000 * e2 / p2 ** 2)
        ok = (p1 > 0) & (p2 > 0) & (o["dist"] >= 250.0) & (o["dist"] < 500.0) & (p1 / e1 >= 40) & (p2 / e2 >= 40)
        ok &= np.abs(1000 / p1 - 1000 / p2) < np.minimum(4 * sd, 8)
        ok &= (o["sep_au"] > 300) & (o["sep_au"] < 100000) & (o["Mt"] > 0.464) & (o["Mt"] < 4.31)
        th = o["th"]
        ok &= np.abs(p1 - p2) / np.hypot(e1, e2) < np.where(th < 4, 6.0, 3.0)
        dmu, sdmu = SR.B.delta_mu_and_sigma(o["dE"], o["dN"], 0.0, 0.0, star["pmra_error1"], star["pmdec_error1"],
                                            star["pmra_error2"], star["pmdec_error2"])
        ok &= dmu < 0.44428 * p1 ** 1.5 * th ** -0.5 + 2 * sdmu
    return ok


def load_nonvel(sample):
    """pair columns WITHOUT any velocity: sep, masses, distance, sky position, ids, theta, RUWE_max, and per-star stage-A rows."""
    rows = list(csv.DictReader(open(CAT[sample])))
    fcol = lambda k: np.array([float(r[k]) for r in rows])
    c = {k: fcol(k) for k in ("sep_kAU", "M1_msun", "M2_msun", "d_pc", "l_gal", "b_gal", "pa_deg", "R_chance")}
    lo, hi = WIN[sample]
    assert np.all((c["d_pc"] >= lo) & (c["d_pc"] < hi)), "pair outside the sample's distance window"
    sid1 = np.array([int(r["source_id1"]) for r in rows]); sid2 = np.array([int(r["source_id2"]) for r in rows])
    ex = dict(theta=fcol("theta_arcsec"), ruwe_max=fcol("ruwe_max"), sid1=sid1, sid2=sid2, n=len(rows))
    del rows
    S = np.load(os.path.join(EXTS[sample], "stage_A.npz"))
    sid = S["source_id"]; o_ = np.argsort(sid)
    kk = {}
    for t, x in (("1", sid1), ("2", sid2)):
        k = o_[np.searchsorted(sid[o_], x)]
        assert np.all(sid[k] == x)
        kk[t] = k
    star = {}
    for f in ("parallax", "parallax_error", "pmra_error", "pmdec_error", "pmra_pmdec_corr", "phot_g_mean_mag", "pmra", "pmdec",
              "radial_velocity", "bp_rp", "ra", "dec", "ruwe"):
        col = S[f]
        for t in ("1", "2"):
            star[f + t] = np.asarray(col[kk[t]], float)
        del col
    del S, sid, o_
    ex["Gfaint"] = np.fmax(star["phot_g_mean_mag1"], star["phot_g_mean_mag2"])
    # Q2 over-luminosity per star (cs1_field.query_cuts' Q2 lines, against DR4CS1's committed field tables of this sample)
    T = CF.load_tables(TABLES[sample])
    q2 = {}
    for t in ("1", "2"):
        p = star["parallax" + t]
        Gm = star["phot_g_mean_mag" + t]; col = star["bp_rp" + t]
        _, _, iD, _ = CF.raw_bins(Gm, col, 1000.0 / p, T["drange"])
        MG = Gm + 5 * np.log10(p / 100.0)
        rq, lev = CF.ridge_lookup(T["ridge"], MG, col, iD, star["ra" + t], star["dec" + t])
        q2[t] = np.isfinite(rq) & (MG >= rq - CF.OVERLUM)
    ex["q2_pass"] = q2["1"] & q2["2"]
    ex["tables_sha"] = CF.sha256(TABLES[sample])
    return c, star, ex


def cells_of(ex, s):
    """frozen cells: RUWE_max terciles x fainter-star G terciles, edges = the sample's own terciles over its 0.3-30 kAU pairs;
    then the frozen merge rule.  Returns (labels per pair (-1 outside 0.3-30 kAU or unassigned), list of cell names, edges)."""
    inr = (s >= 0.3) & (s < 30.0)
    re_ = np.quantile(ex["ruwe_max"][inr], [1 / 3, 2 / 3]); ge_ = np.quantile(ex["Gfaint"][inr], [1 / 3, 2 / 3])
    ir = np.searchsorted(re_, ex["ruwe_max"], "left"); ig = np.searchsorted(ge_, ex["Gfaint"], "left")
    raw = np.where(inr, 3 * ir + ig, -1)      # cell r{ir}g{ig}; ir 0 = cleanest RUWE, ig 0 = brightest
    close = (s >= 0.3) & (s < 2.0); mid = (s >= 2.0) & (s < 30.0)
    groups = [[3 * a + b] for a in range(3) for b in range(3)]

    def counts(gr):
        m = np.isin(raw, gr)
        return int((m & close).sum()), int((m & mid).sum())
    # merge rule (frozen): while some group fails NMIN_CLOSE or NMIN_MID, take the failing group with the smallest close count
    # and merge it with the adjacent group in G inside the same RUWE tercile(s) (adjacent = G positions differ by one; if two,
    # the one with the smaller close count); if none is adjacent there, with the adjacent RUWE tercile's group at the same G
    # position(s) (if two, the smaller close count).  Stop when all pass or one group remains.
    def pos(h):
        return set(k // 3 for k in h), set(k % 3 for k in h)
    while True:
        bad = [g for g in groups if (counts(g)[0] < NMIN_CLOSE or counts(g)[1] < NMIN_MID)]
        if not bad or len(groups) == 1:
            break
        g = min(bad, key=lambda x: counts(x)[0])
        rg, gg = pos(g)
        cand = [h for h in groups if h is not g and pos(h)[0] == rg and min(abs(a - b) for a in pos(h)[1] for b in gg) == 1]
        if not cand:
            cand = [h for h in groups if h is not g and pos(h)[1] & gg and min(abs(a - b) for a in pos(h)[0] for b in rg) == 1]
        if not cand:
            cand = [h for h in groups if h is not g]
        other = min(cand, key=lambda h: counts(h)[0])
        groups = [h for h in groups if h is not g and h is not other] + [sorted(g + other)]
    groups = sorted(groups)
    lab = np.full(len(s), -1)
    names = []
    for i, gr in enumerate(groups):
        lab[np.isin(raw, gr)] = i
        names.append("+".join(f"r{k // 3}g{k % 3}" for k in gr))
    return lab, names, dict(ruwe=re_.tolist(), gfaint=ge_.tolist()), [counts(g) for g in groups]


def clean_mask(ex, s):
    """frozen clean set: cleanest RUWE tercile AND brightest fainter-star-G tercile (the cell edges) AND theta > 4 arcsec AND
    both stars pass DR4CS1's Q2 (not over-luminous)."""
    inr = (s >= 0.3) & (s < 30.0)
    re_ = np.quantile(ex["ruwe_max"][inr], [1 / 3, 2 / 3]); ge_ = np.quantile(ex["Gfaint"][inr], [1 / 3, 2 / 3])
    return (ex["ruwe_max"] <= re_[0]) & (ex["Gfaint"] <= ge_[0]) & (ex["theta"] > THETA_CLEAN) & ex["q2_pass"]
