#!/usr/bin/env python3
"""QW4_A4_HUD_JOIN: the G10c FRD1/HCR1 join, reconciled on sky positions.

Frozen in qwen_4_push/AGENTS_2026_12_11/QW4_A4_HUD_JOIN/FROZEN_CRITERIA.md (committed before this script).
Reads ONLY identifiers and sky positions (column allow-list: AGC/name, RA, Dec, graded, set/kind). No velocity,
width, mass or residual column of any catalogue is read. No network. Writes repo-relative paths only.

Run:  nice -n 15 python3 -I -B join_qw4_a4.py            (main run, controls included)
      nice -n 15 python3 -I -B join_qw4_a4.py --mutate   (MUTATE twins M1-M4)
"""

import csv
import hashlib
import json
import math
import os
import re
import subprocess
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
LANE = "qwen_4_push/AGENTS_2026_12_11/QW4_A4_HUD_JOIN"


def rel(p):
    """Repo-relative path for every printed line and every committed file."""
    return os.path.relpath(os.path.abspath(p), REPO)


def jsonify(o):
    if isinstance(o, np.bool_):
        return bool(o)
    if isinstance(o, np.integer):
        return int(o)
    if isinstance(o, np.floating):
        return float(o)
    raise TypeError("not JSON serializable: %r" % (o,))


P = print

# ---------------------------------------------------------------- pinned inputs
PIN = {
    "closure_2026_11_19/FRD1_frida_udg_sealed_prediction/prediction_table.csv":
        "6bc28f77ac26598d5e7600a16a775324166e3bbe66e6386257ef880620345a82",
    "closure_2026_11_19/FRD1_frida_udg_sealed_prediction/PREDICTION.md":
        "9ca24e1f453c1de8d98d7644d49b33fd4bed928c4a8089a9468289cc9ccf8154",
    "closure_2026_11_19/FRD1_frida_udg_sealed_prediction/inputs/leisman2017_table1_mrt.txt":
        "a5a1926664b5330dc7ab3e71dceb77ade89cc9e24b56b3977fb170aab9662c24",
    "closure_2026_11_19/FRD1_frida_udg_sealed_prediction/inputs/janowiecki2019_tableA_rows.tex":
        "afde37c4cfa2863e903de048cc850a78028d24869d652e4461d5366b0baac4b5",
    "closure_2026_11_19/HIW1_udg_hi_width_red_team/hiw1_table.csv":
        "7bcd6853fd23022180c82ea3d7da7d7c3c0c14ad85b5e236deb3313cea23656d",
    "closure_2026_12_08/HCR1_hud_joint_corner/hcr1_table.csv":
        "21ecdaebf28a24351e31f7ddc470970aa743caec6a136404976520a4603fc40b",
    "closure_2026_12_08/HCR1_hud_joint_corner/HCR1_CRITERIA.md":
        "c48dd9b848c43a3135f8877ab250d289d1b97b11033239c8b55b4ac4e0cf7fe0",
    "closure_2026_12_08/HCR1_hud_joint_corner/RESULT.md":
        "b97c2f7a8e81351d709da3f84922f9b492b3aea155cdada77dfd55ff7ea30818",
    "real_research/data/alfalfa_huds_leisman2017.tsv":
        "b07be422ab7df813aacff68d7fd344b4215d2753b0beec538d17591edbdad562",
    "closure_2026_12_09/RAW10_g10c_raw_hi/raw10_table.csv":
        "d6e8009349d3b686cf2afaa0aecc3a0d6a2dc109b97ec4220b4075a097ccd34c",
}

F_LEIS = "closure_2026_11_19/FRD1_frida_udg_sealed_prediction/inputs/leisman2017_table1_mrt.txt"
F_JANO = "closure_2026_11_19/FRD1_frida_udg_sealed_prediction/inputs/janowiecki2019_tableA_rows.tex"
F_PRED = "closure_2026_11_19/FRD1_frida_udg_sealed_prediction/prediction_table.csv"
F_HCR1 = "closure_2026_12_08/HCR1_hud_joint_corner/hcr1_table.csv"
F_HIW1 = "closure_2026_11_19/HIW1_udg_hi_width_red_team/hiw1_table.csv"
F_HUDT = "real_research/data/alfalfa_huds_leisman2017.tsv"
F_RAW10 = "closure_2026_12_09/RAW10_g10c_raw_hi/raw10_table.csv"

THETA = 10.000                      # arcsec, frozen primary radius
GRID = (1.0, 3.0, 10.0, 30.0, 60.0, 210.0)
K_KNN = 10                          # frozen primary kNN order
K_SENS = (5, 20)
N_MIN = 46                          # frozen power floor (0.27 dex/row, 1.25 sigma/sqrt(N))
TERM = ("qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; "
        "changes no gate word.")
EMPTY_SHA = "e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855"

ALLOW = {"agc", "ra", "dec", "graded", "set", "kind", "name", "src", "ra_sex", "dec_sex",
         "galaxy", "footing", "AGC", "RAJ2000", "DEJ2000"}
READ_FIELDS = {}


def sha_file(p):
    h = hashlib.sha256()
    with open(os.path.join(REPO, p), "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def sha_str(s):
    return hashlib.sha256(s.encode("utf-8")).hexdigest()


def track(fname, fields):
    READ_FIELDS[fname] = sorted(set(fields))
    bad = set(fields) - ALLOW
    if bad:
        raise SystemExit("column allow-list violated by %s: %s" % (fname, sorted(bad)))


def read_cols(path, wanted, header_pred=None, skip=0, delim=","):
    """Read ONLY the named columns: the other columns are never parsed into any object."""
    with open(os.path.join(REPO, path)) as f:
        lines = f.read().splitlines()
    i0 = next(i for i, ln in enumerate(lines) if header_pred(ln)) if header_pred else 0
    hdr = [h.strip() for h in lines[i0].split(delim)]
    idx = {w: hdr.index(w) for w in wanted}
    out = []
    for ln in lines[i0 + 1 + skip:]:
        if not ln.strip():
            continue
        p = ln.split(delim)
        out.append({w: p[idx[w]].strip() for w in wanted})
    track(path, wanted)
    return out


# ---------------------------------------------------------------- loaders
def load_frd1_graded():
    """Eight sealed graded objects: AGC numbers only (criterion 3a)."""
    rows = read_cols(F_PRED, ["galaxy", "footing", "graded"])
    return sorted({int(r["galaxy"].replace("AGC ", "").strip()) for r in rows
                   if r["footing"] == "canonical" and r["graded"] == "True"})


def load_frd1_all():
    """All twelve FRD1 objects (canonical rows), for the structural tests only."""
    rows = read_cols(F_PRED, ["galaxy", "footing"])
    return sorted({int(r["galaxy"].replace("AGC ", "").strip()) for r in rows if r["footing"] == "canonical"})


def load_leisman_mrt():
    """FRD1's transcription of Leisman+2017 Table 1 (fixed-width MRT): AGC, RAdeg, DEdeg."""
    d = {}
    with open(os.path.join(REPO, F_LEIS)) as f:
        for line in f:
            line = line.rstrip("\n").rstrip("\r")
            if len(line) < 23 or not line[0:6].strip().isdigit():
                continue
            agc = int(line[0:6])
            ra = float(line[7:15])
            dec = float(line[16:23])
            if not (0.0 <= ra < 360.0 and -90.0 <= dec <= 90.0):
                raise SystemExit("bad coordinate in %s: AGC %d %r %r" % (F_LEIS, agc, ra, dec))
            d[agc] = (ra, dec)
    track(F_LEIS, ["agc", "ra", "dec"])
    return d


def _sex(ra_s, dec_s):
    hh, mm, ss = [float(x) for x in ra_s.split(":")]
    sign = -1.0 if dec_s.strip().startswith("-") else 1.0
    dd, dm, ds = [float(x) for x in dec_s.replace("+", "").replace("-", "").split(":")]
    ra = 15.0 * (hh + mm / 60.0 + ss / 3600.0)
    dec = sign * (dd + dm / 60.0 + ds / 3600.0)
    return ra, dec


def load_janowiecki():
    """FRD1's transcription of Janowiecki+2019 Table A rows (sexagesimal J2000)."""
    d = {}
    with open(os.path.join(REPO, F_JANO)) as f:
        for line in f:
            if not line.startswith("HUDs-"):
                continue
            parts = [p.strip() for p in line.split("&")]
            agc = int(parts[1])
            ra, dec = _sex(parts[2], parts[3])
            d[agc] = (ra, dec)
    track(F_JANO, ["agc", "ra", "dec", "ra_sex", "dec_sex"])
    return d


def load_hud_tsv():
    """VizieR J/ApJ/842/133 Table 1: AGC, RAJ2000, DEJ2000 (decimal degrees)."""
    rows = read_cols(F_HUDT, ["AGC", "RAJ2000", "DEJ2000"],
                     header_pred=lambda ln: ln.startswith("recno\tAGC\tRAJ2000"),
                     skip=2, delim="\t")
    d = {}
    for r in rows:
        if not r["AGC"].isdigit():
            continue
        d[int(r["AGC"])] = (float(r["RAJ2000"]), float(r["DEJ2000"]))
    return d


def load_hcr1_names():
    return [int(r["name"].replace("AGC ", "").strip())
            for r in read_cols(F_HCR1, ["name"])]


def load_hiw1_sets():
    hud, frida = [], []
    for r in read_cols(F_HIW1, ["name", "set"]):
        (frida if r["set"] == "FRIDA" else hud).append(int(r["name"].replace("AGC ", "").strip()))
    return hud, frida


def load_raw10_kinds():
    """RAW10 cross-check only: AGC-named hud rows; non-AGC names (SPARC) are counted, not parsed."""
    hud, sparc, other = [], [], []
    for r in read_cols(F_RAW10, ["name", "kind"]):
        if not r["name"].startswith("AGC "):
            other.append(r["name"])
            continue
        (hud if r["kind"] == "hud" else sparc).append(int(r["name"].replace("AGC ", "").strip()))
    return hud, sparc, other


# ---------------------------------------------------------------- geometry
def unitvec(ra_deg, dec_deg):
    a = np.radians(np.asarray(ra_deg, dtype=float))
    d = np.radians(np.asarray(dec_deg, dtype=float))
    return np.stack([np.cos(d) * np.cos(a), np.cos(d) * np.sin(a), np.sin(d)], axis=-1)


def sep_arcsec(u1, u2):
    """Exact great-circle separation in arcsec; u1 (...,3) and u2 (...,3) broadcast."""
    chord = np.linalg.norm(np.asarray(u1) - np.asarray(u2), axis=-1)
    return np.degrees(2.0 * np.arcsin(np.clip(chord / 2.0, 0.0, 1.0))) * 3600.0


def pairs_within(theta_arcsec, ids_a, ra_a, dec_a, ids_b, ra_b, dec_b):
    ua, ub = unitvec(ra_a, dec_a), unitvec(ra_b, dec_b)
    s = sep_arcsec(ua[:, None, :], ub[None, :, :])
    ii, jj = np.where(s <= theta_arcsec)
    return [(ids_a[i], ids_b[j], float(s[i, j])) for i, j in zip(ii, jj)]


def box_area_deg2(ra, dec):
    ra = np.asarray(ra, dtype=float)
    dec = np.asarray(dec, dtype=float)
    dra = np.radians(ra.max() - ra.min())
    ds = math.sin(math.radians(dec.max())) - math.sin(math.radians(dec.min()))
    return abs(dra * ds) * (180.0 / math.pi) ** 2


# ---------------------------------------------------------------- main
def main(mutate=False):
    ok = True
    res = {"lane": "QW4_A4_HUD_JOIN", "wave": "2026-12-11", "mutate": bool(mutate),
           "theta_match_arcsec": THETA, "grid_arcsec": list(GRID), "k_knn": K_KNN, "n_min": N_MIN}

    P("=" * 78)
    P("QW4_A4_HUD_JOIN  G10c FRD1/HCR1 sky join%s" % ("  [MUTATE]" if mutate else ""))
    P("=" * 78)
    P("\n-- pinned inputs (sha256 checked at start; mismatch stops the run) --")
    pins = {}
    for p, want in PIN.items():
        got = sha_file(p)
        pins[p] = got
        flag = "OK  " if got == want else "FAIL"
        P("  %s %s  %s" % (flag, got[:16], p))
        if got != want:
            P("  pinned sha256 mismatch: %s" % p)
            ok = False
    if not ok:
        P("\nWord: NOT EVALUATED (pinned input changed)")
        return 2, res

    # ---- samples
    frd1 = load_frd1_graded()
    frd1_all = load_frd1_all()
    leis = load_leisman_mrt()
    jano = load_janowiecki()
    hudt = load_hud_tsv()
    hcr1 = load_hcr1_names()
    hiw1_hud, hiw1_frida = load_hiw1_sets()
    raw10_hud, raw10_sparc, raw10_other = load_raw10_kinds()

    P("\n-- samples (identifiers and positions only) --")
    P("  FRD1 sealed graded objects        : %d  %s" % (len(frd1), frd1))
    P("  Leisman+2017 parent rows          : %d  (%s)" % (len(leis), F_LEIS))
    P("  Janowiecki+2019 Table A rows      : %d  %s" % (len(jano), sorted(jano)))
    P("  Leisman VizieR Table 1 rows       : %d  (%s)" % (len(hudt), F_HUDT))
    P("  HCR1 105 rows                     : %d  (%s)" % (len(hcr1), F_HCR1))

    P("  HIW1 chain rows                   : %d HUD + %d FRIDA  (%s)" % (len(hiw1_hud), len(hiw1_frida), F_HIW1))
    P("  RAW10 rows                        : %d AGC-hud + %d AGC-sparc + %d non-AGC (SPARC)  (%s)"
      % (len(raw10_hud), len(raw10_sparc), len(raw10_other), F_RAW10))
    P("  FRD1 all twelve objects           : %d  %s" % (len(frd1_all), frd1_all))
    P("  set sizes test T1 (frozen: 115/105/9): |L|=%d |H|=%d |F|=%d  %s"
      % (len(leis), len(hcr1), len(hiw1_frida),
         "PASS" if (len(leis) == 115 and len(hcr1) == 105 and len(hiw1_frida) == 9) else "FAIL"))
    t1 = len(leis) == 115 and len(hcr1) == 105 and len(hiw1_frida) == 9

    # ---- positions
    pos_frd1, src_frd1, no_pos = {}, {}, []
    for a in frd1:
        if a in leis:
            pos_frd1[a] = leis[a]
            src_frd1[a] = "leisman_mrt"
        elif a in jano:
            pos_frd1[a] = jano[a]
            src_frd1[a] = "janowiecki_A"
        else:
            no_pos.append(a)

    pos_hud, miss_hud = {}, []
    for a in hcr1:
        if a in hudt:
            pos_hud[a] = hudt[a]
        else:
            miss_hud.append(a)

    P("\n-- K2 row resolution: every object carries a position --")
    P("  FRD1 without position: %d %s" % (len(no_pos), no_pos))
    P("  HCR1 rows without a parent position: %d %s" % (len(miss_hud), miss_hud))
    k2 = (len(no_pos) == 0) and (len(miss_hud) == 0) and len(pos_frd1) == 8 and len(pos_hud) == 105
    P("  K2 %s (threshold: 8/8 FRD1 and 105/105 HUDs carry a position)" % ("PASS" if k2 else "FAIL"))
    ok &= k2

    fa = [a for a in frd1 if a in pos_frd1]
    ra_f = np.array([pos_frd1[a][0] for a in fa])
    de_f = np.array([pos_frd1[a][1] for a in fa])
    ha = [a for a in hcr1 if a in pos_hud]
    ra_h = np.array([pos_hud[a][0] for a in ha])
    de_h = np.array([pos_hud[a][1] for a in ha])

    # ---- Q1: the frozen join
    P("  HUD sky range: RA %.3f to %.3f deg, Dec %.3f to %.3f deg (%d rows)"
      % (ra_h.min(), ra_h.max(), de_h.min(), de_h.max(), len(ha)))
    P("\n-- Q1 the frozen join: FRD1(8) x HCR1(105), theta = %.3f arcsec --" % THETA)
    pairs = pairs_within(THETA, fa, ra_f, de_f, ha, ra_h, de_h)
    P("  N pairs = %d ; N distinct FRD1 objects matched = %d" % (len(pairs), len({p[0] for p in pairs})))
    for p in pairs:
        P("    AGC %d <-> AGC %d  sep %.3f arcsec" % (p[0], p[1], p[2]))

    grid_counts = {}
    for t in GRID:
        grid_counts[t] = len(pairs_within(t, fa, ra_f, de_f, ha, ra_h, de_h))
    P("  sensitivity N(theta): %s"
      % "  ".join("%.0f\"=%d" % (t, grid_counts[t]) for t in GRID))
    k6 = all(grid_counts[GRID[i]] <= grid_counts[GRID[i + 1]] for i in range(len(GRID) - 1))
    P("  K6 radius monotonicity %s (threshold: N non-decreasing over the grid)"
      % ("PASS" if k6 else "FAIL"))
    ok &= k6

    # ---- S3 closest approaches
    ua, ub = unitvec(ra_f, de_f), unitvec(ra_h, de_h)
    S = sep_arcsec(ua[:, None, :], ub[None, :, :])
    near_i = np.argmin(S, axis=1)
    P("\n-- S3 closest approach of each sealed object to the 105 (arcsec; deg in brackets) --")
    closest = {}
    for k, a in enumerate(fa):
        d_as = float(S[k, near_i[k]])
        closest[a] = d_as
        P("  AGC %6d  nearest HUD AGC %6d  %12.3f arcsec  (%9.4f deg)" % (a, ha[near_i[k]], d_as, d_as / 3600.0))
    uu = sep_arcsec(ub[:, None, :], ub[None, :, :])
    np.fill_diagonal(uu, np.inf)
    nn = uu.min(axis=1)
    P("  internal HUD-HUD nearest neighbour: min %.3f arcsec, 5th pct %.3f, median %.3f"
      % (nn.min(), np.percentile(nn, 5), np.median(nn)))

    # ---- S2 expected random counts
    dr = np.sort(S, axis=1)
    kk = min(K_KNN, dr.shape[1])
    d_k = dr[:, kk - 1] / 3600.0                      # degrees
    rho_i = (kk - 1) / (math.pi * d_k ** 2)           # per deg^2
    cap = math.pi * (THETA / 3600.0) ** 2             # deg^2
    E1_i = rho_i * cap
    E1 = float(E1_i.sum())
    A_box = box_area_deg2(ra_h, de_h)
    rho2 = len(ha) / A_box
    E2 = float(len(fa) * rho2 * cap)
    P("\n-- S2 expected random-match count at %.3f arcsec --" % THETA)
    P("  density 1 (primary, conservative: kNN k=%d at each FRD1 position)" % K_KNN)
    P("    %-10s %10s %14s %14s" % ("AGC", "d_k [deg]", "rho_i [deg^-2]", "E_i"))
    for k, a in enumerate(fa):
        P("    %-10d %10.4f %14.6f %14.3e" % (a, d_k[k], rho_i[k], E1_i[k]))
    P("    E_1 = %.6e  (Poisson P(0) = exp(-E_1) = %.9f)" % (E1, math.exp(-E1)))
    sens = {}
    for kk2 in K_SENS:
        kk2 = min(kk2, dr.shape[1])
        e = float((((kk2 - 1) / (math.pi * (dr[:, kk2 - 1] / 3600.0) ** 2)) * cap).sum())
        sens[kk2] = e
        P("    k=%2d sensitivity: E = %.6e" % (kk2, e))
    P("  density 2 (global bounding box): A = %.2f deg^2, rho = %.6f deg^-2, E_2 = %.6e  P(0)=%.9f"
      % (A_box, rho2, E2, math.exp(-E2)))
    P("  free unit (Density 2): rho * cap = %e" % (len(fa) / A_box * cap))

    # ---- S4 internal duplicates
    def dups(ids, ra, dec, t):
        u = unitvec(ra, dec)
        m = sep_arcsec(u[:, None, :], u[None, :, :])
        np.fill_diagonal(m, np.inf)
        ii, jj = np.where(np.triu(m <= t, 1))
        return [(ids[i], ids[j], float(m[i, j])) for i, j in zip(ii, jj)]

    d105 = dups(ha, ra_h, de_h, THETA)
    Lids = sorted(leis)
    d115 = dups(Lids, [leis[a][0] for a in Lids], [leis[a][1] for a in Lids], THETA)
    P("\n-- S4 internal duplicate scan at %.3f arcsec (reported, no word) --" % THETA)
    P("  HUD-HUD pairs inside the 105 : %d %s" % (len(d105), d105))
    P("  HUD-HUD pairs inside Leisman 115: %d %s" % (len(d115), d115))

    # ---- P-arm parent provenance
    P("\n-- P-arm: where each sealed object lives on disk, and position identity --")
    parm = {}
    for a in frd1:
        if a in leis:
            s = sep_arcsec(unitvec(*leis[a]), unitvec(*pos_frd1[a]))
            parm[a] = {"parent": "leisman_mrt", "sep_arcsec": float(s)}
            P("  AGC %6d  parent leisman_mrt   position identity: %.3f arcsec" % (a, float(s)))
        elif a in jano:
            s = sep_arcsec(unitvec(*jano[a]), unitvec(*pos_frd1[a]))
            parm[a] = {"parent": "janowiecki_A", "sep_arcsec": float(s)}
            P("  AGC %6d  parent janowiecki_A  position identity: %.3f arcsec (only source)" % (a, float(s)))
        else:
            parm[a] = {"parent": "none", "sep_arcsec": None}
            P("  AGC %6d  parent NONE" % a)

    # ---- structural tests T2-T5 (frozen) and T5' (departure D1)
    H, F = set(hcr1), set(hiw1_frida)
    D = set(a for a in frd1 if a in leis)          # as frozen: the EIGHT graded objects
    D_all = set(a for a in frd1_all if a in leis)  # the twelve, for T5'
    t2 = len(H & F) == 0
    t3 = len(H & D_all) == 0
    rem = sorted(set(leis) - H - F)
    t4 = rem == [114905]
    t5 = D == (F | {114905})
    t5p = D_all == (F | {114905})
    P("\n-- structural tests T2-T5 (frozen) --")
    P("  T2 H&F empty: |H^F| = %d  %s" % (len(H & F), "PASS" if t2 else "FAIL"))
    P("  T3 H&D empty: |H^D_all| = %d  %s (D_all = the twelve FRD1 in L)" % (len(H & D_all), "PASS" if t3 else "FAIL"))
    P("  T4 L\\(H u F) = %s  %s" % (rem, "PASS" if t4 else "FAIL"))
    P("  T5 D = F u {114905}: |D|=%d, D-F=%s, F-D=%s  %s"
      % (len(D), sorted(D - F), sorted(F - D), "PASS" if t5 else "FAIL"))
    P("  T5 FAILS AS FROZEN: D was frozen as the eight GRADED objects, while F is the nine HIW1")
    P("  FRIDA rows, which include two ungraded FRD1 objects (AGC 103435, i=30; AGC 198540, i=27).")
    P("  T5' (DEPARTURE D1, same statement on the twelve): D_all = F u {114905}: |D_all|=%d,"
      % len(D_all))
    P("     D_all-F=%s, F-D_all=%s  %s"
      % (sorted(D_all - F), sorted(F - D_all), "PASS" if t5p else "FAIL"))
    structural = t1 and t2 and t3 and t4 and t5p

    # ---- hashes (frozen section 7) -- BEFORE any velocity path
    def agc_s(a):
        return "AGC%06d" % a

    setstr = "FRD1SET:" + ",".join(agc_s(a) for a in sorted(frd1))
    hash_set = sha_str(setstr)
    pair_strs = sorted("FRD1:%s|HUD:%s" % (agc_s(p[0]), agc_s(p[1])) for p in pairs)
    hash_pairs = [sha_str(s) for s in pair_strs]
    hash_empty = sha_str("")
    P("\n-- frozen hash rule (executed before any velocity path) --")
    P("  canonical sealed set string : %s" % setstr)
    P("  sha256(FRD1SET)             : %s  (prefix %s)" % (hash_set, hash_set[:16]))
    for k, a in enumerate(sorted(frd1)):
        h = sha_str("FRD1:" + agc_s(a))
        P("  FRD1:%s -> %s" % (agc_s(a), h[:16]))
    P("  pair hashes                 : %s" % (hash_pairs if hash_pairs else "NONE"))
    P("  sha256(empty string)        : %s  (must equal the frozen constant: %s)"
      % (hash_empty, "PASS" if hash_empty == EMPTY_SHA else "FAIL"))

    # K3 hash determinism via shasum
    tmp = os.path.join(HERE, "_scratch")
    os.makedirs(tmp, exist_ok=True)
    hp = os.path.join(tmp, "hashset.txt")
    with open(hp, "w") as f:
        f.write(setstr)
    out = subprocess.run(["shasum", "-a", "256", hp], capture_output=True, text=True).stdout.split()[0]
    k3 = (out == hash_set) and (hash_empty == EMPTY_SHA)
    P("  K3 hash determinism %s (threshold: hashlib == shasum, empty hash == frozen constant)"
      % ("PASS" if k3 else "FAIL"))
    ok &= k3

    # ---- S5 power of the join as a G10c instrument (arithmetic only; no data read)
    def sig_med(n):
        return 1.25 * 0.27 / math.sqrt(n)

    P("\n-- S5 what the join could decide, even if it were full (arithmetic only) --")
    P("  per-row scale 0.27 dex (HIW1 S_INC_HUD, hiw1.py line 27); sigma_median = 1.25*0.27/sqrt(N)")
    for n in (8, 20, 46, 105):
        P("    N=%3d: sigma_median = %.3f dex -> 2 sigma resolves %.3f dex (line 0.10)"
          % (n, sig_med(n), 2 * sig_med(n)))
    P("  the eight-object join has N_max = 8 < N_min = %d: NO OUTCOME of this join can score G10c" % N_MIN)

    # ---- K1 matcher identity (self-join)
    selfp = pairs_within(THETA, fa, ra_f, de_f, fa, ra_f, de_f)
    k1 = (len(selfp) == 8) and all(abs(p[2]) < 1e-9 for p in selfp)
    P("\n-- K1 matcher identity (FRD1 x FRD1 self-join) --")
    P("  pairs %d, max separation %.6f arcsec  %s (threshold: 8 pairs, all 0.000)"
      % (len(selfp), max(p[2] for p in selfp), "PASS" if k1 else "FAIL"))
    ok &= k1

    # ---- K4 expectation formula vs Monte Carlo
    # The frozen K4 asks for 50,000 draws at 10 arcsec. E_2 = 1.9e-6, so 50,000 draws expect
    # 0.1 hits: the frozen test has NO power at the frozen radius. It is run anyway and
    # reported as VACUOUS, and the powered version K4' (DEPARTURE D2) is run at 600 arcsec,
    # where the same formula predicts ~7e-3 pairs per draw; the 10 arcsec value then follows
    # from the exact theta^2 scaling of the same estimator.
    rng = np.random.default_rng(20261211)
    nd0 = 50000
    draws_ra = ra_h.min() + rng.random(nd0) * (ra_h.max() - ra_h.min())
    s_lo, s_hi = math.sin(math.radians(de_h.min())), math.sin(math.radians(de_h.max()))
    draws_de = np.degrees(np.arcsin(s_lo + rng.random(nd0) * (s_hi - s_lo)))
    ud = unitvec(draws_ra, draws_de)
    hits0 = int((sep_arcsec(ud[:, None, :], ub[None, :, :]) <= THETA).sum())
    P("\n-- K4 expectation formula vs Monte Carlo --")
    P("  frozen form: 50,000 draws at 10 arcsec -> %d hits; expected %.4f hits; VACUOUS"
      % (hits0, nd0 * E2))
    P("  (not a pass, not a failure: a 0.1-hit test cannot discriminate. DEPARTURE D2.)")

    tmc = 600.0
    nd = 1000000
    # Draw uniformly inside the HUD box PADDED by theta on every side. Then every cap of radius
    # theta around a HUD lies wholly inside the sampling region, so the identity
    # E[hits per draw] = N_hud * cap(theta) / A_padded is exact (no boundary clipping), and the
    # Monte Carlo tests the geometry engine and the normalisation without a box-edge bias.
    dt = tmc / 3600.0
    ra_lo_p, ra_hi_p = ra_h.min() - dt, ra_h.max() + dt
    s_lo_p = math.sin(math.radians(max(-89.9, de_h.min() - dt)))
    s_hi_p = math.sin(math.radians(min(89.9, de_h.max() + dt)))
    A_pad = (math.radians(ra_hi_p - ra_lo_p) * (s_hi_p - s_lo_p)) * (180.0 / math.pi) ** 2
    all_ra = ra_lo_p + rng.random(nd) * (ra_hi_p - ra_lo_p)
    all_de = np.degrees(np.arcsin(s_lo_p + rng.random(nd) * (s_hi_p - s_lo_p)))
    uall = unitvec(all_ra, all_de)
    hits = 0
    step = 20000
    for i0 in range(0, nd, step):
        hh = (sep_arcsec(uall[i0:i0 + step, None, :], ub[None, :, :]) <= tmc).sum(axis=1)
        hits += int(hh.sum())
    rate = hits / nd
    capmc = math.pi * (tmc / 3600.0) ** 2
    E_pred_draw = len(ha) * capmc / A_pad          # expected hits per draw, exact for the padded box
    sig_rate = math.sqrt(max(hits, 1)) / nd
    ratio = rate / E_pred_draw
    k4 = abs(ratio - 1.0) <= 4.0 * (sig_rate / E_pred_draw) + 1e-12
    E_mc_10 = len(fa) * rate * (THETA / tmc) ** 2
    P("  K4' (powered, 600 arcsec, %d draws in the theta-padded box, A_pad %.2f deg^2):"
      % (nd, A_pad))
    P("      hits %d, rate %.4e per draw, analytic %.4e per draw, ratio %.4f +- %.4f (4 sigma %.4f)  %s"
      % (hits, rate, E_pred_draw, ratio, sig_rate / E_pred_draw, 4 * sig_rate / E_pred_draw,
         "PASS" if k4 else "FAIL"))
    P("      implied total E at 10 arcsec (same rate, exact theta^2 scaling): %.3e vs S2 box %.3e"
      % (E_mc_10, E2))
    ok &= k4

    # ---- K5 allow-list
    k5 = all(set(v) <= ALLOW for v in READ_FIELDS.values())
    P("\n-- K5 column allow-list %s (threshold: every read field in {%s}) --"
      % ("PASS" if k5 else "FAIL", ",".join(sorted(ALLOW))))
    ok &= k5

    # ---- phase gate: velocities
    N = len(pairs)
    phase = 1
    P("\n-- phase gate (frozen section 7) --")
    if N == 0:
        P("  velocity columns read: NONE (N = 0: the E1 path is not entered)")
        k7 = True
    else:
        P("  N = %d >= 1: E1 would now be applied to the hashed rows.")
        P("  E1 implementation is a named stub in this lane (DEPARTURES D1): the run STOPS here")
        P("  rather than reading velocities without the HCR1 chain. Nothing is scored.")
        k7 = False
        phase = 1
    P("  K7 phase order %s (threshold: phase 1 completes and records before any velocity read)"
      % ("PASS" if k7 else "FAIL"))
    ok &= k7

    # ---- word
    P("\n-- word (frozen section 8) --")
    if not ok:
        word = "NOT EVALUATED (control failed)"
    elif N == 0:
        word = "JOIN EMPTY"
    elif N < N_MIN:
        word = "JOIN FOUND (%d pairs) + REPORTED ONLY (below N_min = %d)" % (N, N_MIN)
    else:
        word = "JOIN FOUND (%d pairs) + E1a above floor" % N
    P("  %s" % word)
    if N == 0:
        P("  statistics: N=0, E_1=%.2e (kNN k=%d), E_2=%.2e (box), P(0)=%.6f, theta=%.3f arcsec"
          % (E1, K_KNN, E2, math.exp(-E1), THETA))

    res.update({
        "termination": TERM,
        "phase": phase, "word": word, "N_pairs": N,
        "N_frd1_objects_matched": len({p[0] for p in pairs}),
        "pairs": [{"frd1": p[0], "hud": p[1], "sep_arcsec": p[2], "sha256": h}
                  for p, h in zip(pairs, hash_pairs)],
        "grid_counts": {str(k): v for k, v in grid_counts.items()},
        "closest_arcsec": {str(k): v for k, v in closest.items()},
        "nn_internal_hud": {"min": float(nn.min()), "p5": float(np.percentile(nn, 5)),
                            "median": float(np.median(nn))},
        "E1": E1, "E1_i": [float(x) for x in E1_i], "rho_i": [float(x) for x in rho_i],
        "d_k_deg": [float(x) for x in d_k], "k_sens": {str(k): v for k, v in sens.items()},
        "A_box_deg2": A_box, "rho_box": rho2, "E2": E2, "P0_E1": math.exp(-E1), "P0_E2": math.exp(-E2),
        "mc": {"hits_600": hits, "rate": rate, "ndraw": nd, "theta_mc_arcsec": tmc,
               "A_pad_deg2": A_pad, "E_per_draw": E_pred_draw, "ratio": ratio,
               "E_implied_10": E_mc_10, "frozen_hits_10": hits0},
        "dups_105": d105, "dups_115": d115,
        "parent": {str(k): v for k, v in parm.items()},
        "structural": {"T1": t1, "T2": t2, "T3": t3, "T4": t4, "T5_frozen": t5, "T5p": t5p,
                       "all": structural, "L_minus_H_minus_F": rem,
                       "D_graded_in_L": sorted(D), "D_all_in_L": sorted(D_all), "F": sorted(F)},
        "controls": {"K1": k1, "K2": k2, "K3": k3, "K4": k4, "K5": k5, "K6": k6, "K7": k7},
        "controls_pass": bool(ok and k1 and k2 and k3 and k4 and k5 and k6 and k7),
        "hashes": {"frd1set": hash_set, "frd1set_prefix": hash_set[:16], "pairs": hash_pairs,
                   "empty": hash_empty, "per_object": {agc_s(a): sha_str("FRD1:" + agc_s(a))[:16]
                                                       for a in sorted(frd1)}},
        "pins": pins, "read_fields": READ_FIELDS,
        "samples": {"frd1_graded": frd1, "n_leisman": len(leis), "n_janowiecki": len(jano),
                    "n_hcr1": len(hcr1), "n_hiw1_hud": len(hiw1_hud), "n_hiw1_frida": len(hiw1_frida),
                    "n_raw10_hud": len(raw10_hud), "n_raw10_sparc": len(raw10_sparc),
                    "frd1_in_leisman": sorted(D), "frd1_not_in_leisman": sorted(set(frd1) - D),
                    "frd1_in_hcr1": sorted(set(frd1) & H),
                    "frd1_in_hiw1_frida": sorted(set(frd1) & F),
                    "frd1_in_raw10": sorted(set(frd1) & set(raw10_hud))},
    })
    P("\n  (raw10 cross-check: %d of 8 sealed objects in RAW10's hud rows; %d in HCR1)"
      % (len(set(frd1) & set(raw10_hud)), len(set(frd1) & H)))
    P("")
    P(TERM)
    return (0 if res["controls_pass"] else 1), res


def mutate_run():
    """MUTATE twins M1-M4 (frozen section 9). Each must be CAUGHT."""
    P("=" * 78)
    P("QW4_A4_HUD_JOIN  MUTATE (twins M1-M4; each must be caught)")
    P("=" * 78)
    frd1 = load_frd1_graded()
    leis = load_leisman_mrt()
    jano = load_janowiecki()
    hudt = load_hud_tsv()
    hcr1 = load_hcr1_names()
    fa = [a for a in frd1 if a in leis or a in jano]
    ra_f = np.array([(leis if a in leis else jano)[a][0] for a in fa])
    de_f = np.array([(leis if a in leis else jano)[a][1] for a in fa])
    ha = list(hcr1)
    ra_h = np.array([hudt[a][0] for a in ha])
    de_h = np.array([hudt[a][1] for a in ha])

    base = pairs_within(THETA, fa, ra_f, de_f, ha, ra_h, de_h)
    P("\nbaseline (real catalogues, theta=%.3f): N = %d" % (THETA, len(base)))

    def inject(ra, dec, agc=999001):
        return ha + [agc], np.append(ra_h, ra), np.append(de_h, dec)

    # M1 planted true pair: +3.000 arcsec in Dec from the first sealed object
    d_dec = 3.0 / 3600.0
    ra_m1 = ra_f[0]
    de_m1 = de_f[0] + d_dec
    a1, r1, e1 = inject(ra_m1, de_m1)
    p1 = pairs_within(THETA, fa, ra_f, de_f, a1, r1, e1)
    m1 = [p for p in p1 if p[1] == 999001]
    m1_ok = len(m1) == 1 and abs(m1[0][2] - 3.0) < 0.01
    P("\nM1 planted true pair (+3.000 arcsec Dec, fresh AGC 999001)")
    P("  pairs found %d ; synthetic pair %s" % (len(p1), m1))
    P("  M1 %s (threshold: exactly one synthetic pair at 3.000 arcsec)"
      % ("CAUGHT" if m1_ok else "MISSED -- TWIN FAILED"))

    # M2 planted off-sky decoy: +30.000 arcsec Dec
    a2, r2, e2 = inject(ra_f[1], de_f[1] + 30.0 / 3600.0, 999002)
    p2 = pairs_within(THETA, fa, ra_f, de_f, a2, r2, e2)
    p2w = pairs_within(60.0, fa, ra_f, de_f, a2, r2, e2)
    m2_ok = (not [p for p in p2 if p[1] == 999002]) and any(p[1] == 999002 for p in p2w)
    P("\nM2 planted off-sky decoy (+30.000 arcsec Dec, fresh AGC 999002)")
    P("  at theta=10\": %d pairs total, decoy pairs %d" % (len(p2), len([p for p in p2 if p[1] == 999002])))
    P("  at theta=60\": decoy pairs %d %s" % (len([p for p in p2w if p[1] == 999002]),
                                              [p for p in p2w if p[1] == 999002]))
    P("  M2 %s (threshold: zero pairs at 10 arcsec, one pair at 60 arcsec)"
      % ("CAUGHT" if m2_ok else "MISSED -- TWIN FAILED"))

    # M3 exact duplicate entry (alias case) at 0.000 arcsec
    a3, r3, e3 = inject(ra_f[2], de_f[2], 999003)
    p3 = pairs_within(THETA, fa, ra_f, de_f, a3, r3, e3)
    m3 = [p for p in p3 if p[1] == 999003]
    m3_ok = len(m3) == 1 and m3[0][2] < 1e-9
    P("\nM3 planted duplicate entry (0.000 arcsec, fresh AGC 999003)")
    P("  synthetic pair %s" % m3)
    P("  M3 %s (threshold: one synthetic pair at 0.000 arcsec)"
      % ("CAUGHT" if m3_ok else "MISSED -- TWIN FAILED"))

    # M4 zero-radius control. The frozen sentence asked that a 0 arcsec radius LOSE the exact
    # duplicate; that is ill-posed under the frozen inclusive rule (s <= theta), because an exact
    # 0.000 arcsec duplicate has s = 0.0 and therefore matches at theta = 0. Recorded as D5; the
    # control's operative reading is: 0 pairs on the real catalogues, and the radius is inclusive
    # at equality (the exact duplicate and only it survives theta = 0).
    z = pairs_within(0.0, fa, ra_f, de_f, ha, ra_h, de_h)
    z3 = pairs_within(0.0, fa, ra_f, de_f, a3, r3, e3)
    m4_ok = (len(z) == 0) and (len([p for p in z3 if p[1] == 999003]) == 1)
    P("\nM4 zero-radius control (not a content twin; DEPARTURE D5)")
    P("  real catalogues at theta=0: %d pairs ; with M3 injected at theta=0: %d synthetic pairs"
      % (len(z), len([p for p in z3 if p[1] == 999003])))
    P("  M4 %s (frozen sentence: 'must lose M3's exact-duplicate pair' -- ill-posed, s=0.0 <= 0;"
      % ("CONTROL READS AS FROZEN-MODULO-D5" if m4_ok else "CONTROL FAILED"))
    P("     operative reading: 0 pairs on the real catalogues, radius inclusive at equality)")

    all_ok = m1_ok and m2_ok and m3_ok and m4_ok
    P("\nMUTATE record: %s" % ("ALL THREE CONTENT TWINS CAUGHT (M1-M3); M4 control reads as D5"
                                if all_ok else "TWIN FAILURE"))
    P("baseline after mutation is unchanged: N(real) = %d" % len(base))
    out = {"lane": "QW4_A4_HUD_JOIN", "mutate": True, "termination": TERM, "baseline_N": len(base),
           "M1": {"caught": m1_ok, "pairs": m1}, "M2": {"caught": m2_ok,
                                                       "at10": len([p for p in p2 if p[1] == 999002]),
                                                       "at60": len([p for p in p2w if p[1] == 999002])},
           "M3": {"caught": m3_ok, "pairs": m3},
           "M4": {"control_ok": m4_ok, "real_pairs_at_0": len(z),
                  "duplicate_pairs_at_0": len([p for p in z3 if p[1] == 999003]),
                  "note": "frozen sentence ill-posed; radius inclusive at equality (DEPARTURE D5)"},
           "all_caught": all_ok}
    with open(os.path.join(HERE, "QW4_A4_HUD_JOIN_mutate.json"), "w") as f:
        json.dump(out, f, indent=1, sort_keys=True, default=jsonify)
    return (0 if all_ok else 1), out


if __name__ == "__main__":
    if "--mutate" in sys.argv:
        code, out = mutate_run()
    else:
        code, out = main()
        with open(os.path.join(HERE, "QW4_A4_HUD_JOIN_results.json"), "w") as f:
            json.dump(out, f, indent=1, sort_keys=True, default=jsonify)
        P("\nQW4_A4_HUD_JOIN run complete: %s" % ("ALL CONTROLS PASS" if out.get("controls_pass") else "CONTROL FAILURE"))
    P(TERM)
    sys.exit(code)

# qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no
# gate word.
