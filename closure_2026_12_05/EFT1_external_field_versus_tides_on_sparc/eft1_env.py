#!/usr/bin/env python3
"""EFT1 environment regressors (no residual is formed here).

Builds, per SPARC galaxy, from files already on disk (read only):
  U_chae_max, U_chae_no : log10 e_N,env of Chae et al. 2021 Table 3 (laneB_data/chae21_env.csv), maxclu / noclu,
                          with the table's quoted 1-sigma errors (dex).  e_N is in units of 1.2e-10 m/s^2 (their a0).
  U_kt, T_kt            : a LOCAL proxy built from the Kourkchi & Tully 2017 group catalogue (CFG393's data folder):
                          every KT2017 group (table 2) as a point mass of baryons M = 10^logMK / 6.41, summed as
                          the Newtonian vector field |sum G M d / |d|^3| (U_kt, log10 m/s^2) and the tidal-strength
                          proxy sum G M / |d|^3 (T_kt, log10 s^-2).  PROXY: groups as points, catalogue volume only
                          (V_LS < 3500 km/s), group distances (or V_LS / H0 with H0 from the catalogue's own groups),
                          separations floored at 50 kpc.  A galaxy that is the brightest of its group excludes its
                          own group; a member (not the brightest) keeps its host group, placed at the host's
                          brightest galaxy, with the member at the group distance (FCG1's projected separation).
                          Defined only for SPARC galaxies matched in KT2017 (CFG393 flag OK) with D <= 40 Mpc.
  member, host terms    : CFG393 / FCG1 membership; host-only uniform field and tide for members.
Usage: imported by eft1_inventory.py and eft1.py.  kappa = 1/2 and 5.41 FITTED; adopts nothing."""
import os, csv, math
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(HERE))
LANEB = os.path.join(REPO, "real_research", "reviews", "directional_efe_2026", "laneB_data")
CD = os.path.join(REPO, "campaign_fresh_gravity", "CFG393_group_catalogue_rar")
G = 6.674e-11; MSUN = 1.989e30; MPC = 3.0857e22; KPC = 3.0857e19
A0_CHAE = 1.2e-10
DMIN_KPC = 50.0          # separation floor (frozen)
DMAX_SPARC = 40.0        # Mpc: KT2017 volume edge 3500 km/s ~ 47 Mpc; frozen cap for the KT proxy
BARYON_DIV = 6.41        # group mass -> baryons (the record's 1 + 5.41; FCG1's host-baryon variant (b))


def fl(s):
    try:
        v = float(s)
        return v
    except (TypeError, ValueError):
        return float("nan")


def read_tsv(path):
    rows = []; hdr = None; skip = 0
    for line in open(path, encoding="utf-8", errors="replace"):
        if line.startswith("#") or not line.strip():
            continue
        tok = [t.strip() for t in line.rstrip("\n").split("\t")]
        if hdr is None:
            hdr = tok; skip = 2; continue
        if skip:
            skip -= 1; continue
        rows.append(dict(zip(hdr, tok)))
    return rows


def unitvec(ra, de):
    r, d = math.radians(ra), math.radians(de)
    return np.array([math.cos(d) * math.cos(r), math.cos(d) * math.sin(r), math.sin(d)])


def chae():
    out = {}
    for r in csv.DictReader(open(os.path.join(LANEB, "chae21_env.csv"))):
        out[r["galaxy"]] = dict(U_max=float(r["log_eN_maxclu"]), eU_max=float(r["e_log_eN_maxclu"]),
                                U_no=float(r["log_eN_noclu"]), eU_no=float(r["e_log_eN_noclu"]))
    return out


def perside():
    """Per-side asymmetry on disk: van Eymeren 2011 (signed, A = (v_rec - v_appr) / 2 v_c) and Ponomareva 2016
    (|dv| / vflat).  Returns {sparc_name: eps} with eps = |v_rec - v_appr| / v_c (van Eymeren eps_kin convention)."""
    eps = {}
    for r in csv.DictReader(open(os.path.join(LANEB, "vaneymeren2011_perside.csv"))):
        nm = "UGC%05d" % int(r["ugc"])
        eps[nm] = ("vE11", abs(fl(r["v_rec"]) - fl(r["v_appr"])) / fl(r["v_c"]))
    for r in csv.DictReader(open(os.path.join(LANEB, "ponomareva2016_perside.csv"))):
        v = fl(r["vflat"]) if fl(r["vflat"]) > 0 else fl(r["vmax"])
        if v > 0 and r["galaxy"] not in eps:
            eps[r["galaxy"]] = ("P16", fl(r["abs_dv_sides"]) / v)
    return eps


def kt_env(names, sparc_meta):
    """names: list of SPARC names; sparc_meta: name -> dict with D.  Returns name -> dict of KT proxies (nan if undefined)."""
    kt3 = {r["PGC"].strip(): r for r in read_tsv(os.path.join(CD, "data", "kt2017_table3.tsv"))}
    kt2 = read_tsv(os.path.join(CD, "data", "kt2017_table2.tsv"))
    pos = {r["Name"].strip(): (fl(r["_RAJ2000"]), fl(r["_DEJ2000"])) for r in read_tsv(os.path.join(CD, "data", "sparc_table1_pos.tsv"))}
    match = {r["sparc_name"]: r for r in csv.DictReader(open(os.path.join(CD, "cfg393_match_table.csv")))}
    # H0 from the catalogue's own groups with both a distance and V_LS
    rat = [fl(g["VLS"]) / fl(g["Dist"]) for g in kt2 if fl(g["Dist"]) > 1.0 and fl(g["VLS"]) > 500]
    H0 = float(np.median(rat))
    gid, gx, gm = [], [], []
    for g in kt2:
        D = fl(g["Dist"]); D = D if D == D and D > 0 else max(fl(g["VLS"]), 50.0) / H0
        lm = fl(g["logMK"])
        if not (lm == lm):
            continue
        gid.append(g["PGC1"].strip()); gx.append(unitvec(fl(g["_RA.icrs"]), fl(g["_DE.icrs"])) * D * MPC)
        gm.append(10 ** lm / BARYON_DIV * MSUN)
    gid = np.array(gid); gx = np.array(gx); gm = np.array(gm)
    gidx = {k: i for i, k in enumerate(gid)}
    out = {}
    nanrow = dict(U_kt=float("nan"), T_kt=float("nan"), U_host=float("nan"), T_host=float("nan"), member=float("nan"), kt=False)
    for nm in names:
        m = match.get(nm); D_s = sparc_meta[nm]["D"]
        if m is None or m["flag"] != "OK" or m["catalogue"] != "KT2017" or not (D_s <= DMAX_SPARC):
            out[nm] = dict(nanrow); continue
        s3 = kt3.get(m["pgc"]); own = m["group_pgc1"].strip()
        if s3 is None or own not in gidx:
            out[nm] = dict(nanrow); continue
        Dg = np.linalg.norm(gx[gidx[own]]) / MPC
        xg = unitvec(fl(s3["RAJ2000"]), fl(s3["DEJ2000"])) * Dg * MPC
        member = m["pgc"] != own
        keep = np.ones(len(gid), bool)
        keep[gidx[own]] = False
        dv = gx[keep] - xg; d = np.maximum(np.linalg.norm(dv, axis=1), DMIN_KPC * KPC)
        gvec = (G * gm[keep][:, None] * dv / d[:, None] ** 3).sum(0); tid = float(np.sum(G * gm[keep] / d ** 3))
        Uh = Th = 0.0
        if member:
            c3 = kt3.get(own)
            hx = unitvec(fl(c3["RAJ2000"]), fl(c3["DEJ2000"])) * Dg * MPC if c3 is not None else gx[gidx[own]]
            dh = hx - xg; dd = max(float(np.linalg.norm(dh)), DMIN_KPC * KPC); Mh = gm[gidx[own]]
            gh = G * Mh * dh / dd ** 3; gvec = gvec + gh; tid += G * Mh / dd ** 3
            Uh = math.log10(G * Mh / dd ** 2); Th = math.log10(G * Mh / dd ** 3)
        out[nm] = dict(U_kt=math.log10(float(np.linalg.norm(gvec))), T_kt=math.log10(tid),
                       U_host=Uh if member else float("nan"), T_host=Th if member else float("nan"),
                       member=1.0 if member else 0.0, kt=True, Dg=Dg)
    return out, H0
