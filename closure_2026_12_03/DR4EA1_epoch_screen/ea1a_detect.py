"""DR4EA1 phase A detector, step S5 (frozen criteria; draft sections 1 and 2; DEPARTURES.md D-EA1-01..).

No pair velocity, no v_perp_kms, no proper-motion difference and no catalogue star's proper motion is read here: catalogue
components get their parallax fit only (their fitted proper motions are not kept); the K1 reproduction check uses field
stars. kappa = 1/2 FITTED; footings never pooled; nothing adopted.

Subcommands (all write small JSON / text outputs beside this file and larger tables in the gitignored data directory):
  build      parse every delivered DataLink batch (raw/*.ecsv.gz) into compact per-transit arrays and per-star fits
             (5p / 7p / 9p, D1 D2 D3) -> data/stars.npz (incremental: a batch is parsed once)
  calibrate  section 1.3 null calibration from field stars only: cells (G 0.5 mag, BP-RP 0.5 mag, usable transits
             <40 / 40-59 / 60-79 / >=80, k2 terciles of the field), merged first in BP-RP then in G (D-EA1-03 hierarchy);
             k1 k2 k3 per cell; flags at FAR 0.3 / 1 / 3 / 10 % (3 % primary); P5 -> s5_calibration.json
  controls   P1-P4 with the frozen pass marks -> s5_controls.json
  kchecks    K1 (1,000 field stars reproduce the DR4 catalogue astrometry), T3 (sin / cos swapped: K1 must FAIL),
             K2 (coverage of the 14,832 catalogue components), counts -> s5_kchecks.json
  inject     section 2.2 injection map on the injection subset, T1 (shuffled times), T2 (planted acceleration), the
             comparison with the planning grid (factor 2 in m50 at P = 1-30 yr) -> s5_injection.json, data/inj_map.npz
  s5         all of the above in order, then S5_SUMMARY.md and s5_hashes.json (K3)
  prune      O5: after S5 is committed, raw rows of field stars outside the injection subset are deleted (raw A3 / K0 batch
             files are rewritten to the injection-subset rows only)
"""
import sys
sys.dont_write_bytecode = True
import argparse, gzip, hashlib, io, json, math, os, time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
DATA = Path(os.environ.get("EA1_DATA", str(REPO / "real_research" / "data" / "widebinaries" / "dr4ea1")))   # override: code tests only
RAW, COMP = DATA / "raw", DATA / "compact"
EXT = REPO / "real_research" / "data" / "widebinaries" / "dr4_extract"
DRAFT = REPO / "closure_2026_12_03" / "DR4EA1_epoch_astrometry_companion_screen_DRAFT"
sys.path.insert(0, str(HERE))
import ea1a_core as C                                                          # noqa: E402
sys.path.insert(0, str(REPO / "prep_2026" / "gaia_dr4_prep"))
import wide_binary_pipeline as wbp                                             # noqa: E402  (read-only: mass-magnitude relation)
sys.path.insert(0, str(DRAFT))
import ea1_engine as E                                                         # noqa: E402  (read-only: kepler_offsets)
sys.path.pop(0); sys.path.pop(0)

FARS = (0.003, 0.01, 0.03, 0.10)
FAR = 0.03
MIN_CELL = 500
NPROC = 4
SEED_INJ_DRAW, SEED_T2, SEED_T1 = 20261210, 20261211, 20261212               # implementation seeds, D-EA1-03
M2_GRID = np.array([0.01, 0.02, 0.05, 0.1, 0.2, 0.5])
P_GRID = np.logspace(-1, 3, 13)
G_EDGES = np.array([4.5, 5.5, 6.5, 7.5, 8.5, 9.5, 10.5, 11.5, 12.5, 13.5, 14.5, 15.5, 16.5, 17.0])
D_EDGES = np.array([25.0, 75.0, 125.0, 200.0, 250.0])
N_PER = 50
HDR = ("DR4EA1 phase A. kappa = 1/2 FITTED; footings never pooled; nothing adopted. The screen cannot separate Newton from a "
       "10 % boost at 3 sigma (draft section 5).")


def utc():
    return time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())


def sha256_file(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def jdump(obj, name):
    p = HERE / name
    tmp = p.with_suffix(".tmp")
    tmp.write_text(json.dumps(obj, indent=1, default=lambda x: x.item() if hasattr(x, "item") else str(x)))
    os.replace(tmp, p)
    return p


def chi2_isf(p, dof):
    from scipy.stats import chi2
    return chi2.isf(p, dof)


def chi2_median(dof):
    from scipy.stats import chi2
    return chi2.median(dof)


# ------------------------------------------------------------------------------------------------ build
FIT_KEYS = ("n_tr", "ok", "D1", "D2", "D3", "nu", "k2s", "plx", "e_plx", "pmra", "pmdec", "e_pmra", "e_pmdec",
            "ga", "gd", "e_ga", "e_gd", "chi2_5")
META_KEYS = ("n_rows", "mp", "bl", "exn")


def _parse_one(path):
    name = Path(path).name.replace(".ecsv.gz", "")
    out = COMP / f"{name}.npz"
    if out.exists() and out.stat().st_mtime >= Path(path).stat().st_mtime:
        return str(out)
    P = C.read_batch(path)
    sids = np.array(sorted(P), dtype=np.int64)
    off = [0]; cols = {k: [] for k in ("t", "w", "s", "th", "fw")}
    fits = {k: [] for k in FIT_KEYS}; meta = {k: [] for k in META_KEYS}
    for sid in sids:
        d = P[sid]
        for k in cols:
            cols[k].append(d[k])
        off.append(off[-1] + len(d["t"]))
        f = C.fit_star(d)
        for k in FIT_KEYS:
            fits[k].append(f.get(k, np.nan) if k != "ok" else f["ok"])
        for k in META_KEYS:
            meta[k].append(d[k])
    arr = {k: (np.concatenate(v) if v else np.zeros(0)) for k, v in cols.items()}
    arr.update(sid=sids, off=np.array(off, np.int64))
    arr.update({"f_" + k: np.array(v, dtype=bool if k == "ok" else np.float64) for k, v in fits.items()})
    arr.update({"m_" + k: np.array(v, dtype=np.float64) for k, v in meta.items()})
    tmp = str(out)[:-4] + ".part.npz"
    np.savez(tmp, **arr); os.replace(tmp, out)
    return str(out)


def membership():
    B = np.load(DATA / "samples_base.npz")
    M = {"cat": B["cat"], "field": B["field_sorted"], "inj": B["inj"], "field_order": B["field_order"],
         "p3": B["p3"], "p4": B["p4"], "p4_cat": B["p4_cat"], "p4_field": B["p4_field"]}
    cp = DATA / "samples_controls.npz"
    if cp.exists():
        Cn = np.load(cp)
        M.update(ctrl=Cn["ctrl_order"], p1=Cn["p1"], p2=Cn["p2"])
    else:
        M.update(ctrl=np.zeros(0, np.int64), p1=np.zeros(0, np.int64), p2=np.zeros(0, np.int64))
    return M


def build(log=print):
    import multiprocessing as mp
    COMP.mkdir(parents=True, exist_ok=True)
    files = sorted(str(p) for p in RAW.glob("*.ecsv.gz"))
    log(f"[build] {len(files)} delivered batch files")
    with mp.get_context("fork").Pool(NPROC) as pool:
        outs = list(pool.imap(_parse_one, files, chunksize=4))
    parts = [np.load(o) for o in outs]
    sid = np.concatenate([p["sid"] for p in parts]) if parts else np.zeros(0, np.int64)
    first = np.unique(sid, return_index=True)[1]
    tab = {"source_id": sid[first]}
    for k in FIT_KEYS:
        tab[k] = np.concatenate([p["f_" + k] for p in parts])[first]
    for k in META_KEYS:
        tab[k] = np.concatenate([p["m_" + k] for p in parts])[first]
    src = np.concatenate([np.full(len(p["sid"]), i, np.int32) for i, p in enumerate(parts)])[first]
    tab["batch_file"] = np.array([Path(outs[i]).name for i in src])
    M = membership()
    for k in ("cat", "field", "inj", "ctrl", "p1", "p2", "p3", "p4"):
        tab["in_" + k] = np.isin(tab["source_id"], M[k])
    # catalogue columns from the base extract (no proper motion of a catalogue component is kept)
    S = np.load(EXT / "stage_A.npz")
    ss = S["source_id"]; o = np.argsort(ss); pos = np.searchsorted(ss[o], tab["source_id"])
    pos = np.clip(pos, 0, len(ss) - 1); found = ss[o][pos] == tab["source_id"]
    ix = o[pos]
    for k in ("phot_g_mean_mag", "bp_rp", "parallax", "parallax_error", "ruwe", "ipd_frac_multi_peak"):
        v = np.asarray(S[k], np.float64)[ix]; v[~found] = np.nan; tab["cat_" + k] = v
    for k in ("pmra", "pmdec", "pmra_error", "pmdec_error"):
        v = np.asarray(S[k], np.float64)[ix]; v[~found | tab["in_cat"]] = np.nan; tab["cat_" + k] = v
    for k in ("pmra", "pmdec", "e_pmra", "e_pmdec", "ga", "gd"):
        tab[k] = np.where(tab["in_cat"], np.nan, tab[k])
    tab["in_extract"] = found
    np.savez(DATA / "stars.npz", **tab)
    log(f"[build] stars {len(tab['source_id']):,}; evaluable {int(tab['ok'].sum()):,}; catalogue {int(tab['in_cat'].sum()):,}; "
        f"field {int(tab['in_field'].sum()):,}; injection {int(tab['in_inj'].sum()):,}; controls {int(tab['in_ctrl'].sum()):,}")
    return tab


def load_compact(names_needed=None):
    """{source_id: dict(t, w, s, th, fw)} for the stars of the given compact files (all files if None)."""
    out = {}
    files = sorted(COMP.glob("*.npz")) if names_needed is None else [COMP / n for n in sorted(set(names_needed))]
    for f in files:
        z = np.load(f)
        off = z["off"]
        for i, sid in enumerate(z["sid"]):
            sl = slice(off[i], off[i + 1])
            out.setdefault(int(sid), {k: z[k][sl] for k in ("t", "w", "s", "th", "fw")})
    return out


# ------------------------------------------------------------------------------------------------ calibrate
def ntr_class(n):
    return np.select([n < 40, n < 60, n < 80], [0, 1, 2], 3)


def _bin(x, w):
    b = np.floor(np.asarray(x, float) / w)
    return np.where(np.isfinite(b), b, -999).astype(np.int64)


LEVELS = (("G0.5", 0.5, 0.5), ("G0.5", 0.5, 1.0), ("G0.5", 0.5, 2.0), ("G0.5", 0.5, None),
          ("G1.0", 1.0, None), ("G2.0", 2.0, None), ("Gall", None, None))


def assign_cells(T, field):
    """Hierarchy (D-EA1-03): BP-RP merged first (0.5 -> 1.0 -> 2.0 -> all), then G (0.5 -> 1.0 -> 2.0 -> all), with the
    transit class and the k2 tercile kept; last resort all stars in one cell. A star takes the first level whose cell holds
    >= 500 evaluable field stars."""
    n = len(T["source_id"])
    k2 = T["k2s"]
    q = np.nanquantile(k2[field], [1 / 3, 2 / 3])
    kt = np.where(np.isfinite(k2), np.digitize(k2, q), 1).astype(np.int64)
    nt = ntr_class(T["n_tr"]).astype(np.int64)
    G, c = T["cat_phot_g_mean_mag"], T["cat_bp_rp"]
    level = np.full(n, -1); key = np.full(n, -1, np.int64)
    specs = []
    for li, (_, gw, cw) in enumerate(LEVELS + (("all", None, None),)):
        gb = _bin(G, gw) if gw else np.zeros(n, np.int64)
        cb = _bin(c, cw) if cw else np.zeros(n, np.int64)
        if li < len(LEVELS):
            cols = np.vstack([gb, cb, nt, kt]).T
        else:
            cols = np.zeros((n, 1), np.int64)
        u, inv = np.unique(cols, axis=0, return_inverse=True)
        inv = inv.ravel()
        cnt = np.bincount(inv[field], minlength=len(u))
        take = (level < 0) & (cnt[inv] >= MIN_CELL) if li < len(LEVELS) else (level < 0)
        level[take] = li; key[take] = inv[take]
        specs.append((u, gw, cw))
    return level, key, specs, q


def calibrate(T, log=print):
    field = T["in_field"] & T["ok"]
    ev = T["ok"]
    level, key, specs, q = assign_cells(T, field)
    cell = level * 10_000_000 + key
    k1 = np.full(len(cell), np.nan); k2 = k1.copy(); k3 = k1.copy()
    m2 = chi2_median(2)
    nu_safe = np.where(ev & np.isfinite(T["nu"]) & (T["nu"] > 0), T["nu"], 1.0)
    d3n = np.where(ev, T["D3"] / chi2_median(nu_safe), np.nan)
    cells = {}
    for cv in np.unique(cell[ev]):
        mf = field & (cell == cv); ms = cell == cv
        a, b, cc = np.median(T["D1"][mf]) / m2, np.median(T["D2"][mf]) / m2, np.median(d3n[mf])
        k1[ms], k2[ms], k3[ms] = a, b, cc
        cells[int(cv)] = dict(level=int(cv // 10_000_000), n_field=int(mf.sum()), n_stars=int((ms & ev).sum()), k1=a, k2=b, k3=cc)
    flags = {}
    for far in FARS:
        p = far / 3
        t2 = chi2_isf(p, 2)
        thr3 = np.where(ev, chi2_isf(p, nu_safe), np.inf)
        f1 = T["D1"] / k1 > t2; f2 = T["D2"] / k2 > t2; f3 = T["D3"] / k3 > thr3
        fl = ev & (f1 | f2 | f3)
        flags[far] = dict(any=fl, d1=ev & f1, d2=ev & f2, d3=ev & f3)
    for cv, cd in cells.items():
        mf = field & (cell == cv)
        cd["field_flagged"] = {str(f): float(flags[f]["any"][mf].mean()) for f in FARS}
        lv, kk = cv // 10_000_000, cv % 10_000_000
        u, gw, cw = specs[lv]
        if lv < len(LEVELS):
            gb, cb, nt, kt = (int(x) for x in u[kk])
            cd["G"] = None if gw is None else [gb * gw, (gb + 1) * gw]
            cd["BP_RP"] = None if cw is None else ([cb * cw, (cb + 1) * cw] if cb != -999 else "missing")
            cd["transits"] = ["<40", "40-59", "60-79", ">=80"][nt]
            cd["k2_tercile"] = int(kt)
        else:
            cd["G"] = cd["BP_RP"] = cd["transits"] = cd["k2_tercile"] = "all"
    frac = {str(f): float(flags[f]["any"][field].mean()) for f in FARS}
    p5 = FAR <= frac[str(FAR)] <= FAR + 0.25
    res = dict(header=HDR, utc=utc(), n_field_evaluable=int(field.sum()), n_field_fetched=int(T["in_field"].sum()),
               n_field_not_evaluable=int((T["in_field"] & ~T["ok"]).sum()), k2_tercile_edges=q.tolist(),
               cell_levels=[f"{a} / BP-RP {'all' if c is None else c}" for a, _, c in LEVELS] + ["all stars"],
               n_cells=len(cells), field_flagged_fraction=frac,
               field_flagged_by_statistic={str(f): {s: float(flags[f][s][field].mean()) for s in ("d1", "d2", "d3")} for f in FARS},
               k_median_over_field_stars={"k1": float(np.nanmedian(k1[field])), "k2": float(np.nanmedian(k2[field])),
                                          "k3": float(np.nanmedian(k3[field]))},
               P5=dict(rule=f"field flagged fraction at FAR {FAR} between {FAR} and {FAR + 0.25}", value=frac[str(FAR)],
                       result="PASS" if p5 else "FAIL (STOP: calibration fault)"),
               cells=cells)
    jdump(res, "s5_calibration.json")
    np.savez(DATA / "flags.npz", source_id=T["source_id"], cell=cell, k1=k1, k2=k2, k3=k3,
             **{f"flag_{f}": flags[f]["any"] for f in FARS}, **{f"flag_{f}_{s}": flags[f][s] for f in FARS for s in ("d1", "d2", "d3")})
    log(f"[calibrate] field evaluable {int(field.sum()):,}; cells {len(cells)}; field flagged at FAR 3 % {frac[str(FAR)]:.4f}; "
        f"P5 {'PASS' if p5 else 'FAIL'}")
    return res, dict(cell=cell, k1=k1, k2=k2, k3=k3, flags=flags, field=field, p5=p5)


# ------------------------------------------------------------------------------------------------ controls
def controls(T, cal, log=print):
    fl = cal["flags"][FAR]["any"]; ev = T["ok"]; field = cal["field"]; cell = cal["cell"]
    cf = {}
    for cv in np.unique(cell[field]):
        cf[int(cv)] = float(fl[field & (cell == cv)].mean())
    gb = _bin(T["cat_phot_g_mean_mag"], 0.5)
    gf = {int(g): float(fl[field & (gb == g)].mean()) for g in np.unique(gb[field])}
    ruwe = T["cat_ruwe"]
    out = {"header": HDR, "utc": utc(), "FAR": FAR}
    allpass = True
    for name, mem, mark in (("P1", "in_p1", ("abs", 0.70)), ("P2", "in_p2", ("abs", 0.70)),
                            ("P3", "in_p3", ("cells", 3.0)), ("P4", "in_p4", ("G", 2.0))):
        m = T[mem] & (T["in_ctrl"] | T["in_cat"] | T["in_field"])
        me = m & ev
        n, nf = int(me.sum()), int(fl[me].sum())
        frac = nf / n if n else float("nan")
        r = dict(n_fetched=int(m.sum()), n_evaluable=n, n_not_evaluable=int((m & ~ev).sum()), n_flagged=nf, flagged_fraction=frac,
                 flagged_fraction_ruwe_lt_1p4=float(fl[me & (ruwe < 1.4)].mean()) if (me & (ruwe < 1.4)).any() else None,
                 flagged_fraction_ruwe_ge_1p4=float(fl[me & (ruwe >= 1.4)].mean()) if (me & (ruwe >= 1.4)).any() else None,
                 flagged_fraction_other_fars={str(f): float(cal["flags"][f]["any"][me].mean()) if n else None for f in FARS})
        if mark[0] == "abs":
            r["pass_mark"] = f"flagged fraction >= {mark[1]}"; ok = n > 0 and frac >= mark[1]
        elif mark[0] == "cells":
            exp = float(np.mean([cf.get(int(c), np.nan) for c in cell[me]])) if n else float("nan")
            r["field_fraction_same_cells"] = exp; r["pass_mark"] = f"flagged fraction >= {mark[1]} x field fraction in the same cells"
            ok = n > 0 and frac >= mark[1] * exp
        else:
            exp = float(np.nanmean([gf.get(int(g), np.nan) for g in gb[me]])) if n else float("nan")
            r["field_fraction_matched_G"] = exp; r["pass_mark"] = f"flagged fraction >= {mark[1]} x field fraction at matched G (0.5 mag)"
            ok = n > 0 and frac >= mark[1] * exp
        r["result"] = "PASS" if ok else ("FAIL" if n else "FAIL (no evaluable control star)")
        allpass &= ok
        out[name] = r
    out["all_P1_P4_pass"] = bool(allpass)
    out["consequence"] = ("none" if allpass else "every later word becomes UNDECIDED (screen control failed); numbers still printed")
    jdump(out, "s5_controls.json")
    log("[controls] " + "; ".join(f"{k} {out[k]['flagged_fraction']:.3f} ({out[k]['n_evaluable']}) {out[k]['result']}"
                                  for k in ("P1", "P2", "P3", "P4")))
    return out


# ------------------------------------------------------------------------------------------------ K checks
def k1_check(T, stars, D, swap=False, n_req=1000):
    C.SWAP_SIN_COS = bool(swap)
    rows = []
    try:
        for sid in stars:
            i = int(np.searchsorted(T["source_id"], sid))
            f = C.fit_star(D[int(sid)])
            if not f["ok"]:
                continue
            rows.append([abs(f["pmra"] - T["cat_pmra"][i]) / T["cat_pmra_error"][i],
                         abs(f["pmdec"] - T["cat_pmdec"][i]) / T["cat_pmdec_error"][i],
                         abs(f["plx"] - T["cat_parallax"][i]) / T["cat_parallax_error"][i]])
    finally:
        C.SWAP_SIN_COS = False
    a = np.array(rows)
    med = np.nanmedian(a, axis=0) if len(a) else np.full(3, np.nan)
    return dict(n=len(a), median_absdiff_over_error=dict(pmra=float(med[0]), pmdec=float(med[1]), parallax=float(med[2])),
                p90=dict(zip(("pmra", "pmdec", "parallax"), (np.nanquantile(a, 0.9, axis=0).tolist() if len(a) else [None] * 3))),
                n_required=n_req, result=("PASS" if len(a) >= n_req and np.all(med <= 0.2) else
                                          ("FAIL" if len(a) >= n_req else (f"NOT ENOUGH STARS ({len(a)} < {n_req})" if len(a) else "NOT RUN"))))


def kchecks(T, log=print, n_k1=1000, n_req=1000):
    M = membership()
    ok_field = set(T["source_id"][T["in_field"] & T["ok"] & T["in_extract"]].tolist())
    order = [int(s) for s in M["field_order"] if int(s) in ok_field][:n_k1]
    need = set(T["batch_file"][np.isin(T["source_id"], order)].tolist())
    D = load_compact(need)
    k1 = k1_check(T, order, D, n_req=n_req)
    t3 = k1_check(T, order, D, swap=True, n_req=n_req)
    m3 = t3["median_absdiff_over_error"]
    t3["bites"] = bool(len(order) and max(m3.values()) > 0.2)
    # K2: catalogue coverage from the transfer manifest (missing after the one retry)
    recs = [json.loads(x) for x in (DATA / "manifest.jsonl").read_text().splitlines() if x.strip()]
    asked = set(); miss = set(); retried = set(); got_r = set()
    for r in recs:
        if r["queue"] == "R":
            retried.update(r["ids"]); got_r.update(set(r["ids"]) - set(r["missing"]))
        else:
            asked.update(r["ids"]); miss.update(r["missing"])
    cat = set(M["cat"].tolist())
    cat_missing = sorted((miss & cat) - got_r)
    k2 = dict(n_catalogue=len(cat), n_requested=len(cat & asked), n_without_epoch_rows=len(cat_missing),
              without_epoch_rows=cat_missing[:2000], retried_once=len((miss & cat) & retried),
              result="PASS" if len(cat & asked) == len(cat) and not cat_missing else
              ("INCOMPLETE (not all requested yet)" if len(cat & asked) < len(cat) else "LISTED (stars without epoch rows)"))
    counts = {}
    for k in ("cat", "field", "inj", "ctrl", "p1", "p2", "p3", "p4"):
        m = T["in_" + k]
        counts[k] = dict(delivered=int(m.sum()), evaluable=int((m & T["ok"]).sum()), not_evaluable=int((m & ~T["ok"]).sum()))
    out = dict(header=HDR, utc=utc(), K1=k1, T3=t3, K2=k2, counts=counts,
               K1_reference="base extract stage_A.npz (gaia_source astrometry of the 12-02 extract), DEPARTURES D-EA1-03")
    jdump(out, "s5_kchecks.json")
    log(f"[kchecks] K1 {k1['result']} {k1['median_absdiff_over_error']} (n {k1['n']}); T3 (swap) {t3['result']} -> bites {t3['bites']}; "
        f"K2 {k2['result']}")
    return out


# ------------------------------------------------------------------------------------------------ injection
def LG(m):
    m = np.asarray(m, float)
    return np.where(m >= 0.08, 10 ** (-0.4 * wbp.MG_of_mass(np.maximum(m, 0.08))), 0.0)


def _host_prep(d):
    t, w, s, th, fw = d["t"], d["w"], d["s"], d["th"], d["fw"]
    Q = {}
    for npar in (5, 7, 9):
        A = C.design(t, th, fw, npar) / s[:, None]
        q, r = np.linalg.qr(A)
        Q[npar] = (q, np.linalg.inv(r))
    return Q


def _stats(Q, yw):
    """yw (n, N) -> chi2_5, chi2_7, chi2_9, beta5 (n, 5)."""
    tot = np.sum(yw * yw, axis=1)
    out = {}
    for npar in (5, 7, 9):
        q, rinv = Q[npar]
        z = yw @ q
        out[npar] = tot - np.sum(z * z, axis=1)
        if npar == 5:
            b5 = z @ rinv.T
        if npar == 7:
            b7 = z @ rinv.T
    return out[5], out[7], out[9], b5, b7


def _inject_host(job):
    sid, d, kk, dist, M1, G, inj = job
    Q = _host_prep(d)
    t, w, s, th = d["t"], d["w"], d["s"], d["th"]
    sn, cs = np.sin(th), np.cos(th)
    if C.SWAP_SIN_COS:
        sn, cs = cs, sn
    nu = len(t) - 9
    m2, Pyr, e, lum, inc, Om, om, M0, perm_seed = (inj[k] for k in ("m2", "P", "e", "lum", "inc", "Om", "om", "M0", "perm_seed"))
    a = ((M1 + m2) * Pyr ** 2) ** (1 / 3)
    B = m2 / (M1 + m2)
    L1 = LG(M1); L2 = np.where(lum > 0, LG(m2), 0.0)
    beta = L2 / (L1 + L2)
    x, y = E.kepler_offsets(Pyr, e, a, inc, Om, om, M0, t)
    fac = (-(B - beta) * 1000.0 / dist)[:, None]
    dw = fac * (sn[None, :] * x + cs[None, :] * y)
    y0 = (w / s)[None, :]
    c5, c7, c9, b5, b7 = _stats(Q, y0 + dw / s[None, :])
    c50, c70, c90, b50, _ = _stats(Q, y0)
    D1, D2, D3 = c5 - c7, c7 - c9, c9
    res = {"D1": D1, "D2": D2, "D3": D3, "dmu": np.hypot(b5[:, 2] - b50[0, 2], b5[:, 3] - b50[0, 3]),
           "dv_kms": 4.74047 * np.hypot(b5[:, 2] - b50[0, 2], b5[:, 3] - b50[0, 3]) * dist / 1000.0}
    fl = {}
    for far in FARS:
        p = far / 3; t2 = chi2_isf(p, 2); t3 = chi2_isf(p, nu)
        f1 = D1 / kk[0] > t2; f2 = D2 / kk[1] > t2; f3 = D3 / kk[2] > t3
        fl[far] = (f1 | f2 | f3, f1 | f2)
    res["flag"] = {f: fl[f][0] for f in FARS}
    # T1: the companion's orbit evaluated at shuffled transit times, scan angles kept (D-EA1-03)
    t1 = np.flatnonzero((Pyr >= 30) & fl[FAR][1])
    res["t1_idx"] = t1
    if len(t1):
        rng = np.random.default_rng(int(perm_seed[0]))
        tp = np.array([t[rng.permutation(len(t))] for _ in t1])
        Mx = M0[t1][:, None] + 2 * np.pi * tp / Pyr[t1][:, None]
        Ea = Mx.copy()
        for _ in range(40):
            Ea = Ea - (Ea - e[t1][:, None] * np.sin(Ea) - Mx) / (1 - e[t1][:, None] * np.cos(Ea))
        X = a[t1][:, None] * (np.cos(Ea) - e[t1][:, None]); Y = a[t1][:, None] * np.sqrt(1 - e[t1][:, None] ** 2) * np.sin(Ea)
        cO, sO, cw, sw, ci = np.cos(Om[t1]), np.sin(Om[t1]), np.cos(om[t1]), np.sin(om[t1]), np.cos(inc[t1])
        A_ = (cO * cw - sO * sw * ci); B_ = (sO * cw + cO * sw * ci); F_ = (-cO * sw - sO * cw * ci); G_ = (-sO * sw + cO * cw * ci)
        xs = A_[:, None] * X + F_[:, None] * Y; ys = B_[:, None] * X + G_[:, None] * Y
        dws = fac[t1] * (sn[None, :] * xs + cs[None, :] * ys)
        d5, d7, d9, _, _ = _stats(Q, y0 + dws / s[None, :])
        p = FAR / 3; t2 = chi2_isf(p, 2)
        res["t1_flag12"] = ((d5 - d7) / kk[0] > t2) | ((d7 - d9) / kk[1] > t2)
        res["t1_flag3"] = d9 / kk[2] > chi2_isf(p, nu)
    else:
        res["t1_flag12"] = np.zeros(0, bool); res["t1_flag3"] = np.zeros(0, bool)
    return sid, res


def _t2_host(job):
    sid, d, kk, rng_seed = job
    Q = _host_prep(d)
    t, w, s, th, fw = d["t"], d["w"], d["s"], d["th"], d["fw"]
    rng = np.random.default_rng(rng_seed)
    A7 = C.design(t, th, fw, 7) / s[:, None]
    q, r = np.linalg.qr(A7); rinv = np.linalg.inv(r); cov = rinv @ rinv.T
    sg = math.sqrt(kk[0]) * math.sqrt(0.5 * (cov[5, 5] + cov[6, 6]))
    phi = rng.uniform(0, 2 * np.pi)
    g = 5 * sg * np.array([math.cos(phi), math.sin(phi)])
    sn, cs = np.sin(th), np.cos(th)
    dw = 0.5 * t ** 2 * (sn * g[0] + cs * g[1])
    c5, c7, c9, b5, b7 = _stats(Q, ((w + dw) / s)[None, :])
    D1 = c5[0] - c7[0]
    return dict(flag=bool(D1 / kk[0] > chi2_isf(FAR / 3, 2)), g_fit=float(np.hypot(b7[0, 5], b7[0, 6])), g_planted=float(np.hypot(*g)))


def planning_compare(Pdet):
    plan = json.load(open(DRAFT / "ea1_sensitivity.json"))
    rows = []
    fi = FARS.index(0.01)
    for r in plan:
        if not r.get("physical") or r["d"] not in (100, 250) or not (1.0 <= r["P_yr"] <= 30.0):
            continue
        gi = int(np.digitize(r["G"], G_EDGES) - 1); di = int(np.digitize(r["d"] - 1e-9, D_EDGES) - 1)
        if gi < 0 or gi >= len(G_EDGES) - 1 or di < 0 or di >= len(D_EDGES) - 1:
            continue
        lp = np.log10(r["P_yr"]); lg = np.log10(P_GRID)
        j = int(np.clip(np.searchsorted(lg, lp) - 1, 0, len(lg) - 2)); u = (lp - lg[j]) / (lg[j + 1] - lg[j])
        pd = (1 - u) * Pdet[fi, :, j, 0, 0, gi, di] + u * Pdet[fi, :, j + 1, 0, 0, gi, di]
        if not np.all(np.isfinite(pd)):
            continue
        if pd[0] >= 0.5:
            m50 = ("le", float(M2_GRID[0]))
        elif pd[-1] < 0.5:
            m50 = ("gt", float(M2_GRID[-1]))
        else:
            k = int(np.argmax(pd >= 0.5))
            lm = np.log10(M2_GRID)
            v = lm[k - 1] + (0.5 - pd[k - 1]) / (pd[k] - pd[k - 1]) * (lm[k] - lm[k - 1])
            m50 = ("eq", float(10 ** v))
        pl = r["m50_dark"]
        if m50[0] == "eq":
            agree = (pl is not None) and 0.5 <= m50[1] / pl <= 2.0
        elif m50[0] == "le":
            agree = pl is not None and pl <= 2 * m50[1]
        else:
            agree = pl is None or pl > 0.5 * m50[1]
        rows.append(dict(M1=r["M1"], d=r["d"], G=r["G"], a=r["a"], P_yr=r["P_yr"], m50_planning=pl, m50_map=list(m50), agree=bool(agree)))
    allok = bool(rows) and all(x["agree"] for x in rows)
    return dict(rule="map vs planning grid (ea1_sensitivity.json, physical rows, d 100 / 250 pc, P 1-30 yr; dark, circular, FAR 1 %) "
                     "within a factor of 2 in m50; else the planning numbers are replaced by the injection map everywhere",
                rows=rows, n=len(rows), result="AGREE" if allok else ("DISAGREE: planning numbers replaced by the injection map" if rows else "NO ROW COMPARABLE"))


def inject(T, cal, log=print):
    import multiprocessing as mp
    flag3 = cal["flags"][FAR]["any"]
    G = T["cat_phot_g_mean_mag"]; dist = 1000.0 / T["cat_parallax"]
    host = T["in_inj"] & T["ok"] & ~flag3 & (G < 17) & np.isfinite(dist)
    gi = np.digitize(G, G_EDGES) - 1; di = np.digitize(dist, D_EDGES) - 1
    hid = np.flatnonzero(host & (gi >= 0) & (gi < len(G_EDGES) - 1) & (di >= 0) & (di < len(D_EDGES) - 1))
    log(f"[inject] hosts (injection subset, evaluable, passing at FAR 3 %, G < 17): {len(hid):,}")
    rng = np.random.default_rng(SEED_INJ_DRAW)
    nG, nD = len(G_EDGES) - 1, len(D_EDGES) - 1
    plan = {}                                           # host index -> list of injection parameter rows
    shape = (len(M2_GRID), len(P_GRID), 2, 2, nG, nD)
    for g in range(nG):
        for dd in range(nD):
            H = hid[(gi[hid] == g) & (di[hid] == dd)]
            if len(H) == 0:
                continue
            for im in range(len(M2_GRID)):
                for ip in range(len(P_GRID)):
                    for ie in range(2):
                        for il in range(2):
                            pick = H[rng.integers(0, len(H), N_PER)]
                            e = np.zeros(N_PER) if ie == 0 else rng.uniform(0, 0.8, N_PER)
                            inc = np.arccos(rng.uniform(-1, 1, N_PER)); Om = rng.uniform(0, 2 * np.pi, N_PER)
                            om = rng.uniform(0, 2 * np.pi, N_PER); M0 = rng.uniform(0, 2 * np.pi, N_PER)
                            for j in range(N_PER):
                                plan.setdefault(int(pick[j]), []).append((im, ip, ie, il, g, dd, e[j], inc[j], Om[j], om[j], M0[j]))
    D = load_compact(set(T["batch_file"][list(plan)].tolist()))
    MG = G - 5 * np.log10(dist / 10)
    M1 = np.clip(wbp.mass_of_MG(np.clip(MG, -5, 25)), 0.08, 5.0)
    jobs = []
    for h, rows in plan.items():
        R_ = np.array(rows)
        inj = dict(m2=M2_GRID[R_[:, 0].astype(int)], P=P_GRID[R_[:, 1].astype(int)], e=R_[:, 6], lum=R_[:, 3],
                   inc=R_[:, 7], Om=R_[:, 8], om=R_[:, 9], M0=R_[:, 10], perm_seed=np.array([SEED_T1 + h]))
        kk = (cal["k1"][h], cal["k2"][h], cal["k3"][h])
        jobs.append((int(T["source_id"][h]), D[int(T["source_id"][h])], kk, float(dist[h]), float(M1[h]), float(G[h]), inj))
    cnt = np.zeros(shape); hit = {f: np.zeros(shape) for f in FARS}; dv = [[] for _ in range(int(np.prod(shape)))]
    t1n = t1f = t1f3 = 0
    with mp.get_context("fork").Pool(NPROC) as pool:
        for (sid, res), job in zip(pool.imap(_inject_host, jobs, chunksize=8), jobs):
            h = int(np.searchsorted(T["source_id"], sid))
            R_ = np.array(plan[h])
            idx = tuple(R_[:, c].astype(int) for c in range(6))
            np.add.at(cnt, idx, 1)
            for f in FARS:
                np.add.at(hit[f], idx, res["flag"][f].astype(float))
            flat = np.ravel_multi_index(idx, shape)
            for q_, v in zip(flat, res["dv_kms"]):
                dv[q_].append(v)
            t1n += len(res["t1_idx"]); t1f += int(res["t1_flag12"].sum()); t1f3 += int(res["t1_flag3"].sum())
    Pdet = np.stack([np.where(cnt > 0, hit[f] / np.maximum(cnt, 1), np.nan) for f in FARS])
    dvmed = np.array([np.median(v) if v else np.nan for v in dv]).reshape(shape)
    np.savez(DATA / "inj_map.npz", Pdet=Pdet, count=cnt, dv_median_kms=dvmed, fars=np.array(FARS), m2=M2_GRID, P=P_GRID,
             G_edges=G_EDGES, d_edges=D_EDGES)
    t1 = dict(n_injections=t1n, d1_or_d2_rate_after_shuffle=(t1f / t1n) if t1n else None,
              d3_rate_after_shuffle=(t1f3 / t1n) if t1n else None, limit=2 * FAR / 3)
    t1["result"] = ("BITES" if t1n and t1["d1_or_d2_rate_after_shuffle"] <= t1["limit"] else ("FAILS" if t1n else "NOT RUN"))
    # T2
    r2 = np.random.default_rng(SEED_T2)
    fpool = np.flatnonzero(T["in_inj"] & T["ok"] & np.isfinite(cal["k1"]))
    pick = fpool[r2.permutation(len(fpool))[:1000]]
    D2_ = load_compact(set(T["batch_file"][pick].tolist()))
    jobs2 = [(int(T["source_id"][h]), D2_[int(T["source_id"][h])], (cal["k1"][h], cal["k2"][h], cal["k3"][h]), SEED_T2 + int(h))
             for h in pick]
    with mp.get_context("fork").Pool(NPROC) as pool:
        r2s = pool.map(_t2_host, jobs2, chunksize=16)
    fr = float(np.mean([r["flag"] for r in r2s])) if r2s else float("nan")
    ratio = float(np.median([r["g_fit"] / r["g_planted"] for r in r2s])) if r2s else float("nan")
    t2 = dict(n=len(r2s), d1_flag_fraction=fr, median_fitted_over_planted=ratio,
              result="BITES" if (len(r2s) >= 1000 and fr >= 0.90 and abs(ratio - 1) <= 0.10) else ("FAILS" if r2s else "NOT RUN"))
    cmp_ = planning_compare(Pdet)
    # compact printable map: P_det at FAR 3 %, dark, e uniform, all G and d pooled by count, per (m2, P)
    fi = FARS.index(FAR)
    pooled = {}
    for il, lumname in ((0, "dark"), (1, "main_sequence")):
        num = np.nansum(hit[FAR][:, :, 1, il], axis=(2, 3)); den = np.nansum(cnt[:, :, 1, il], axis=(2, 3))
        pooled[lumname] = np.where(den > 0, num / np.maximum(den, 1), np.nan).round(3).tolist()
    out = dict(header=HDR, utc=utc(), n_hosts=int(len(hid)), n_injections=int(cnt.sum()), grid=dict(m2=M2_GRID.tolist(), P_yr=P_GRID.tolist(),
               e=["0", "uniform 0-0.8"], companion=["dark", "main sequence (beta from the pipeline's M_G(M))"], G_edges=G_EDGES.tolist(),
               d_edges_pc=D_EDGES.tolist(), per_cell=N_PER), Pdet_FAR3_e_uniform_pooled_over_G_d=pooled, T1=t1, T2=t2, planning_comparison=cmp_,
               map_file="data/inj_map.npz (gitignored; its sha256 in s5_hashes.json)")
    jdump(out, "s5_injection.json")
    log(f"[inject] injections {int(cnt.sum()):,}; T1 {t1['result']} ({t1['d1_or_d2_rate_after_shuffle']}); T2 {t2['result']} "
        f"(flag {fr:.3f}, ratio {ratio:.3f}); planning comparison {cmp_['result']}")
    return out


# ------------------------------------------------------------------------------------------------ s5 and prune
def s5(log=print):
    T = build(log)
    T = dict(np.load(DATA / "stars.npz"))
    dry = os.environ.get("EA1_DRY") == "1"
    res_cal, cal = calibrate(T, log)
    if not cal["p5"]:
        log("[s5] P5 FAIL: calibration fault, STOP" + (" (dry run: continuing)" if dry else ""))
        if not dry:
            return 2
    ctrl = controls(T, cal, log)
    kc = kchecks(T, log, n_req=1 if dry else 1000)
    if kc["K1"]["result"] != "PASS":
        log("[s5] K1 not PASS: STOP" + (" (dry run: continuing)" if dry else ""))
        if not dry:
            return 3
    inj = inject(T, cal, log)
    hashes = {"frozen_pipeline": sha256_file(REPO / "prep_2026/gaia_dr4_prep/wide_binary_pipeline.py"),
              "frozen_pipeline_expected": "7c884e0e0a4cb9cb5d6280d558cf64c829974ed14143a90261bd6a6fbf3007c9",
              "dp8_sepbins": sha256_file(REPO / "dr4_push_2026_11_05/DP8_release_path_wiring/dp8_sepbins.py"),
              "dp8_sepbins_expected": "4a38669c9ac7d3767be681e63e8011a16dbd33b3da2b7726427a0d63bb31fe2a",
              "criteria": sha256_file(HERE / "FROZEN_CRITERIA.md"),
              "draft": sha256_file(DRAFT / "PREREGISTRATION_DRAFT.md"),
              "draft_expected": "8c3ec86f230c6136bc74995ec53c97b544bd915cf603c55c6c6a227c2cc32fe7",
              "stars_table": sha256_file(DATA / "stars.npz"), "flags_table": sha256_file(DATA / "flags.npz"),
              "injection_map": sha256_file(DATA / "inj_map.npz"), "manifest": sha256_file(DATA / "manifest.jsonl"),
              "code": {p.name: sha256_file(p) for p in sorted(HERE.glob("ea1a_*.py"))}}
    hashes["K3"] = "PASS" if (hashes["frozen_pipeline"] == hashes["frozen_pipeline_expected"] and hashes["dp8_sepbins"] ==
                              hashes["dp8_sepbins_expected"] and hashes["draft"] == hashes["draft_expected"]) else "FAIL"
    jdump(hashes, "s5_hashes.json")
    lines = [f"# DR4EA1 phase A, S5 summary ({utc()})", "", HDR, "",
             "**The screen cannot separate Newton from a 10 % boost at 3 sigma**, on the 250 pc sample or in the shell "
             "(draft section 5, frozen criteria). Companions at 30-1,000 AU are invisible to 66 months of astrometry at these distances.", "",
             f"- Field calibration: {res_cal['n_field_evaluable']:,} evaluable field stars ({res_cal['n_field_fetched']:,} delivered), "
             f"{res_cal['n_cells']} cells; field flagged fraction at FAR 3 %: {res_cal['field_flagged_fraction'][str(FAR)]:.4f} "
             f"(P5 {res_cal['P5']['result']}); median k1 / k2 / k3 over field stars "
             f"{res_cal['k_median_over_field_stars']['k1']:.3f} / {res_cal['k_median_over_field_stars']['k2']:.3f} / "
             f"{res_cal['k_median_over_field_stars']['k3']:.3f}.",
             "- Positive controls (FAR 3 %): " + "; ".join(f"{k} {ctrl[k]['flagged_fraction']:.3f} of {ctrl[k]['n_evaluable']} "
                                                       f"({ctrl[k]['pass_mark']}): {ctrl[k]['result']}" for k in ("P1", "P2", "P3", "P4")),
             f"- Consequence: {ctrl['consequence']}.",
             f"- K1: {kc['K1']['result']} {kc['K1']['median_absdiff_over_error']} (n {kc['K1']['n']}); T3 (sin / cos swapped): "
             f"{kc['T3']['result']} (bites: {kc['T3']['bites']}); K2: {kc['K2']['result']}, {kc['K2']['n_without_epoch_rows']} "
             f"catalogue components without epoch rows; K3: {hashes['K3']}.",
             f"- Injection map: {inj['n_injections']:,} injections into {inj['n_hosts']:,} hosts; T1 (shuffled times): "
             f"{inj['T1']['result']} (D1-or-D2 rate {inj['T1']['d1_or_d2_rate_after_shuffle']}, limit {inj['T1']['limit']:.3f}); "
             f"T2 (planted 5 sigma acceleration): {inj['T2']['result']} (flagged {inj['T2']['d1_flag_fraction']:.3f}, "
             f"median fitted / planted {inj['T2']['median_fitted_over_planted']:.3f}); planning comparison: {inj['planning_comparison']['result']}.",
             "", "Files: s5_calibration.json, s5_controls.json, s5_kchecks.json, s5_injection.json, s5_hashes.json. No pair velocity was read."]
    (HERE / "S5_SUMMARY.md").write_text("\n".join(lines) + "\n")
    log("[s5] done")
    return 0


def prune(log=print):
    """O5: keep raw rows only for catalogue components, controls and the injection subset."""
    M = membership()
    keep = set(M["cat"].tolist()) | set(M["ctrl"].tolist()) | set(M["inj"].tolist())
    n_files = freed = 0
    for f in sorted(RAW.glob("*.ecsv.gz")):
        if not (f.name.startswith("A3_") or f.name.startswith("K0_") or f.name.startswith("R_")):
            continue
        with gzip.open(f, "rt", encoding="utf-8", errors="replace") as g:
            lines = g.readlines()
        hdr = [ln for ln in lines if ln.startswith("#")]
        body = [ln for ln in lines if not ln.startswith("#")]
        if not body:
            continue
        head, rows = body[0], body[1:]
        si = head.rstrip("\n").split(",").index("source_id")
        kept = [r for r in rows if int(r.split(",", si + 1)[si]) in keep]
        if len(kept) == len(rows):
            continue
        before = f.stat().st_size
        tmp = str(f) + ".tmp"
        with gzip.open(tmp, "wt", encoding="utf-8", compresslevel=6) as g:
            g.writelines(hdr + [head] + kept)
        os.replace(tmp, f)
        os.utime(COMP / (f.name.replace(".ecsv.gz", ".npz")), None) if (COMP / f.name.replace(".ecsv.gz", ".npz")).exists() else None
        n_files += 1; freed += before - f.stat().st_size
    log(f"[prune] {n_files} raw field files reduced to injection-subset rows; {freed / 1e9:.2f} GB freed")
    return 0


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("cmd", choices=("build", "calibrate", "controls", "kchecks", "inject", "s5", "prune"))
    a = ap.parse_args()
    logf = open(DATA / "detect.log", "a")
    def log(s):
        line = f"{utc()} {s}"; print(line, flush=True); logf.write(line + "\n"); logf.flush()
    if a.cmd == "s5":
        return s5(log)
    if a.cmd == "prune":
        return prune(log)
    if a.cmd == "build":
        build(log); return 0
    T = dict(np.load(DATA / "stars.npz"))
    _, cal = calibrate(T, log)
    if a.cmd == "controls":
        controls(T, cal, log)
    elif a.cmd == "kchecks":
        kchecks(T, log)
    elif a.cmd == "inject":
        inject(T, cal, log)
    return 0


if __name__ == "__main__":
    sys.exit(main())
