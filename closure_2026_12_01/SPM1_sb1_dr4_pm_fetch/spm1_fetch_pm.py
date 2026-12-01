#!/usr/bin/env python3
"""SPM1 (criteria FROZEN_CRITERIA.md, 8f257831ae): build SB1's Gaia DR4 proper-motion file as SB1 AMENDMENT_A2 fixes it.

  A2.1 counterpart: every cross-match row is a candidate; smallest angular distance; exact tie -> smallest |magnitude
       difference|; still tied -> dropped; no row -> dropped. No flag / ranking column is selected.
  A2.2 proper motion: the five quantities from the curated table, else (absent or any null) from the all-source table,
       taken together; null there too -> dropped.
  A2.3 file: source_id (the DR3 id), pmra, pmdec, pmra_error, pmdec_error, pmra_pmdec_corr, dr4_source_id, n_candidates,
       ang_dist, mag_diff, pm_table.   A2.7: the same rows with n_candidates == 1, in a second file.
  A2.5 K4, A2.6 counts (no threshold).

  python3 -B spm1_fetch_pm.py --catalog OU.fits --release dr4 --out-dir DIR [--spec-json S] [--print-queries]
          --owner-go-recorded "<text>"           (DR4 also needs a 'GO SPM1' line in the DP3 approval file)
  python3 -B spm1_fetch_pm.py --catalog OU.fits --release dr3 --out-dir DIR      (T2 rehearsal: exact id, gaiadr3)
  python3 -B spm1_fetch_pm.py --catalog OU.fits --release dr3-xmatch-test --out-dir DIR --limit 2000   (T3, information)
kappa = 1/2 FITTED; footings never pooled; not theory closed. Nothing here says the data favour the framework.
"""
import sys
sys.dont_write_bytecode = True
import argparse, hashlib, json, math, os
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
SB1 = REPO / "closure_2026_11_25" / "SB1_self_built_dr4_curve"
APPROVAL = REPO / "dr4_push_2026_11_05" / "DP3_release_day" / "OWNER_APPROVAL_DR4.md"
SYNC_CAP = 2000
BATCH = 500
PM5 = ("pmra", "pmdec", "pmra_error", "pmdec_error", "pmra_pmdec_corr")
MUTATE = 0          # set by --mutate (T1 twins only): 1 farthest candidate wins; 2 all-source table read first

ASTRO = {"id": "source_id", "pmra": "pmra", "pmdec": "pmdec", "pmra_error": "pmra_error", "pmdec_error": "pmdec_error",
         "pmra_pmdec_corr": "pmra_pmdec_corr", "ra": "ra", "dec": "dec", "gmag": "phot_g_mean_mag"}
SPECS = {
    # the draft data model of 2026-06-26 (data_assembly/dr4_draft_datamodel); names confirmed or remapped on the day
    "dr4": {"xmatch": {"table": "gaiadr4.dr3_neighbourhood", "key": "dr3_source_id", "cand": "source_id",
                       "dist": "angular_distance", "magdiff": "magnitude_difference"},
            "curated": dict(ASTRO, table="gaiadr4.gaia_source"),
            "allsource": dict(ASTRO, table="gaiadr4.all_source_astrometry", gmag=None)},
    # T2: DR3 exact id (Ou's columns are EDR3 = DR3 astrometry); DR3 has no all-source table
    "dr3": {"xmatch": None, "curated": dict(ASTRO, table="gaiadr3.gaia_source"), "allsource": None},
    # T3: the cross-match stage against a real neighbourhood table (DR3 -> DR2), information only
    "dr3-xmatch-test": {"xmatch": {"table": "gaiadr3.dr2_neighbourhood", "key": "dr3_source_id", "cand": "dr2_source_id",
                                   "dist": "angular_distance", "magdiff": "magnitude_difference"},
                        "curated": None, "allsource": None},
}


# ---------------------------------------------------------------- pure parts (tested offline)

def batches(ids, n=BATCH):
    ids = list(ids)
    return [ids[i:i + n] for i in range(0, len(ids), n)]


def inlist(table, cols, id_col, ids):
    return f"SELECT {', '.join('t.' + c for c in cols)} FROM {table} AS t WHERE t.{id_col} IN ({', '.join(str(int(i)) for i in ids)})"


def fetch(sync, table, cols, id_col, ids, cap=SYNC_CAP, batch=BATCH, log=None):
    """All rows of `table` whose id_col is in ids. A result of exactly `cap` rows is discarded and the batch split."""
    out, nq = [], 0
    todo = batches(ids, batch)
    while todo:
        b = todo.pop(0)
        rows = sync(inlist(table, cols, id_col, b)); nq += 1
        if len(rows) >= cap:
            if len(b) == 1: raise RuntimeError(f"{table}: one id returned {len(rows)} rows (>= sync cap)")
            h = len(b) // 2; todo[:0] = [b[:h], b[h:]]
            if log: log(f"  {table}: batch of {len(b)} hit the sync cap ({len(rows)} rows), split")
            continue
        out.extend(rows)
    return out, nq


def ang_mas(ra1, de1, ra2, de2):
    r1, d1, r2, d2 = map(np.radians, (ra1, de1, ra2, de2))
    s = np.sin((d2 - d1) / 2) ** 2 + np.cos(d1) * np.cos(d2) * np.sin((r2 - r1) / 2) ** 2
    return np.degrees(2 * np.arcsin(np.sqrt(np.clip(s, 0, 1)))) * 3.6e6


def choose(cands):
    """A2.1 on one star's candidate list [(cand_id, dist, |magdiff|)]. Returns (cand_id or None, reason)."""
    if not cands: return None, "no_counterpart"
    if MUTATE == 1: cands = [(c, -d, m) for c, d, m in cands]                    # twin 1: farthest wins
    dmin = min(d for _, d, _ in cands)
    near = [c for c in cands if c[1] == dmin]
    if len(near) == 1: return near[0][0], "ok"
    ms = [m for _, _, m in near]
    if any(not math.isfinite(m) for m in ms): return None, "tie_unbroken"
    mmin = min(ms); best = [c for c in near if c[2] == mmin]
    return (best[0][0], "ok") if len(best) == 1 else (None, "tie_unbroken")


def pick_pm(cid, curated, allsource):
    """A2.2: the five from the curated table if all finite, else from the all-source table if all finite."""
    order = (("all_source_astrometry", allsource), ("gaia_source", curated)) if MUTATE == 2 else \
            (("gaia_source", curated), ("all_source_astrometry", allsource))
    for name, tab in order:
        r = (tab or {}).get(cid)
        if r is not None and all(math.isfinite(r[k]) for k in PM5): return name, r
    return None, None


def build(ids, xrows, curated, allsource, exact_id, dist_fallback=None, mag_fallback=None):
    """ids: DR3 ids (ints). xrows: {dr3_id: [(cand, dist, magdiff)]}. curated/allsource: {dr4_id: {PM5...}}.
    Returns (rows for the file, per-star status dict)."""
    rows, status = [], {}
    for s in ids:
        if exact_id:
            cands = [(s, 0.0, 0.0)]
        else:
            cands = []
            for c, d, m in xrows.get(s, []):
                if d is None or not math.isfinite(d): d = dist_fallback(s, c) if dist_fallback else float("nan")
                if m is None or not math.isfinite(m): m = mag_fallback(s, c) if mag_fallback else float("nan")
                cands.append((c, d, abs(m)))
            if any(not math.isfinite(d) for _, d, _ in cands):
                status[s] = ("no_distance", len(cands)); continue
        c, why = choose(cands)
        if c is None: status[s] = (why, len(cands)); continue
        tname, r = pick_pm(c, curated, allsource)
        if r is None: status[s] = ("pm_null", len(cands)); continue
        d, m = next((d, m) for cc, d, m in cands if cc == c)
        rows.append(dict(source_id=s, **{k: r[k] for k in PM5}, dr4_source_id=c, n_candidates=len(cands),
                         ang_dist=d, mag_diff=m, pm_table=tname))
        status[s] = ("ok", len(cands))
    return rows, status


COLS = ["source_id", *PM5, "dr4_source_id", "n_candidates", "ang_dist", "mag_diff", "pm_table"]


def write_csv(rows, path):
    with open(path, "w", encoding="utf-8") as fh:
        fh.write(",".join(COLS) + "\n")
        for r in rows:
            fh.write(",".join(str(int(r[k])) if k in ("source_id", "dr4_source_id", "n_candidates") else
                              (r[k] if k == "pm_table" else repr(float(r[k]))) for k in COLS) + "\n")


def k4(rows, dr3pm):
    """Median |DR4 - DR3| of pmra and pmdec over matched stars (A2.5)."""
    a = [abs(r["pmra"] - dr3pm[r["source_id"]][0]) for r in rows]; b = [abs(r["pmdec"] - dr3pm[r["source_id"]][1]) for r in rows]
    return (float(np.median(a)) if a else float("nan"), float(np.median(b)) if b else float("nan"))


# ---------------------------------------------------------------- archive side

def num(v, integer=False):
    if v is None or np.ma.is_masked(v): return None if integer else float("nan")
    return int(v) if integer else float(v)


def sha(p):
    return hashlib.sha256(open(p, "rb").read()).hexdigest()


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--catalog", required=True); ap.add_argument("--release", required=True, choices=sorted(SPECS))
    ap.add_argument("--out-dir", required=True); ap.add_argument("--spec-json"); ap.add_argument("--print-queries", action="store_true")
    ap.add_argument("--owner-go-recorded", default=""); ap.add_argument("--limit", type=int, default=0)
    ap.add_argument("--tap-url", default="")
    a = ap.parse_args(argv)
    out = Path(a.out_dir); out.mkdir(parents=True, exist_ok=True); cache = out / "cache"; cache.mkdir(exist_ok=True)
    spec = json.load(open(a.spec_json)) if a.spec_json else SPECS[a.release]
    L = []
    def P(s=""): print(s, flush=True); L.append(str(s))
    P(f"SPM1 release {a.release}; criteria 8f257831ae; SB1 AMENDMENT_A2. kappa = 1/2 FITTED; not theory closed.")
    P("Nothing here says the data favour the framework. No velocity, curve or score is computed here.")

    from astropy.io import fits
    d = fits.open(a.catalog, memmap=True)[1].data
    ids_all = np.asarray(d["GAIAEDR3_SOURCE_ID_x"]).astype(np.int64)
    dr3pm = {int(s): (float(x), float(y)) for s, x, y in zip(ids_all, d["GAIAEDR3_PMRA"], d["GAIAEDR3_PMDEC"])}
    pos3 = {int(s): (float(r), float(dd), float(g)) for s, r, dd, g in zip(ids_all, d["RA"], d["DEC"], d["GAIAEDR3_PHOT_G_MEAN_MAG"])}
    rgc = {int(s): float(r) for s, r in zip(ids_all, d["RGC"])}
    ids = list(dict.fromkeys(int(s) for s in ids_all))
    if a.limit: ids = ids[:a.limit]
    P(f"Ou+24 file sha256 {sha(a.catalog)[:16]}; rows {len(ids_all)}; distinct DR3 ids used {len(ids)}")
    xm, cu, al = spec.get("xmatch"), spec.get("curated"), spec.get("allsource")
    P(f"spec: cross-match {xm['table'] if xm else 'NONE -> exact identifier (A2.1 last line; stated in every output)'}; "
      f"curated {cu['table'] if cu else '-'}; all-source {al['table'] if al else '-'}")

    xcols = [xm[k] for k in ("key", "cand", "dist", "magdiff") if xm and xm.get(k)] if xm else []
    if a.print_queries:
        if xm: P(inlist(xm["table"], xcols, xm["key"], ids[:3]))
        for t in (cu, al):
            if t: P(inlist(t["table"], [t["id"]] + [t[k] for k in PM5], t["id"], ids[:3]))
        return 0
    if a.release == "dr4":
        ok = APPROVAL.exists() and any(l.startswith("GO SPM1") for l in APPROVAL.read_text().splitlines())
        if not (ok and a.owner_go_recorded.strip()):
            P(f"REFUSED: DR4 queries need --owner-go-recorded and a 'GO SPM1' line in {APPROVAL.relative_to(REPO)}"); return 10

    import time
    if a.tap_url:                 # transport only (DEPARTURES.md D1): a TAP mirror for the DR3 rehearsals
        if a.release == "dr4": P("REFUSED: --tap-url is for DR3 rehearsals; DR4 goes to ESA's archive"); return 10
        import pyvo
        svc = pyvo.dal.TAPService(a.tap_url)
        launch = lambda q: svc.run_sync(q, maxrec=SYNC_CAP).to_table()
        P(f"transport: TAP mirror {a.tap_url} (rehearsal only)")
    else:
        from astroquery.gaia import Gaia
        Gaia.ROW_LIMIT = -1
        launch = lambda q: Gaia.launch_job(q).get_results()
    WAITS = (10, 30, 60, 120, 300, 600)
    def sync(q):
        f = cache / (hashlib.sha256(q.encode()).hexdigest()[:24] + ".json")
        if f.exists(): return json.load(open(f))
        for attempt in range(len(WAITS) + 1):
            try:
                t = launch(q); break
            except Exception as e:
                if attempt == len(WAITS): raise
                P(f"  query failed ({type(e).__name__}: {str(e)[:100]}); retry {attempt + 1} in {WAITS[attempt]} s")
                time.sleep(WAITS[attempt])
        rows = [{c: (None if np.ma.is_masked(r[c]) else (int(r[c]) if np.issubdtype(np.asarray(r[c]).dtype, np.integer) else
                    (float(r[c]) if np.issubdtype(np.asarray(r[c]).dtype, np.floating) else str(r[c])))) for c in t.colnames} for r in t]
        json.dump(rows, open(f, "w")); return rows

    nq = {}
    xrows, exact = {}, xm is None
    if xm:
        raw, nq["xmatch"] = fetch(sync, xm["table"], xcols, xm["key"], ids, log=P)
        for r in raw:
            xrows.setdefault(int(r[xm["key"]]), []).append(
                (int(r[xm["cand"]]), num(r.get(xm.get("dist"))) if xm.get("dist") else float("nan"),
                 num(r.get(xm.get("magdiff"))) if xm.get("magdiff") else float("nan")))
        P(f"cross-match: {len(raw)} rows for {len(xrows)} of {len(ids)} stars ({nq['xmatch']} queries)")
    cand_ids = sorted({c for v in xrows.values() for c, _, _ in v}) if xm else ids

    def astro(t, want):
        if not t or not want: return {}, 0
        cols = [t["id"]] + [t[k] for k in PM5] + [t[k] for k in ("ra", "dec", "gmag") if t.get(k)]
        raw, n = fetch(sync, t["table"], cols, t["id"], want, log=P)
        inv = {t[k]: k for k in list(PM5) + ["ra", "dec", "gmag"] if t.get(k)}
        return {int(r[t["id"]]): {inv[c]: num(r[c]) for c in inv} for r in raw}, n

    if cu is None and al is None:          # T3: cross-match transport only
        st = [len(v) for v in xrows.values()]
        ties = sum(1 for v in xrows.values() if choose([(c, dd, abs(m)) for c, dd, m in v])[1] == "tie_unbroken")
        P(f"T3 (information): candidates per matched star: 1 -> {st.count(1)}, 2 -> {st.count(2)}, >2 -> {sum(1 for x in st if x > 2)}; "
          f"no row {len(ids) - len(xrows)}; unbroken ties {ties}")
        json.dump(dict(release=a.release, n_ids=len(ids), n_rows=sum(st), matched=len(xrows), ties=ties, queries=nq),
                  open(out / f"spm1_{a.release}_report.json", "w"), indent=1)
        open(out / f"spm1_{a.release}_report.out", "w").write("\n".join(L) + "\n"); return 0

    need_pos = bool(xm) and (not xm.get("dist") or not xm.get("magdiff") or
                             any(not (math.isfinite(dd) and math.isfinite(m)) for v in xrows.values() for _, dd, m in v))
    # choose first when the table gives distance and magnitude difference: fetch the PM only for the chosen counterparts
    if not need_pos:
        pre, _ = build(ids, xrows, {c: {k: 0.0 for k in PM5} for c in cand_ids}, None, exact)
        want = sorted({r["dr4_source_id"] for r in pre})
    else:
        want = cand_ids
    curated, nq["curated"] = astro(cu, want)
    miss = [c for c in want if c not in curated or not all(math.isfinite(curated[c][k]) for k in PM5)]
    allsource, nq["allsource"] = astro(al, miss)
    P(f"proper motions: curated {len(curated)} of {len(want)} ({nq['curated']} queries); all-source asked {len(miss)}, "
      f"got {len(allsource)} ({nq['allsource']} queries)")

    def dfb(s, c):
        r = curated.get(c) or allsource.get(c)
        return float(ang_mas(pos3[s][0], pos3[s][1], r["ra"], r["dec"])) if r and "ra" in r else float("nan")
    def mfb(s, c):
        r = curated.get(c)
        return pos3[s][2] - r["gmag"] if r and "gmag" in r else float("nan")
    rows, status = build(ids, xrows, curated, allsource, exact, dfb, mfb)
    f_all, f_one = out / f"sb1_pm_{a.release}.csv", out / f"sb1_pm_{a.release}_single.csv"
    write_csv(rows, f_all); write_csv([r for r in rows if r["n_candidates"] == 1], f_one)

    # A2.6 counts
    reasons = {}
    for s, (w, n) in status.items(): reasons[w] = reasons.get(w, 0) + 1
    ncand = [n for _, n in status.values()]
    c = dict(stars=len(ids), written=len(rows), no_counterpart=ncand.count(0), one=ncand.count(1),
             several=sum(1 for n in ncand if n > 1), dr4_id_differs=sum(1 for r in rows if r["dr4_source_id"] != r["source_id"]),
             from_gaia_source=sum(1 for r in rows if r["pm_table"] == "gaia_source"),
             from_all_source=sum(1 for r in rows if r["pm_table"] == "all_source_astrometry"),
             dropped={k: v for k, v in reasons.items() if k != "ok"})
    P(f"A2.6 counts: {json.dumps(c)}")
    edges = json.load(open(SB1 / "sb1_dr3.json"))["edges"]
    perbin = []
    for lo, hi in edges:
        if hi <= 15.0: continue
        ss = [s for s in ids if lo <= rgc[s] < hi]; st = [status[s] for s in ss]
        perbin.append(dict(bin=[lo, hi], stars=len(ss), written=sum(1 for w, _ in st if w == "ok"), none=sum(1 for _, n in st if n == 0),
                           one=sum(1 for _, n in st if n == 1), several=sum(1 for _, n in st if n > 1)))
    P("A2.6 per bin from 15 kpc (Ou's RGC, the DR3 gate's edges; SB1's DR4 bins may differ):")
    for b in perbin: P(f"  [{b['bin'][0]:.1f},{b['bin'][1]:.1f}) stars {b['stars']} written {b['written']} none {b['none']} one {b['one']} several {b['several']}")
    kra, kde = k4(rows, dr3pm); k4ok = kra < 0.1 and kde < 0.1
    P(f"K4 median |DR4 - DR3| pmra {kra:.4g}, pmdec {kde:.4g} mas/yr (< 0.1 each) -> {'PASS' if k4ok else 'K4 FAIL: check the transport (queries, file, column mapping); A2.1 is not changed'}")
    if exact: P("NOTE: no cross-match table in the spec: the exact identifier was used (A2.1 last line).")
    P(f"files: {f_all.name} sha256 {sha(f_all)} ({len(rows)} rows); {f_one.name} sha256 {sha(f_one)}")
    P(f"next: python3 -B {SB1.relative_to(REPO)}/sb1_curve_a2.py --catalog OU.fits --run dr4 --pm {f_all}  (sha256 of the script must be 4b431be2...)")
    json.dump(dict(release=a.release, spec=spec, counts=c, per_bin=perbin, K4=[kra, kde], K4_pass=k4ok, exact_id=exact,
                   queries=nq, files={f_all.name: sha(f_all), f_one.name: sha(f_one)}, catalog_sha256=sha(a.catalog)),
              open(out / f"spm1_{a.release}_report.json", "w"), indent=1)
    open(out / f"spm1_{a.release}_report.out", "w").write("\n".join(L) + "\n")
    return 0 if k4ok else 3


if __name__ == "__main__":
    sys.exit(main())
