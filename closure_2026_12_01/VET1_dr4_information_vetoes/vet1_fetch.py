#!/usr/bin/env python3
"""VET1 per-star column fetch (FROZEN_CRITERIA.md section 1, third bullet), in the SPM1 pattern.

Fetches, by source_id IN (...) batches, the columns that the spec JSON names (names only) for the stars of one
catalogue CSV (source_id1, source_id2), and writes one per-star CSV for vet1_rows.py: header 'source_id' then
'<table>.<column>'. V2's table always; V1's tables only once the owner has set spec v1.reading (until then no V1
column is fetched, so no V1 data row exists before the V1 reading is fixed).

REFUSES to send anything unless BOTH: a line beginning with the spec's approval prefix ('GO VET1' for DR4; 'GO VET1 DR3'
for the DR3 K2 rehearsal; a 'GO VET1 DR3' line does not open DR4) is in
dr4_push_2026_11_05/DP3_release_day/OWNER_APPROVAL_DR4.md, AND --owner-go-recorded "<text>" is passed. A socket guard
is installed at start and lifted only after both checks pass. --print-queries prints the queries and sizes, sends
nothing. Batches are cached by query hash (resumable); failed queries back off and retry.

  python3 -B vet1_fetch.py --catalog CAT.csv --spec vet1_spec_dr4.json --out-dir DIR --print-queries
  python3 -B vet1_fetch.py --catalog CAT.csv --spec vet1_spec_dr4.json --out-dir DIR --owner-go-recorded "<GO line>"
kappa = 1/2 FITTED; footings never pooled. VET1 has no verdict weight for any theory.
"""
import sys
sys.dont_write_bytecode = True
import socket

_REAL_SOCKET, _REAL_CC = socket.socket, socket.create_connection


class _NoNet(socket.socket):
    def __init__(self, *a, **k):
        raise RuntimeError("VET1 socket guard: no network before the owner's GO VET1 is verified")


socket.socket = _NoNet
socket.create_connection = lambda *a, **k: (_ for _ in ()).throw(RuntimeError("VET1 socket guard"))

import argparse, csv, hashlib, json, math, time
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
APPROVAL = REPO / "dr4_push_2026_11_05" / "DP3_release_day" / "OWNER_APPROVAL_DR4.md"
SYNC_CAP = 2000
BATCH = 500
WAITS = (10, 30, 60, 120, 300, 600)
EST_ROW_BYTES = 200          # generous: VOTable text per returned row of a few numeric columns
EST_ID_CHARS = 21            # one 19-digit source_id plus ', '


def batches(ids, n=BATCH):
    ids = list(ids)
    return [ids[i:i + n] for i in range(0, len(ids), n)]


def inlist(table, cols, id_col, ids):
    return (f"SELECT {', '.join('t.' + c for c in [id_col] + list(cols))} FROM {table} AS t "
            f"WHERE t.{id_col} IN ({', '.join(str(int(i)) for i in ids)})")


def fetch_plan(spec):
    """[(table, id_col, [columns])] for V2 plus the chosen V1 reading (none if unset)."""
    v = spec["v2"]
    plan = {v["table"]: (v["id_col"], [v["nb_transits"], v["renormalised_gof"], v["chisq_pvalue"]])}
    rd = spec["v1"].get("reading")
    if rd:
        for f in spec["v1"]["readings"][rd].get("fetch", []):
            idc, cols = plan.get(f["table"], (f["id_col"], []))
            plan[f["table"]] = (idc, cols + [c for c in f["columns"] if c not in cols])
    return [(t, i, c) for t, (i, c) in plan.items()]


def star_ids(catalog):
    with open(catalog, newline="") as fh:
        ids = []
        for r in csv.DictReader(fh):
            ids += [int(r["source_id1"]), int(r["source_id2"])]
    return list(dict.fromkeys(ids))


def approval_ok(spec):
    if not APPROVAL.exists(): return False
    pre, ex = spec["approval_prefix"], spec.get("approval_exclude_prefix")
    return any(l.startswith(pre) and not (ex and l.startswith(ex)) for l in APPROVAL.read_text().splitlines())


def size_text(n_stars, plan):
    nq = math.ceil(n_stars / BATCH)
    out = []
    for t, i, c in plan:
        out.append(f"{t}: {nq} synchronous queries of <= {BATCH} ids ({n_stars} ids); <= {n_stars} rows expected "
                   f"(at most one row per source_id); ~{n_stars * EST_ROW_BYTES / 1e6:.1f} MB returned at "
                   f"{EST_ROW_BYTES} B/row; ~{BATCH * EST_ID_CHARS / 1e3:.0f} kB of ADQL per query")
    return out


def sha(p):
    return hashlib.sha256(open(p, "rb").read()).hexdigest()


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--catalog", required=True); ap.add_argument("--spec", required=True)
    ap.add_argument("--out-dir", required=True); ap.add_argument("--print-queries", action="store_true")
    ap.add_argument("--owner-go-recorded", default="")
    a = ap.parse_args(argv)
    spec = json.load(open(a.spec))
    L = []
    def P(s=""): print(s, flush=True); L.append(str(s))
    P(f"VET1 fetch, release {spec['release']}; spec {Path(a.spec).name}. Information only; kappa = 1/2 FITTED.")
    ids = star_ids(a.catalog); plan = fetch_plan(spec)
    P(f"catalogue {Path(a.catalog).name} sha256 {sha(a.catalog)[:16]}: {len(ids)} distinct stars")
    if not spec["v1"].get("reading"):
        P(f"V1: no reading set ({spec['v1'].get('status')}); no V1 column is fetched.")
    for s in size_text(len(ids), plan): P("  " + s)
    if a.print_queries:
        for t, i, c in plan: P(inlist(t, c, i, ids[:3]))
        P("(--print-queries: nothing sent)"); return 0
    if not (approval_ok(spec) and a.owner_go_recorded.strip()):
        P(f"REFUSED: needs --owner-go-recorded and a line beginning '{spec['approval_prefix']}' in "
          f"{APPROVAL.relative_to(REPO)}. Nothing sent."); return 10

    socket.socket, socket.create_connection = _REAL_SOCKET, _REAL_CC          # gate passed: lift the guard
    out = Path(a.out_dir); out.mkdir(parents=True, exist_ok=True); cache = out / "cache"; cache.mkdir(exist_ok=True)
    from astroquery.gaia import Gaia
    import numpy as np
    Gaia.ROW_LIMIT = -1
    def sync(q):
        f = cache / (hashlib.sha256(q.encode()).hexdigest()[:24] + ".json")
        if f.exists(): return json.load(open(f))
        for attempt in range(len(WAITS) + 1):
            try:
                t = Gaia.launch_job(q).get_results(); break
            except Exception as e:
                if attempt == len(WAITS): raise
                P(f"  query failed ({type(e).__name__}: {str(e)[:100]}); retry {attempt + 1} in {WAITS[attempt]} s")
                time.sleep(WAITS[attempt])
        def cell(v):
            if np.ma.is_masked(v): return None
            v = np.asarray(v)
            if v.dtype == bool: return bool(v)
            if np.issubdtype(v.dtype, np.integer): return int(v)
            if np.issubdtype(v.dtype, np.floating): return float(v)
            return str(v)
        rows = [{c: cell(r[c]) for c in t.colnames} for r in t]
        json.dump(rows, open(f, "w")); return rows

    stars = {s: {} for s in ids}; nq = {}; dup = {}
    for t, idc, cols in plan:
        todo = batches(ids); nq[t] = 0
        while todo:
            b = todo.pop(0); rows = sync(inlist(t, cols, idc, b)); nq[t] += 1
            if len(rows) >= SYNC_CAP:
                if len(b) == 1: raise RuntimeError(f"{t}: one id returned {len(rows)} rows")
                h = len(b) // 2; todo[:0] = [b[:h], b[h:]]; continue
            for r in rows:
                s = int(r[idc]); key = [f"{t}.{c}" for c in cols]
                if any(k in stars[s] for k in key): dup.setdefault(t, set()).add(s)
                for c in cols: stars[s][f"{t}.{c}"] = r[c]
        P(f"  {t}: {nq[t]} queries")
    if dup:
        P(f"STOP: duplicate rows per source_id in {sorted(dup)} ({ {k: len(v) for k, v in dup.items()} } stars); "
          f"no per-star file written; owner decides how to treat them."); return 5
    cols_all = [f"{t}.{c}" for t, _, cs in plan for c in cs]
    f_out = out / f"vet1_columns_{spec['release']}.csv"
    with open(f_out, "w", newline="") as fh:
        w = csv.writer(fh, lineterminator="\n"); w.writerow(["source_id"] + cols_all)
        for s in ids: w.writerow([s] + ["" if stars[s].get(c) is None else stars[s][c] for c in cols_all])
    got = {t: sum(1 for s in ids if any(f"{t}.{c}" in stars[s] for c in cs)) for t, _, cs in plan}
    P(f"wrote {f_out.name} ({len(ids)} stars; rows found per table {got}); sha256 {sha(f_out)}")
    json.dump(dict(release=spec["release"], plan=plan, queries=nq, rows_found=got, n_stars=len(ids),
                   catalog_sha256=sha(a.catalog), file=f_out.name, file_sha256=sha(f_out)),
              open(out / f"vet1_fetch_{spec['release']}_report.json", "w"), indent=1)
    open(out / f"vet1_fetch_{spec['release']}_report.out", "w").write("\n".join(L) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
