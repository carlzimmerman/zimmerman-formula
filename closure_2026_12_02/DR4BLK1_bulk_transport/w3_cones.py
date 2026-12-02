#!/usr/bin/env python3
"""DR4BLK1 product W3: the neighbour cones of cut 13 (step G7) read from ESA's bulk-download repository.
Criteria: FROZEN_CRITERIA.md and ADDENDUM_W3_2026-12-02.md (committed before this code). Decisions 2026-12-02c ("Yes, go
ahead") and 2026-12-02e ("yes use the bulk files for the cones"). kappa = 1/2 FITTED; footings never pooled; not theory
closed. Nothing here says the data favour the framework. It flags no third star, applies no cut, computes no statistic.

Transport only. The registered fetcher (prep_2026/gaia_dr4_prep/dr4_ready_1/dr4_archive_fetch.py, spec dr4_all_source)
is imported READ-ONLY by path (sha256 of every imported module checked against the committed blob and the release
script's registered hash, before and after); its plan (plan_pairs), coverage assertion (plan_coverage), exact-cone
filter (assemble_exact), completeness check (local_completeness), FITS writer (write_fits) and manifest are used as they
are. Only the query layer is replaced: instead of `SELECT ... FROM all_source_astrometry AS a LEFT OUTER JOIN
all_source_photometry AS p ON p.source_id = a.source_id WHERE (a.source_id >= lo AND a.source_id < hi) OR ...`, the rows
are read from the bulk Parquet files (w3_reader.py) for the same planned ranges, joined here with LEFT OUTER JOIN
semantics, written to FITS and read back through the fetcher's own `table_arrays`, exactly as fetch_units does with the
archive's FITS answers; the fetcher's per-batch gates (check_columns, the join-multiplicity stop, the NULL-G count) run
on every part.

Two assembly modes (W3 departure D2, w3_DEPARTURES.md):
  single   (raw rows <= --single-max-rows): the fetcher's own run_fetch end to end, with fetch_units replaced by the
           bulk layer (the pattern of the fetcher's offline test, which replaces launch_query).
  chunked  (larger): run_fetch's own steps in the same order, but assemble_exact / local_completeness / write_fits are
           called per chunk of pairs on the raw rows lying (by position) within each chunk's cones, and the chunk FITS
           files are concatenated into one file. Needed because at the registered size (~49,000 candidates, ~20 million
           raw rows) the single call would hold several GB, against the 1.5 GB per-job limit.

Network: anonymous HTTPS range GETs to cdn.gea.esac.esa.int under /Gaia/gdr4/All-source/ only (every other host is
refused at the socket level), no TAP / ADQL, no login; astroquery is stubbed so nothing can contact the archive.

Run (the real run, once the candidate list exists):
  python3 -B closure_2026_12_02/DR4BLK1_bulk_transport/w3_cones.py --stage-a real_research/data/widebinaries/dr4_extract/stage_A.npz \
     --pairs-csv dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/candidates_dr4.csv --tag dr4_all \
     --out-dir real_research/data/widebinaries/dr4_extract_bulk/dp3_q1_bulk --manifest closure_2026_12_02/DR4BLK1_bulk_transport/w3_manifest_q1_dr4_all.json
"""
import sys
sys.dont_write_bytecode = True
import argparse, hashlib, json, os, shutil, socket, subprocess, time, types
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
READY = REPO / "prep_2026" / "gaia_dr4_prep" / "dr4_ready_1"
RELEASE_SH = REPO / "dr4_push_2026_11_05" / "DP3_release_day" / "dr4_release_day.sh"
FETCHER_FILES = [READY / "dr4_archive_fetch.py", READY / "q1_pilot_ranges.py", READY / "cut13_allsource.py",
                 REPO / "prep_2026" / "gaia_dr4_prep" / "catalog_builder_dr4" / "cut13.py", READY / "q1_cones_dr4.py"]
DEFAULT_FOOTER_CACHE = REPO / "real_research" / "data" / "widebinaries" / "dr4_extract_bulk" / "w3_footer_cache"
SPEC_NAME = "dr4_all_source"
SINGLE_MAX_ROWS = 5_000_000
STORE_LEVEL = 10
GO_TEXT = ("transport: ESA bulk-download repository (departure, owner 2026-12-02; decisions 2026-12-02c 'Yes, go ahead' and 2026-12-02e "
           "'yes use the bulk files for the cones'); lane DR4BLK1 product W3, no archive query; archive spot-check SPOT-CHECK PENDING")
TRANSPORT_LINE = "transport: ESA bulk-download repository (departure, owner 2026-12-02); archive spot-check SPOT-CHECK PENDING"

sys.path.insert(0, str(HERE))
import w3_reader as RD


# ================================================================================================ guards
def _stub_getattr(name):
    def ga(attr):
        if attr.startswith("__"):
            raise AttributeError(attr)
        raise RuntimeError(f"{name}.{attr}: astroquery is stubbed in W3 (no archive access)")
    return ga


def guard_network(allow=RD.HOST):
    """refuse every name resolution except the CDN host (so no archive, TAP or other connection can open)."""
    real = socket.getaddrinfo

    def gai(host, *a, **k):
        if host != allow:
            raise RuntimeError(f"network access to {host!r} refused (W3 allows only {allow})")
        return real(host, *a, **k)
    socket.getaddrinfo = gai
    for name in ("astroquery", "astroquery.gaia", "astroquery.utils", "astroquery.utils.tap"):
        m = types.ModuleType(name)
        m.__getattr__ = _stub_getattr(name)
        m.__file__ = None
        sys.modules[name] = m


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def module_hashes():
    """sha256 of each fetcher module on disk, of its committed blob (git show HEAD:path, read only) and the release script's registered hash."""
    reg = {}
    if RELEASE_SH.exists():
        for line in RELEASE_SH.read_text().splitlines():
            parts = line.split()
            if len(parts) == 2 and len(parts[0]) == 64:
                reg[parts[1].split("/")[-1]] = parts[0]
    out = {}
    for p in FETCHER_FILES:
        rel = str(p.relative_to(REPO))
        try:
            blob = subprocess.run(["git", "show", f"HEAD:{rel}"], capture_output=True, cwd=str(REPO), check=True).stdout
            committed = hashlib.sha256(blob).hexdigest()
        except Exception:
            committed = None
        out[rel] = dict(disk=sha(p), committed=committed, registered=reg.get(p.name))
    return out


def check_hashes(h, when):
    bad = [k for k, v in h.items() if v["disk"] != v["committed"] or (v["registered"] and v["registered"] != v["disk"])]
    if bad:
        raise SystemExit(f"STOP ({when}): a fetcher module differs from its committed / registered blob: {bad}")


def load_fetcher():
    sys.path.insert(0, str(READY))
    import dr4_archive_fetch as F
    import q1_pilot_ranges as Q1
    import cut13_allsource as W1
    return F, Q1, W1


# ================================================================================================ spec -> bulk columns
def bulk_columns(spec):
    """(astrometry columns {out: src}, photometry columns {out: src}); refuses a spec this transport does not reproduce."""
    ok = (spec["table"] == RD.TABLES["astrometry"] and spec["strategy"] == "ranges" and spec["range_column"] == "source_id" and int(spec["range_div"]) == 2 ** 35
          and spec["join"] and spec["join"]["table"] == RD.TABLES["photometry"] and spec["join"]["key"] == "source_id" and spec["join"]["kind"] == "LEFT OUTER")
    if not ok:
        raise SystemExit(f"refused: the spec is not the all_source_astrometry LEFT OUTER JOIN all_source_photometry ranges form W3 reproduces: {spec}")
    return dict(spec["columns"]), dict(spec["join"]["columns"])


# ================================================================================================ C4 column audit (every footer)
VOSI = REPO / "dr4_push_2026_11_05" / "DP3_release_day" / "release_2026_12_02" / "datamodel" / "vosi_tables.xml"
VOT2PQ = {"long": "INT64", "double": "DOUBLE", "float": "FLOAT", "int": "INT32", "short": "INT32", "boolean": "BOOLEAN"}


def vosi_types(table):
    import re
    x = VOSI.read_text()
    i = x.find(f"<name>{table}</name>"); j = x.find("</table>", i)
    out = {}
    for c in re.findall(r"<column[^>]*>(.*?)</column>", x[i:j], re.S):
        out[re.search(r"<name>(.*?)</name>", c).group(1)] = re.search(r"<dataType[^>]*>(.*?)</dataType>", c).group(1)
    return out


def votable_field_types(footer):
    return footer.vot


def column_audit(footers, product, cols):
    """C4 (as B4): every column read exists flat under the archive's name, with the archive datatype (vosi_tables.xml),
    in every file of the product; plus what the page decoder needs (PLAIN, no dictionary, supported codec, page index,
    source_id statistics). Returns (record, list of problems); a problem stops the lane."""
    vt = vosi_types(RD.TABLES[product])
    probs, seen = [], {}
    for rel, f in footers.items():
        vf = votable_field_types(f)
        for c in cols:
            if c not in vt:
                probs.append(f"{c}: not in vosi_tables.xml for {RD.TABLES[product]}"); continue
            if c not in f.schema:
                probs.append(f"{rel}: no flat column {c}"); continue
            pt = f.schema[c]["ptype"]
            seen.setdefault(c, set()).add((pt, f.schema[c]["rep"], vf.get(c)))
            if pt != VOT2PQ.get(vt[c]):
                probs.append(f"{rel}: {c} is {pt} in the file, {vt[c]} in vosi_tables.xml")
            if vf.get(c) not in (None, vt[c]):
                probs.append(f"{rel}: {c} is '{vf.get(c)}' in the file's VOTable metadata, {vt[c]} in vosi_tables.xml")
            for g, rg in enumerate(f.rgs):
                m = rg["cols"][c]
                if m["dict_page_offset"] or not set(m["encodings"]) <= {"PLAIN", "RLE", "BIT_PACKED"}:
                    probs.append(f"{rel} rg {g}: {c} encodings {m['encodings']} / dictionary page")
                if m["codec"] not in RD.CODEC:
                    probs.append(f"{rel} rg {g}: {c} codec {RD.CODEC_NAME.get(m['codec'])}")
                if m["oi"][0] is None:
                    probs.append(f"{rel} rg {g}: {c} has no offset index")
        for g, rg in enumerate(f.rgs):
            m = rg["cols"]["source_id"]
            if m["ci"][0] is None or m["min"] is None:
                probs.append(f"{rel} rg {g}: source_id has no column index / statistics")
    rec = dict(product=RD.PRODUCTS[product], table=RD.TABLES[product], files=len(footers),
               columns={c: dict(vosi=vt.get(c), parquet_type_repetition_votable=sorted(map(str, seen.get(c, [])))) for c in cols}, problems=len(probs))
    return rec, probs


# ================================================================================================ the bulk query layer
def plan_files(footers, pmap, ranges):
    """files whose row groups meet a range (from the footer statistics), in source_id order; and per-range coverage."""
    touched = []
    seen = set()
    for rel, g, mn, mx, nl, nr in pmap["rows"]:
        if rel not in seen and ranges.overlaps(mn, mx):
            seen.add(rel); touched.append(rel)
    for rel, g in pmap["no_stats"]:
        if rel not in seen:
            seen.add(rel); touched.append(rel)
    cov = RD.range_coverage(pmap, ranges)
    return touched, cov


def project_bytes(tr, foot, touched, ranges, cols, footer_cache, gap, workers):
    """the bytes and GETs read_file_rows will read for these files (from the page indexes; no data page is read)."""
    from concurrent.futures import ThreadPoolExecutor
    cols = list(dict.fromkeys(["source_id"] + list(cols)))
    jobs = [(rel, g) for rel in touched for g in RD.select_row_groups(foot[rel], ranges)]
    with ThreadPoolExecutor(workers) as ex:
        pis = list(ex.map(lambda x: (x, RD.fetch_page_index(tr, foot[x[0]], x[1], cols, footer_cache)[0]), jobs))
    nb = ng = 0
    for (rel, g), pi in pis:
        nrows = foot[rel].rgs[g]["num_rows"]
        sp = RD.selected_pages(pi, ranges)
        if not sp:
            continue
        spans = [RD.page_row_spans(pi["oi"]["source_id"], nrows)[j] for j in sp]
        for c in cols:
            oi = pi["oi"][c]
            need = RD.pages_for_rows(oi, nrows, spans) if c != "source_id" else sp
            for s_, e_, _ in RD.coalesce(oi, need, gap):
                nb += e_ - s_; ng += 1
    return nb, ng


def read_parts(tr, product, files_meta, touched, ranges, cols, footer_cache, part_dir, gap, workers, log):
    """read every touched file of a product (resumable: one part per file)."""
    from concurrent.futures import ThreadPoolExecutor, as_completed
    part_dir = Path(part_dir) / RD.PRODUCTS[product]
    part_dir.mkdir(parents=True, exist_ok=True)
    recs, todo = {}, []
    for rel in touched:
        dj = part_dir / (Path(rel).stem + ".done.json")
        if dj.exists():
            recs[rel] = json.loads(dj.read_text()); recs[rel]["resumed"] = True
        else:
            todo.append(rel)
    if recs:
        log(f"  {RD.PRODUCTS[product]}: {len(recs)} files already read (resume), {len(todo)} to read")
    t0 = time.time()

    def one(rel):
        out, rec = RD.read_file_rows(tr, files_meta[rel], ranges, cols, footer_cache, gap=gap)
        stem = Path(rel).stem
        np.savez(part_dir / (stem + ".tmp.npz"), **out)
        os.replace(part_dir / (stem + ".tmp.npz"), part_dir / (stem + ".npz"))
        (part_dir / (stem + ".done.json")).write_text(json.dumps(rec))
        return rel, rec

    with ThreadPoolExecutor(workers) as ex:
        futs = [ex.submit(one, rel) for rel in todo]
        for i, fu in enumerate(as_completed(futs)):
            rel, rec = fu.result()
            recs[rel] = rec
            if (i + 1) % 50 == 0 or i + 1 == len(todo):
                log(f"  {RD.PRODUCTS[product]}: {i + 1}/{len(todo)} files read this session, {time.time() - t0:.0f} s, ledger {tr.ledger.bytes / 1e9:.3f} GB")
    return recs


def load_part(part_dir, product, rel):
    z = np.load(Path(part_dir) / RD.PRODUCTS[product] / (Path(rel).stem + ".npz"))
    return {k: z[k] for k in z.files}


def left_outer_join(ast, phot_sid, phot_g, phot_ok, mutate_inner=False):
    """SQL LEFT OUTER JOIN of the astrometry rows `ast` (dict of arrays + __valid masks) with the photometry rows on
    source_id: one output row per (astrometry row, matching photometry row); an astrometry row with no match is kept once
    with a NULL G. Photometry rows with a NULL source_id never match. phot_* sorted by source_id."""
    sid = ast["source_id"]
    lo = np.searchsorted(phot_sid, sid, side="left"); hi = np.searchsorted(phot_sid, sid, side="right")
    cnt = hi - lo
    if mutate_inner:                                                # twin T3: an inner join
        keep_unmatched = np.zeros(len(sid), bool)
    else:
        keep_unmatched = cnt == 0
    reps = np.where(cnt > 0, cnt, keep_unmatched.astype(np.int64))
    a_idx = np.repeat(np.arange(len(sid)), reps)
    # photometry index for each output row (-1 = no photometry row)
    start = np.repeat(lo, reps)
    within = np.arange(len(a_idx)) - np.repeat(np.cumsum(reps) - reps, reps)
    p_idx = np.where(np.repeat(cnt, reps) > 0, start + within, -1)
    out = {k: v[a_idx] for k, v in ast.items()}
    g = np.zeros(len(a_idx), phot_g.dtype); gok = np.zeros(len(a_idx), bool)
    m = p_idx >= 0
    g[m] = phot_g[p_idx[m]]; gok[m] = phot_ok[p_idx[m]]
    return out, g, gok, dict(rows_in=int(len(sid)), rows_out=int(len(a_idx)), no_phot_row=int((cnt == 0).sum()), multi_phot_rows=int((cnt > 1).sum()),
                             null_g=int((m & ~gok).sum()))


def archive_form(F, joined, g, gok, ast_cols, phot_cols, path):
    """the rows as the archive would answer: one astropy Table (columns in the select order, archive datatypes, NULL = masked),
    written as FITS and read back through the fetcher's own table_arrays (what fetch_units does with each cached batch)."""
    from astropy.table import Table, MaskedColumn
    T = Table()
    names = {**{o: ("a", s) for o, s in ast_cols.items()}, **{o: ("p", s) for o, s in phot_cols.items()}}
    for out in F.OUT_COLS:
        side, src = names[out]
        if side == "a":
            v, ok = joined[src], joined[src + "__valid"]
        else:
            v, ok = g, gok
        T[out] = MaskedColumn(v, mask=~ok) if (~ok).any() else v
    T.write(path, format="fits", overwrite=True)
    nb = Path(path).stat().st_size
    return F.table_arrays(Table.read(path, format="fits")), nb


def bulk_fetch(F, P, spec, cache, footer_cache, cap_bytes, conn, gap, man, log, mutate_inner=False):
    """the replacement of fetch_units: returns (list of part FITS paths in source_id order, st, bulk record). Resumable."""
    t0 = time.time()
    cache = Path(cache); cache.mkdir(parents=True, exist_ok=True)
    ph = F.plan_hash(P, spec)
    state = cache / "state.json"
    prev_bytes = 0
    if state.exists():
        s = json.loads(state.read_text())
        assert s["plan_hash"] == ph, "the cache belongs to a different plan: refusing to resume (move or delete the cache directory)"
        prev_bytes = s.get("bytes_previous_sessions", 0) + s.get("bytes_this_session", 0)
    ledger = RD.Ledger(cap_bytes=cap_bytes, start=prev_bytes)
    tr = RD.HttpTransport(ledger, conn) if not isinstance(footer_cache, tuple) else footer_cache[1](ledger)
    fc = footer_cache if not isinstance(footer_cache, tuple) else footer_cache[0]

    def save_state(**k):
        state.write_text(json.dumps(dict(plan_hash=ph, bytes_previous_sessions=prev_bytes, bytes_this_session=ledger.bytes - prev_bytes, **k)))
    save_state()
    ast_cols, phot_cols = bulk_columns(spec)
    ranges = RD.Ranges(P["rng"])
    bulk = dict(transport=tr.name, source=RD.BASE, products={}, ranges=len(P["rng"]))
    parts, st_resumed, projected = {}, [0], {}
    for product, cols in (("astrometry", list(ast_cols.values())), ("photometry", list(phot_cols.values()))):
        files, lsha, md5 = RD.load_listing(tr, product, fc)
        sizes = dict(files)
        foot, new = RD.fetch_all_footers(tr, files, fc, workers=conn, log=log, keep=set(cols) | {"source_id"})
        audit, probs = column_audit(foot, product, cols)
        if probs:
            (cache / f"C4_problems_{product}.txt").write_text("\n".join(probs) + "\n")
            raise F.SchemaMismatch(f"C4 column audit ({RD.PRODUCTS[product]}): {len(probs)} problem(s), first: {probs[:3]}; stopping, no substitute column")
        pmap = RD.partition_map(foot)
        if pmap["overlaps"]:
            raise SystemExit(f"STOP: C2: row-group source_id spans overlap in {RD.PRODUCTS[product]}: {pmap['overlaps'][:3]}")
        touched, cov = plan_files(foot, pmap, ranges)
        log(f"  {RD.PRODUCTS[product]}: {len(files)} files in the listing, {new} footers fetched now; {len(touched)} files meet the planned ranges; "
            f"{int((cov == 0).sum())} of {len(cov)} ranges meet no row group (they hold no row)")
        todo = [r for r in touched if not (cache / "parts" / RD.PRODUCTS[product] / (Path(r).stem + ".done.json")).exists()]
        pb, pg_ = project_bytes(tr, foot, todo, ranges, cols, fc, gap, conn)
        projected[product] = (pb, pg_)
        log(f"  {RD.PRODUCTS[product]}: projected transfer for the {len(todo)} files still to read: {pb / 1e9:.2f} GB in {pg_:,d} GETs (coalescing gap {gap // 1024} KB)")
        if product == "astrometry":
            # the photometry projection is not known yet; stop now if astrometry alone passes the cap
            if ledger.bytes + pb > cap_bytes:
                raise RD.CapReached(f"projected {pb / 1e9:.2f} GB for the astrometry pages + {ledger.bytes / 1e9:.2f} GB already transferred > the {cap_bytes / 1e9:.0f} GB cap; "
                                    f"nothing read; rerun with --gap-kb 0 (fewer bytes, more GETs) or report to the owner")
        elif ledger.bytes + pb > cap_bytes:
            raise RD.CapReached(f"projected {pb / 1e9:.2f} GB for the photometry pages + {ledger.bytes / 1e9:.2f} GB already transferred > the {cap_bytes / 1e9:.0f} GB cap; "
                                f"the astrometry pages are cached; rerun with --gap-kb 0 or report to the owner")
        recs = read_parts(tr, product, foot, touched, ranges, cols, fc, cache / "parts", gap, conn, log)
        del foot
        st_resumed[0] += sum(1 for x in touched if recs[x].get("resumed"))
        parts[product] = touched
        bulk["products"][product] = dict(folder=RD.PRODUCTS[product], table=RD.TABLES[product], listing_sha256=lsha, files_in_listing=len(files),
                                         footers_fetched_this_session=new, column_audit=audit,
                                         partition_map=dict(row_groups=len(pmap["rows"]), row_groups_without_statistics=len(pmap["no_stats"]), overlapping_spans=len(pmap["overlaps"])),
                                         ranges_meeting_no_row_group=int((cov == 0).sum()),
                                         ranges_meeting_no_row_group_list=[[int(ranges.lo[i]), int(ranges.hi[i])] for i in np.flatnonzero(cov == 0)[:2000]],
                                         files_read=[dict(file=r["file"], listed_size=sizes[r["file"]], read="byte ranges", footer_sha256=r["footer_sha256"],
                                                          row_groups=r["row_groups"], rows=r["rows"], bytes=r["bytes"], gets=r["gets"]) for r in (recs[x] for x in touched)],
                                         rows=int(sum(recs[x]["rows"] for x in touched)), bytes_pages=int(sum(recs[x]["bytes"] for x in touched)))
        save_state()
    # photometry lookup (sorted by source_id; NULL source_id never matches)
    ps, pg, pok = [], [], []
    for rel in parts["photometry"]:
        z = load_part(cache / "parts", "photometry", rel)
        sc = phot_cols["phot_g_mean_mag"]
        m = z["source_id__valid"]
        ps.append(z["source_id"][m]); pg.append(z[sc][m]); pok.append(z[sc + "__valid"][m])
    ps = np.concatenate(ps) if ps else np.zeros(0, np.int64)
    pg = np.concatenate(pg) if pg else np.zeros(0, np.float32)
    pok = np.concatenate(pok) if pok else np.zeros(0, bool)
    o = np.argsort(ps, kind="stable"); ps, pg, pok = ps[o], pg[o], pok[o]
    # the joined rows, part by part (one part = one astrometry file), through the archive form and the fetcher's gates
    fits_dir = cache / "fits"; fits_dir.mkdir(exist_ok=True)
    out_files, st = [], dict(calls=0, truncated=0, rows=0, accepted_bytes=0, received_bytes=0, seq=0, resumed_batches=0, no_g=0, t0=t0, halvings_after_failure=0)
    jstat = dict(rows_in=0, rows_out=0, no_phot_row=0, multi_phot_rows=0, null_g=0)
    for i, rel in enumerate(parts["astrometry"]):
        z = load_part(cache / "parts", "astrometry", rel)
        if len(z["source_id"]) == 0:
            continue
        if not z["source_id__valid"].all():
            raise RuntimeError("a NULL source_id passed the range test")
        if np.any(np.diff(z["source_id"]) < 0):
            o2 = np.argsort(z["source_id"], kind="stable"); z = {k: v[o2] for k, v in z.items()}
        joined, g, gok, js = left_outer_join(z, ps, pg, pok, mutate_inner=mutate_inner)
        for k in jstat:
            jstat[k] += js[k]
        path = fits_dir / f"p{i:06d}.fits"
        arrs, nb = archive_form(F, joined, g, gok, ast_cols, phot_cols, path)
        if F._VALIDATE:
            F.check_columns(arrs, spec, f"part {i} ({Path(rel).name}): ")
        if F._CHECK_MULT:
            sid = arrs["source_id"]
            if len(np.unique(sid)) != len(sid):
                raise F.JoinMultiplicity(f"part {i}: {len(sid) - len(np.unique(sid))} repeated source_id rows (the join multiplied rows): stopping, nothing is repaired")
        st["no_g"] += F.n_null_g(arrs); st["rows"] += len(arrs["source_id"]); st["accepted_bytes"] += nb; st["seq"] += 1
        out_files.append(path)
    st["received_bytes"] = ledger.bytes
    st["resumed_batches"] = st_resumed[0]
    st["calls"] = 0                                                                     # archive queries: none
    st["seconds_this_session"] = round(time.time() - t0, 1)
    bulk.update(projected_bytes_gets={k: list(v) for k, v in projected.items()}, join=jstat, bytes_transferred_total=ledger.bytes, bytes_this_session=ledger.bytes - prev_bytes, http_gets_this_session=ledger.gets,
                parts=len(out_files), seconds_fetch_this_session=st["seconds_this_session"], cap_bytes=cap_bytes, connections=conn, coalesce_gap_bytes=gap)
    # source_id unique over all parts (file spans are disjoint, C2; checked again here)
    save_state(done=True)
    man["schema_probe"] = dict(kind="bulk column audit C4 (replaces the archive schema probe; no archive query)",
                               astrometry=bulk["products"]["astrometry"]["column_audit"], photometry=bulk["products"]["photometry"]["column_audit"])
    return out_files, st, bulk


def concat_arrays(F, files):
    """what fetch_units does at its end: read every cached batch through table_arrays and concatenate per column."""
    from astropy.table import Table
    cols = {}
    for f in files:
        a = F.table_arrays(Table.read(f, format="fits"))
        for k, v in a.items():
            cols.setdefault(k, []).append(v)
    if not cols:
        return {c: np.zeros(0) for c in F.OUT_COLS}
    return {k: np.concatenate(v) for k, v in cols.items()}


# ================================================================================================ chunked assembly
def build_store(F, files, store_dir, log, n_buckets=64):
    """the raw rows (archive form) in one on-disk table sorted by the level-10 HEALPix pixel of their POSITION, so that
    the rows near any cone can be gathered without holding all rows in memory. Plain file I/O (no memory map, whose dirty
    pages would stay resident): rows are appended to bucket files by pixel range, then each bucket is sorted in memory and
    appended to the final column files. Identifiers are unique across parts (each part is one file's rows, checked unique
    by the fetcher's gate; the parts' source_id spans are checked disjoint here)."""
    import healpy as hp
    from astropy.table import Table
    store_dir = Path(store_dir); store_dir.mkdir(parents=True, exist_ok=True)
    bdir = store_dir / "buckets"; bdir.mkdir(exist_ok=True)
    npix = 12 * 4 ** STORE_LEVEL
    shift = int(np.ceil(np.log2(npix / n_buckets)))
    dtypes, spans, n = None, [], 0
    handles = {}
    for f in files:
        a = F.table_arrays(Table.read(f, format="fits"))
        ra, dec = np.asarray(a["ra"], float), np.asarray(a["dec"], float)
        if not (np.isfinite(ra).all() and np.isfinite(dec).all()):
            raise RuntimeError(f"{f}: a raw row without a position")
        if dtypes is None:
            dtypes = {k: np.dtype(v.dtype.newbyteorder("=")) for k, v in a.items()}
        s_ = np.asarray(a["source_id"], np.int64)
        if len(s_):
            spans.append((int(s_.min()), int(s_.max())))
        pix = hp.ang2pix(2 ** STORE_LEVEL, ra, dec, nest=True, lonlat=True).astype(np.int64)
        bk = pix >> shift
        for b_ in np.unique(bk):
            m = bk == b_
            for k in list(dtypes) + ["_pix"]:
                key = (int(b_), k)
                if key not in handles:
                    handles[key] = open(bdir / f"b{int(b_):04d}_{k}.bin", "ab")
                v = pix[m] if k == "_pix" else np.asarray(a[k][m], dtypes[k])
                handles[key].write(np.ascontiguousarray(v).tobytes())
        n += len(ra)
    for h in handles.values():
        h.close()
    spans.sort()
    if any(spans[i + 1][0] <= spans[i][1] for i in range(len(spans) - 1)):
        raise F.JoinMultiplicity("the source_id spans of two parts overlap: a source_id may repeat across parts; stopping, nothing is repaired")
    keys = list(dtypes or {})
    outs = {k: open(store_dir / f"{k}.bin", "wb") for k in keys + ["_pix"]}
    allt = dict(dtypes or {}); allt["_pix"] = np.dtype(np.int64)
    for b_ in sorted({k[0] for k in handles}):
        pix = np.fromfile(bdir / f"b{b_:04d}__pix.bin", np.int64)
        o = np.argsort(pix, kind="stable")
        for k in keys + ["_pix"]:
            v = np.fromfile(bdir / f"b{b_:04d}_{k}.bin", allt[k])
            outs[k].write(np.ascontiguousarray(v[o]).tobytes())
            (bdir / f"b{b_:04d}_{k}.bin").unlink()
    for h in outs.values():
        h.close()
    (store_dir / "store.json").write_text(json.dumps(dict(n=n, dtypes={k: allt[k].str for k in allt})))
    log(f"  store: peak memory so far {rss_gb():.2f} GB")
    log(f"  store: {n:,d} raw rows (unique source_id), sorted by level-{STORE_LEVEL} position pixel")
    return n, keys


def gather(store_dir, keys, va, vb, R, margin_arcsec=1.0):
    """every stored raw row whose level-10 position pixel meets a cone (radius R + margin) of the chunk's pairs, read by
    seek and read (no memory map kept)."""
    import healpy as hp
    meta = json.loads((Path(store_dir) / "store.json").read_text())
    dts = {k: np.dtype(v) for k, v in meta["dtypes"].items()}
    pixc = np.memmap(Path(store_dir) / "_pix.bin", np.int64, mode="r", shape=(meta["n"],)) if meta["n"] else np.zeros(0, np.int64)
    pix = set()
    for k in range(len(R)):
        for v in (va[k], vb[k]):
            pix.update(hp.query_disc(2 ** STORE_LEVEL, v, np.radians((R[k] + margin_arcsec) / 3600), inclusive=True, nest=True).tolist())
    pix = np.array(sorted(pix), np.int64)
    runs = []
    if len(pix) and meta["n"]:
        brk = np.flatnonzero(np.diff(pix) != 1)
        st = np.concatenate([[0], brk + 1]); en = np.concatenate([brk, [len(pix) - 1]])
        i0 = np.searchsorted(pixc, pix[st], side="left"); i1 = np.searchsorted(pixc, pix[en], side="right")
        for x, y in zip(i0.tolist(), i1.tolist()):
            if y > x:
                if runs and x <= runs[-1][1]:
                    runs[-1][1] = max(runs[-1][1], y)
                else:
                    runs.append([x, y])
    del pixc
    tot = sum(y - x for x, y in runs)
    out = {}
    for k in keys:
        dt = dts[k]; buf = np.empty(tot, dt); j = 0
        with open(Path(store_dir) / f"{k}.bin", "rb") as fh:
            for x, y in runs:
                fh.seek(x * dt.itemsize)
                buf[j:j + y - x] = np.frombuffer(fh.read((y - x) * dt.itemsize), dt); j += y - x
        out[k] = buf
    return out


def concat_fits(parts, out):
    """one FITS binary table from chunk files written by the fetcher's write_fits: the same primary HDU and table header
    (NAXIS2 = the summed rows), the rows in chunk order, padding to 2,880 bytes. Every chunk header must equal the first
    except NAXIS2 (checked)."""
    from astropy.io import fits
    hdrs = []
    for p in parts:
        with fits.open(p, memmap=True) as h:
            hdrs.append((h[1].header.copy(), h[1]._data_offset if hasattr(h[1], "_data_offset") else h[1].fileinfo()["datLoc"], h[1].header["NAXIS1"] * h[1].header["NAXIS2"],
                         h[0].header.copy()))
    h0 = hdrs[0][0]
    strip = lambda h: [(c.keyword, str(c.value)) for c in h.cards if c.keyword != "NAXIS2"]
    for h, _, _, p0 in hdrs[1:]:
        if strip(h) != strip(h0) or p0.tostring() != hdrs[0][3].tostring():
            raise RuntimeError("chunk FITS headers differ (beyond NAXIS2): refusing to concatenate")
    total = sum(h["NAXIS2"] for h, _, _, _ in hdrs)
    th = h0.copy(); th["NAXIS2"] = total
    with open(out, "wb") as fo:
        fo.write(hdrs[0][3].tostring().encode("ascii"))
        fo.write(th.tostring().encode("ascii"))
        nbytes = 0
        for p, (h, loc, ln, _) in zip(parts, hdrs):
            with open(p, "rb") as fi:
                fi.seek(loc)
                left = ln
                while left:
                    b = fi.read(min(left, 1 << 24)); fo.write(b); left -= len(b); nbytes += len(b)
        pad = (-nbytes) % 2880
        fo.write(b"\0" * pad)


def run_chunked(F, Q1, P, spec, loc, tot, files, out_dir, tag, man, st, chunk_pairs, log, keep_intermediate=False):
    """run_fetch's steps after the fetch, chunk by chunk of pairs (memory); returns (man fields, lost list)."""
    out_dir = Path(out_dir)
    store = out_dir / f"q1_{tag}_bulkcache" / "store"
    n_raw, keys = build_store(F, files, store, log)
    tmpd = out_dir / f"q1_{tag}_bulkcache" / "chunks"; tmpd.mkdir(parents=True, exist_ok=True)
    loc_by = {}
    for x in (loc or []):
        loc_by.setdefault(x[0], []).append(x)
    lost, lost_ids, ex_no_g, n_exact, chunk_files, n_raw_fetcher = 0, [], 0, 0, [], None
    for c0 in range(0, P["n_pairs"], chunk_pairs):
        c1 = min(c0 + chunk_pairs, P["n_pairs"])
        Pc = dict(pick=P["pick"][c0:c1], R=P["R"][c0:c1], va=P["va"][c0:c1], vb=P["vb"][c0:c1])
        arrays = gather(store, keys, Pc["va"], Pc["vb"], Pc["R"])
        E, n_raw_fetcher = F.assemble_exact(arrays, Pc)
        if loc is not None:
            lc = [x for k in range(c0, c1) for x in loc_by.get(int(P["pick"][k]), [])]
            lost += F.local_completeness(E, lc)
            have = set(zip(E["pair_id"].astype(np.int64).tolist(), E["comp"].astype(np.int64).tolist(), E["source_id"].astype(np.int64).tolist()))
            lost_ids += [list(x) for x in lc if x not in have]
        ex_no_g += int(np.isnan(np.asarray(E["phot_g_mean_mag"], float)).sum()); n_exact += len(E["source_id"])
        cf = tmpd / f"c{c0:07d}.fits"
        F.write_fits(E, cf); chunk_files.append(cf)
        log(f"  chunk pairs [{c0}, {c1}): {len(arrays['source_id']):,d} raw rows gathered, {len(E['source_id']):,d} exact rows")
    out = out_dir / f"q1_{tag}_neighbours.fits"
    concat_fits(chunk_files, out)
    if not keep_intermediate:                                      # not needed for resuming (rebuilt from the parts)
        shutil.rmtree(tmpd, ignore_errors=True); shutil.rmtree(store, ignore_errors=True)
    return dict(n_raw=n_raw, n_raw_fetcher=n_raw_fetcher, n_exact=n_exact, ex_no_g=ex_no_g, lost=(lost if loc is not None else None), lost_ids=lost_ids, out=out, chunk_files=chunk_files)


# ================================================================================================ main
def rss_gb():
    import resource
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / (1e9 if sys.platform == "darwin" else 1e6)


def utc_now():
    return time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())


def run(a, log=print, transport_factory=None, mutate_inner=False):
    h0 = module_hashes(); check_hashes(h0, "before")
    F, Q1, W1 = load_fetcher()
    spec, sha_override = F.load_spec(SPEC_NAME, a.spec_json)
    bulk_columns(spec)
    P = F.plan_pairs(a.stage_a, a.pairs_csv, spec, a.max_pairs)
    txt, brief = F.pre_brief(P["n_pairs"])
    log(f"plan ({SPEC_NAME}, strategy {spec['strategy']}): {P['n_pairs']:,d} pairs; {P['n_pix']:,d} level-{Q1.LEVEL} pixels, {len(P['units']):,d} units; {P['area']:.1f} deg2")
    loc = Q1.local_in_cones(P) if spec["local_check"] else None
    tot, miss = F.plan_coverage(P, spec, loc) if loc is not None else (0, 0)
    log(f"offline coverage: {tot} local-extract sources inside the exact cones; {miss} have a source_id outside every planned range")
    assert miss == 0, "the planned ranges miss local-extract sources: the source_id -> pixel assumption or the margin is wrong; nothing is queried"
    log(f"  peak memory after the plan and the completeness list: {rss_gb():.2f} GB")
    if a.plan_only:
        return dict(plan_only=True, n_pairs=P["n_pairs"], n_units=len(P["units"]), n_pixels=P["n_pix"])
    out_dir, manifest_path = Path(a.out_dir), Path(a.manifest)
    out_dir.mkdir(parents=True, exist_ok=True)
    caps = dict(accepted_bytes=a.cap_gb * 1e9, received_bytes=a.cap_gb * 1e9, max_queries=1)
    commit = None
    try:
        commit = subprocess.run(["git", "rev-parse", "HEAD"], capture_output=True, text=True, cwd=str(REPO)).stdout.strip() or None
    except Exception:
        pass
    cache = out_dir / f"q1_{a.tag}_bulkcache"
    fc = a.footer_cache if transport_factory is None else (a.footer_cache, transport_factory)
    man0 = {}
    files, st, bulk = bulk_fetch(F, P, spec, cache, fc, a.cap_gb * 1e9, a.connections, a.gap_kb * 1024, man0, log, mutate_inner=mutate_inner)
    mode = a.mode if a.mode != "auto" else ("single" if st["rows"] <= SINGLE_MAX_ROWS else "chunked")
    log(f"bulk rows: {st['rows']:,d} raw rows in {len(files)} parts ({st['no_g']:,d} without G); {bulk['bytes_this_session'] / 1e6:.1f} MB transferred this session "
        f"({bulk['bytes_transferred_total'] / 1e6:.1f} MB in all), {bulk['http_gets_this_session']:,d} GETs, {st['seconds_this_session']:.0f} s; assembly mode {mode}")
    log(f"  peak memory after the bulk fetch and join: {rss_gb():.2f} GB")
    lost_ids = None
    if mode == "chunked":
        P["A"] = None                                                     # the extract is needed only by the plan and the completeness list (both done)
    if mode == "single":
        orig = F.fetch_units

        def fetch_units_bulk(P_, spec_, cache_, caps_, man_, manifest_path_, probe=True, launch=None):
            assert F.plan_hash(P_, spec_) == F.plan_hash(P, spec), "run_fetch planned differently from the bulk fetch"
            man_.update(man0)
            return concat_arrays(F, files), dict(st)
        F.fetch_units = fetch_units_bulk
        try:
            man = F.run_fetch(SPEC_NAME, a.stage_a, a.pairs_csv, out_dir, manifest_path, a.tag, caps=caps, go_text=GO_TEXT, spec_json=a.spec_json, max_pairs=a.max_pairs,
                              git_commit=commit)
        finally:
            F.fetch_units = orig
        from astropy.table import Table
        E = Table.read(out_dir / f"q1_{a.tag}_neighbours.fits", format="fits")
        if loc is not None:
            have = set(zip(np.asarray(E["pair_id"], np.int64).tolist(), np.asarray(E["comp"], np.int64).tolist(), np.asarray(E["source_id"], np.int64).tolist()))
            lost_ids = [list(x) for x in loc if x not in have]
            assert len(lost_ids) == man["local_extract_sources_missing_from_fetch"], "the listed missing identifiers disagree with the fetcher's count"
        bulk["raw_rows_unique_counted"] = int(len(np.unique(concat_arrays(F, files)["source_id"]))) if st["rows"] else 0
    else:
        man = dict(approval=GO_TEXT, tag=a.tag, spec_name=SPEC_NAME, spec=spec, spec_override_sha256=sha_override, utc_start=utc_now(), git_commit=commit, n_pairs=P["n_pairs"],
                   n_units=len(P["units"]), n_pixels=P["n_pix"], plan_hash=F.plan_hash(P, spec), caps=caps, pre_brief=brief,
                   pairs_csv_sha256=hashlib.sha256(open(a.pairs_csv, "rb").read()).hexdigest(), stage_a=str(a.stage_a), sync_cap_rows=F.SYNC_CAP, level=Q1.LEVEL,
                   margin_arcsec=Q1.MARGIN_ARCSEC)
        man.update(man0)
        r = run_chunked(F, Q1, P, spec, loc, tot, files, out_dir, a.tag, man, st, a.chunk_pairs, log)
        out = r["out"]
        man.update(rows_raw_unique=int(r["n_raw_fetcher"]), rows_exact=int(r["n_exact"]), rows_without_g_raw=int(st["no_g"]), rows_without_g_exact=r["ex_no_g"], file=out.name,
                   sha256=sha(out), bytes=out.stat().st_size, queries_total=st["calls"], truncated_results_discarded=st["truncated"], accepted_bytes=st["accepted_bytes"],
                   received_bytes=st["received_bytes"], batches_resumed_from_cache=st["resumed_batches"], halvings_after_failure=st["halvings_after_failure"],
                   seconds_this_session=st["seconds_this_session"], local_extract_sources_in_cones=tot if loc is not None else None,
                   local_extract_sources_missing_from_fetch=r["lost"], utc_end=utc_now())
        man["usable"] = bool(r["lost"] in (None, 0))
        lost_ids = r["lost_ids"] if loc is not None else None
        bulk["raw_rows_unique_counted"] = int(r["n_raw"])
        log(f"exact cone rows {r['n_exact']:,d} from {r['n_raw']:,d} unique raw rows ({st['no_g']:,d} without G); 0 archive queries, accepted {st['accepted_bytes'] / 1e6:.1f} MB, "
            f"received {st['received_bytes'] / 1e6:.1f} MB; local-extract sources missing from the fetch: {r['lost']}; wrote {out.name}")
        if r["lost"]:
            log("WARNING: the fetch is missing local-extract sources; do not use it")
    log(f"  peak memory at the end: {rss_gb():.2f} GB")
    h1 = module_hashes(); check_hashes(h1, "after")
    man.update(transport=TRANSPORT_LINE, transport_departure="owner 2026-12-02 (decisions 2026-12-02c, 2026-12-02e); lane DR4BLK1 product W3; ADDENDUM_W3_2026-12-02.md",
               spot_check_word="SPOT-CHECK PENDING", assembly_mode=mode, bulk=bulk,
               local_extract_missing_ids=lost_ids, local_extract_missing_ids_note="(pair_id, comp, source_id) of every local-extract source the fetcher's local_completeness counts as missing; "
               "listed, not classified, not repaired (classification by decision 2026-12-02d B1 is the release-day session's)",
               field_notes=dict(queries_total="archive queries: none (bulk transport)", accepted_bytes="bytes of the per-part FITS files (the archive's accepted-result analogue)",
                                received_bytes="bytes transferred from the bulk repository in all sessions (listings, footers, page indexes, data pages)",
                                caps="accepted_bytes / received_bytes hold the bulk transfer cap; max_queries = 1 only because run_fetch refuses a zero (no archive query is made)",
                                schema_probe="the C4 column audit of every footer replaces the archive schema probe",
                                rows_raw_unique="as the fetcher's own code computes it: assemble_exact returns len(T) of a dict of columns, i.e. the number of COLUMNS (10), "
                                                "not of rows (a quirk of the registered fetcher, reproduced, not repaired); the counted unique raw rows are bulk.raw_rows_unique_counted"),
               fetcher_module_sha256_before=h0, fetcher_module_sha256_after=h1, label=a.label, peak_memory_gb=round(rss_gb(), 3))
    manifest_path.write_text(json.dumps(man, indent=1, default=str) + "\n")
    return man


def parser():
    ap = argparse.ArgumentParser(description="DR4BLK1 W3: the cut-13 neighbour cones from ESA's bulk files (transport only)")
    ap.add_argument("--stage-a", required=True)
    ap.add_argument("--pairs-csv", required=True)
    ap.add_argument("--tag", required=True)
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--manifest", required=True)
    ap.add_argument("--plan-only", action="store_true")
    ap.add_argument("--max-pairs", type=int, default=None)
    ap.add_argument("--spec-json", default=None, help="the release's spec override (recorded with its sha256 by the fetcher's load_spec)")
    ap.add_argument("--footer-cache", default=str(DEFAULT_FOOTER_CACHE))
    ap.add_argument("--cap-gb", type=float, default=50.0)
    ap.add_argument("--connections", type=int, default=8)
    ap.add_argument("--gap-kb", type=int, default=256, help="coalesce page reads of a column across gaps up to this many KB (benchmark, 8 connections, 49,000-pair stand-in: 0 KB 32.0 GB ~1.2 h; 256 KB 38.2 GB ~0.5 h; 1-16 MB 42.5-43.5 GB, no faster)")
    ap.add_argument("--chunk-pairs", type=int, default=5000)
    ap.add_argument("--mode", choices=("auto", "single", "chunked"), default="auto")
    ap.add_argument("--label", default="")
    return ap


def main(argv=None):
    a = parser().parse_args(argv)
    if a.connections > RD.MAX_CONN:
        raise SystemExit(f"at most {RD.MAX_CONN} connections")
    guard_network()
    man = run(a)
    print(json.dumps({k: man.get(k) for k in ("n_pairs", "rows_raw_unique", "rows_exact", "local_extract_sources_missing_from_fetch", "usable", "assembly_mode", "file", "sha256")}, default=str))
    return 0


if __name__ == "__main__":
    sys.exit(main())
