#!/usr/bin/env python3
"""DR4BLK1 W3, check C6: the STAND-IN PILOT (not a result) and the transfer extrapolation.

pilot  At most 100 pairs of the DR3 final catalogue (wide_binaries_dr3.csv, seeded draw) as stand-in positions, with the DR3
       stage_A.npz as the plan's extract, run through the WHOLE W3 path (w3_cones.run: the fetcher's plan, coverage
       assertion, run_fetch with the bulk query layer, assemble_exact, local_completeness, write_fits, manifest) on the
       REAL DR4 bulk files, into a scratch folder; then the chunked mode on the same pairs (from the cache, no transfer),
       compared with the single mode; bytes, GETs and seconds per pair recorded; then every row is DISCARDED (the scratch
       folder is deleted; only counts and timings are kept in w3_pilot.out).
model  The transfer of the real run modelled from metadata only (footers and page indexes, no data page): a stand-in list
       of 49,000 pairs (the registered estimate) drawn (seeded) from the DR3 stage-F pairs, planned by the fetcher's own
       plan_pairs; for each product the row groups whose footer statistics meet the planned ranges, the identifier pages
       whose page statistics meet them, the pages of every other column holding the same rows, and the coalesced GETs,
       exactly as w3_reader.read_file_rows would read them. Also for the 6,210 DR3 final pairs.
DR3 positions stand in for DR4 candidates: everything here is a stand-in, never a result. No cut, no flag, no statistic.
Run: python3 -B closure_2026_12_02/DR4BLK1_bulk_transport/w3_pilot.py pilot|model   (appends to w3_pilot.out)"""
import sys
sys.dont_write_bytecode = True
import argparse, csv, json, resource, shutil, time
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import w3_cones as WC
WC.guard_network()
import w3_reader as RD

REPO = WC.REPO
DR3 = REPO / "real_research" / "data" / "widebinaries" / "dr3_extract"
SCRATCH_DEFAULT = None
SEED = 20261202
OUT = HERE / "w3_pilot.out"
LOG = []
LABEL = "STAND-IN PILOT, NOT A RESULT (DR3 positions, real DR4 bulk files; rows discarded)"


def P(s=""):
    print(s, flush=True); LOG.append(str(s))


def rss_gb():
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e9            # macOS: bytes


def write_pairs(path, s1, s2):
    with open(path, "w", newline="") as f:
        w = csv.writer(f); w.writerow(["source_id1", "source_id2"])
        for a, b in zip(s1, s2):
            w.writerow([int(a), int(b)])


def pilot(a):
    sc = Path(a.scratch); sc.mkdir(parents=True, exist_ok=True)
    rows = list(csv.DictReader(open(DR3 / "wide_binaries_dr3.csv")))
    rng = np.random.default_rng(SEED)
    pick = np.sort(rng.choice(len(rows), size=min(a.n_pairs, 100), replace=False))
    pc = sc / "standin_pairs.csv"
    write_pairs(pc, [rows[i]["source_id1"] for i in pick], [rows[i]["source_id2"] for i in pick])
    P(f"\n== C6 {LABEL}, {time.strftime('%Y-%m-%d %H:%M UTC', time.gmtime())}")
    P(f"   {len(pick)} pairs drawn (seed {SEED}) from the DR3 final catalogue's {len(rows):,d}; plan extract: DR3 stage_A.npz")
    out = sc / "out"
    args = WC.parser().parse_args(["--stage-a", str(DR3 / "stage_A.npz"), "--pairs-csv", str(pc), "--tag", "standin", "--out-dir", str(out), "--manifest", str(sc / "man_single.json"),
                                   "--footer-cache", a.footer_cache, "--cap-gb", str(a.cap_gb), "--connections", str(a.connections), "--gap-kb", str(a.gap_kb), "--mode", "single",
                                   "--label", LABEL])
    t0 = time.time()
    m1 = WC.run(args, log=P)
    t1 = time.time() - t0
    b = m1["bulk"]
    # the chunked mode on the same pairs, from the cache (no transfer)
    args2 = WC.parser().parse_args(["--stage-a", str(DR3 / "stage_A.npz"), "--pairs-csv", str(pc), "--tag", "standin", "--out-dir", str(out), "--manifest", str(sc / "man_chunked.json"),
                                    "--footer-cache", a.footer_cache, "--cap-gb", str(a.cap_gb), "--connections", str(a.connections), "--gap-kb", str(a.gap_kb), "--mode", "chunked",
                                    "--chunk-pairs", "13", "--label", LABEL])
    import os
    os.replace(out / "q1_standin_neighbours.fits", sc / "single_neighbours.fits")
    m2 = WC.run(args2, log=lambda s: None)
    from astropy.io import fits
    def rowset(p):
        with fits.open(p) as h:
            D = h[1].data
            cols = [c.name for c in h[1].columns]
            return {(int(x), int(y), int(z)): bytes(np.array(D[i:i + 1]).tobytes()) for i, (x, y, z) in enumerate(zip(D["pair_id"], D["comp"], D["source_id"]))}, [c.format for c in h[1].columns]
    r1, f1 = rowset(sc / "single_neighbours.fits"); r2, f2 = rowset(out / "q1_standin_neighbours.fits")
    same = r1 == r2 and f1 == f2
    keys = ("rows_raw_unique", "rows_exact", "rows_without_g_raw", "rows_without_g_exact", "local_extract_sources_in_cones", "local_extract_sources_missing_from_fetch", "usable")
    P(f"   single mode (the fetcher's run_fetch with the bulk query layer): wrote the neighbours file through assemble_exact and write_fits: OK")
    P(f"   counts: exact cone rows {m1['rows_exact']:,d}; raw rows (counted) {b['raw_rows_unique_counted']:,d}; raw rows without G {m1['rows_without_g_raw']:,d}; "
      f"exact rows without G {m1['rows_without_g_exact']:,d}; join: {b['join']}")
    P(f"   fetcher's completeness count on the DR3 stand-in extract: {m1['local_extract_sources_missing_from_fetch']} of {m1['local_extract_sources_in_cones']} DR3 stage-A sources "
      f"in the cones are not in the DR4 rows (DR3 ids against DR4: expected to be nonzero; a stand-in number, not classified, not a result)")
    P(f"   chunked mode (13 pairs per chunk, from the cache): same rows and bytes per row as single: {same}; counts equal: {all(m1[k] == m2[k] for k in keys)}; "
      f"bytes transferred by the chunked run: {m2['bulk']['bytes_this_session']:,d}")
    for p_ in ("astrometry", "photometry"):
        pr = b["products"][p_]
        nrg = sum(len(f["row_groups"]) for f in pr["files_read"]); npg = sum(g["pages_selected"] for f in pr["files_read"] for g in f["row_groups"])
        P(f"   {pr['folder']}: {len(pr['files_read'])} files, {nrg} row groups, {npg} identifier pages selected, {pr['rows']:,d} rows in ranges, {pr['bytes_pages'] / 1e6:.1f} MB of pages; "
          f"{pr['ranges_meeting_no_row_group']} ranges meet no row group; footers fetched now {pr['footers_fetched_this_session']}")
    secs = b["seconds_fetch_this_session"]
    P(f"   transfer: {b['bytes_this_session'] / 1e6:.1f} MB this session in {b['http_gets_this_session']:,d} GETs (footers / page indexes already cached by w3_audit / model count only if fetched now), "
      f"{secs:.0f} s for the bulk fetch, {t1:.0f} s for the whole single-mode run; per pair {b['bytes_this_session'] / len(pick) / 1e6:.2f} MB, "
      f"{b['http_gets_this_session'] / len(pick):.1f} GETs, {secs / len(pick):.2f} s; peak memory {rss_gb():.2f} GB")
    lin = 49000
    P(f"   LINEAR extrapolation to {lin:,d} pairs (no sharing of pages between pairs; an UPPER bound): {b['bytes_this_session'] / len(pick) * lin / 1e9:.1f} GB, "
      f"{secs / len(pick) * lin / 3600:.1f} h at this pilot's pace; the model below accounts for shared pages")
    res = dict(n_pairs=len(pick), bytes=b["bytes_this_session"], gets=b["http_gets_this_session"], seconds_fetch=secs, seconds_total=t1, rows_exact=m1["rows_exact"],
               rows_raw=b["raw_rows_unique_counted"], same_single_chunked=bool(same), peak_rss_gb=rss_gb())
    (sc / "pilot_counts.json").write_text(json.dumps(res))
    # DISCARD the rows
    if not a.keep:
        shutil.rmtree(out, ignore_errors=True)
        for f in ("single_neighbours.fits", "man_single.json", "man_chunked.json", "standin_pairs.csv"):
            (sc / f).unlink(missing_ok=True)
        P(f"   rows DISCARDED: the scratch output (neighbours files, caches, manifests, pair list) deleted; only these counts and timings are kept")
    return res


def model_plan(F, Q1, spec, stage_a, pairs_csv, footer_cache, tr, gaps=(0, 256 * 1024, 1024 * 1024), log=P):
    t0 = time.time()
    Pl = F.plan_pairs(stage_a, pairs_csv, spec)
    tplan = time.time() - t0
    ranges = RD.Ranges(Pl["rng"])
    ast_cols, phot_cols = WC.bulk_columns(spec)
    res = dict(n_pairs=Pl["n_pairs"], n_pix=Pl["n_pix"], n_ranges=len(Pl["rng"]), area=Pl["area"], seconds_plan=round(tplan, 1), products={})
    for product, cols in (("astrometry", list(ast_cols.values())), ("photometry", list(phot_cols.values()))):
        cols = ["source_id"] + cols
        files, _, _ = RD.load_listing(tr, product, footer_cache)
        foot, new = RD.fetch_all_footers(tr, files, footer_cache, workers=6, log=lambda s: None, keep=set(cols))
        pm = RD.partition_map(foot)
        touched, cov = WC.plan_files(foot, pm, ranges)
        tot = {g: dict(bytes=0, gets=0) for g in gaps}
        n_rg = n_pg = n_pg_tot = 0
        jobs = [(rel, g) for rel in touched for g in RD.select_row_groups(foot[rel], ranges)]
        from concurrent.futures import ThreadPoolExecutor
        t1 = time.time()
        with ThreadPoolExecutor(6) as ex:
            pis = list(ex.map(lambda x: (x, RD.fetch_page_index(tr, foot[x[0]], x[1], cols, footer_cache)[0]), jobs))
        for (rel, g), pi in pis:
            f = foot[rel]; nrows = f.rgs[g]["num_rows"]
            sp = RD.selected_pages(pi, ranges)
            n_rg += 1; n_pg += len(sp); n_pg_tot += len(pi["ci"]["min"])
            if not sp:
                continue
            spans = [RD.page_row_spans(pi["oi"]["source_id"], nrows)[j] for j in sp]
            for c in cols:
                oi = pi["oi"][c]
                need = RD.pages_for_rows(oi, nrows, spans) if c != "source_id" else sp
                for gp in gaps:
                    cs = RD.coalesce(oi, need, gp)
                    tot[gp]["bytes"] += sum(e - s for s, e, _ in cs); tot[gp]["gets"] += len(cs)
        all_rg = sum(len(f.rgs) for f in foot.values())
        res["products"][product] = dict(files=len(touched), files_total=len(files), row_groups=n_rg, row_groups_total=all_rg, id_pages=n_pg, id_pages_in_touched_rgs=n_pg_tot,
                                        pageindex_gets=2 * len(jobs), seconds_pageindex=round(time.time() - t1, 1),
                                        by_gap={str(k): v for k, v in tot.items()}, ranges_meeting_no_rg=int((cov == 0).sum()))
        log(f"   {RD.PRODUCTS[product]}: {len(touched)} of {len(files)} files, {n_rg} of {all_rg} row groups, {n_pg:,d} of {n_pg_tot:,d} identifier pages in them; "
            + "; ".join(f"gap {k // 1024} KB: {v['bytes'] / 1e9:.2f} GB in {v['gets']:,d} GETs" for k, v in tot.items()))
    return res


def model(a):
    F, Q1, W1 = WC.load_fetcher()
    spec = F.load_spec(WC.SPEC_NAME)[0]
    sc = Path(a.scratch); sc.mkdir(parents=True, exist_ok=True)
    led = RD.Ledger(cap_bytes=a.cap_gb * 1e9); tr = RD.HttpTransport(led, a.connections)
    S = np.load(DR3 / "stage_A.npz"); sid = S["source_id"]
    Fz = np.load(DR3 / "stage_F.npz")
    rng = np.random.default_rng(SEED)
    k = np.sort(rng.choice(len(Fz["a"]), size=49000, replace=False))
    pc = sc / "standin_49000.csv"; write_pairs(pc, sid[Fz["a"][k]], sid[Fz["b"][k]])
    rows = list(csv.DictReader(open(DR3 / "wide_binaries_dr3.csv")))
    pc2 = sc / "standin_dr3final.csv"; write_pairs(pc2, [r["source_id1"] for r in rows], [r["source_id2"] for r in rows])
    del S
    P(f"\n== C6 transfer MODEL from metadata only (footers and page indexes; no data page read), {time.strftime('%Y-%m-%d %H:%M UTC', time.gmtime())}; STAND-IN positions, not a result")
    out = {}
    for name, pcsv, desc in (("dr3_final_6210", pc2, "the 6,210 DR3 final pairs"), ("standin_49000", pc, f"49,000 pairs drawn (seed {SEED}) from the {len(Fz['a']):,d} DR3 stage-F pairs")):
        t0 = time.time(); b0 = led.bytes; g0 = led.gets
        P(f"  {desc}:")
        r = model_plan(F, Q1, spec, DR3 / "stage_A.npz", pcsv, a.footer_cache, tr)
        r["metadata_bytes_fetched"] = led.bytes - b0; r["metadata_gets"] = led.gets - g0; r["seconds"] = round(time.time() - t0, 1)
        gp = str(256 * 1024)
        tb = sum(r["products"][p]["by_gap"][gp]["bytes"] for p in r["products"]); tg = sum(r["products"][p]["by_gap"][gp]["gets"] for p in r["products"])
        r["total_bytes_gap256"] = tb; r["total_gets_gap256"] = tg
        P(f"   plan: {r['n_pairs']:,d} pairs, {r['n_pix']:,d} level-12 pixels, {r['n_ranges']:,d} ranges, {r['area']:.0f} deg2 (plan_pairs {r['seconds_plan']:.0f} s); "
          f"data pages to read at the default 256 KB gap: {tb / 1e9:.2f} GB in {tg:,d} GETs; metadata fetched for this model {r['metadata_bytes_fetched'] / 1e6:.0f} MB in {r['metadata_gets']:,d} GETs, {r['seconds']:.0f} s; "
          f"peak memory so far {rss_gb():.2f} GB")
        out[name] = r
        (sc / "model.json").write_text(json.dumps(out, default=str))
    pj = sc / "pilot_counts.json"
    if pj.exists():
        pc_ = json.loads(pj.read_text())
        s_per_get = pc_["seconds_fetch"] / max(pc_["gets"], 1); mbps = pc_["bytes"] / max(pc_["seconds_fetch"], 1e-9) / 1e6
        r = out["standin_49000"]
        P(f"  time at the pilot's measured pace ({s_per_get:.3f} s of wall time per GET at {a.connections} connections, {mbps:.1f} MB/s): "
          f"{r['total_gets_gap256'] * s_per_get / 3600:.1f} h by GETs, {r['total_bytes_gap256'] / 1e6 / mbps / 3600:.1f} h by bytes (+ footers and page indexes, cached now)")
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("what", choices=("pilot", "model"))
    ap.add_argument("--scratch", required=True, help="a scratch folder outside the repository")
    ap.add_argument("--n-pairs", type=int, default=100)
    ap.add_argument("--footer-cache", default=str(WC.DEFAULT_FOOTER_CACHE))
    ap.add_argument("--cap-gb", type=float, default=2.0)
    ap.add_argument("--connections", type=int, default=8)
    ap.add_argument("--gap-kb", type=int, default=256)
    ap.add_argument("--keep", action="store_true")
    a = ap.parse_args()
    assert a.n_pairs <= 100, "the pilot is at most 100 pairs"
    assert not str(Path(a.scratch).resolve()).startswith(str(REPO)), "the scratch folder must be outside the repository"
    if a.what == "pilot":
        pilot(a)
    else:
        model(a)
    with open(OUT, "a") as f:
        f.write("\n".join(LOG) + "\n")


if __name__ == "__main__":
    main()
