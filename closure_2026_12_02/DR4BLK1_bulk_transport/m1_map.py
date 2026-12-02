#!/usr/bin/env python3
"""DR4BLK1 M1: listings, footers, partition map (check B2) and column audit (check B4).

  python3 -B m1_map.py OUTDIR

For each of the three products: fetch `_data_file_sizes.txt` and `_MD5SUM.txt` (sha256 recorded), then the footer of
every data file (cached), and build per-file and per-row-group identifier ranges from the footers' own statistics.
B4: every column M1 reads exists in every file's schema under the archive's name with the datatype `vosi_tables.xml`
gives for it; otherwise the lane stops. Writes OUTDIR/m1_map_<product>.json and OUTDIR/m1_map.out.
Transport only. kappa = 1/2 FITTED; footings never pooled; not theory closed.
"""
import sys
sys.dont_write_bytecode = True
import json, time, hashlib, xml.etree.ElementTree as ET
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import pyarrow as pa

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
sys.path.insert(0, str(HERE))
import m1_reader as R

VOSI = REPO / "dr4_push_2026_11_05" / "DP3_release_day" / "release_2026_12_02" / "datamodel" / "vosi_tables.xml"
PM5 = ["pmra", "pmdec", "pmra_error", "pmdec_error", "pmra_pmdec_corr"]
# the columns SPM1's three queries select (spm1_fetch_pm.py SPECS["dr4"], astro(): id + PM5 + ra, dec [, gmag])
READ = {"Cross_match/Dr3Neighbourhood": ["dr3_source_id", "source_id", "angular_distance", "magnitude_difference"],
        "GaiaSource": ["source_id"] + PM5 + ["ra", "dec", "phot_g_mean_mag"],
        "All-source/AllSourceAstrometry": ["source_id"] + PM5 + ["ra", "dec"]}
VO2ARROW = {"long": pa.int64(), "int": pa.int32(), "short": pa.int16(), "double": pa.float64(), "float": pa.float32(),
            "boolean": pa.bool_()}


def vosi_types():
    out = {}
    for el in ET.parse(VOSI).iter():
        if el.tag.split("}")[-1] != "table": continue
        tname = [c for c in el if c.tag.split("}")[-1] == "name"][0].text
        for col in el:
            if col.tag.split("}")[-1] != "column": continue
            d = {c.tag.split("}")[-1]: c.text for c in col}
            out[(tname, d["name"])] = d.get("dataType")
    return out


def main(outdir):
    out = Path(outdir); out.mkdir(parents=True, exist_ok=True)
    L = []
    def P(s=""): print(s, flush=True); L.append(str(s))
    t0 = time.time()
    net = R.Net(cap_bytes=70e9, log=P); F = R.Footers(net, out / "cache")
    vt = vosi_types()
    P(f"DR4BLK1 M1 partition map and column audit; vosi_tables.xml sha256 {hashlib.sha256(VOSI.read_bytes()).hexdigest()[:16]}")
    allok = True
    for product, (table, key) in R.PRODUCTS.items():
        ld = out / "listing" / product.replace("/", "__"); ld.mkdir(parents=True, exist_ok=True)
        lst = {}
        for name in ("_data_file_sizes.txt", "_MD5SUM.txt"):
            p = ld / name
            if not p.exists(): p.write_bytes(net.get(R.ROOT + product + "/" + name))
            lst[name] = hashlib.sha256(p.read_bytes()).hexdigest()
        sizes = R.parse_sizes((ld / "_data_file_sizes.txt").read_bytes())
        md5 = R.parse_md5((ld / "_MD5SUM.txt").read_bytes())
        data = sorted(k for k in sizes if k.endswith(".parquet"))
        P(f"{product} ({table}): {len(data)} data files, {sum(sizes[k] for k in data) / 1e9:.2f} GB listed; "
          f"MD5 lines for data files {sum(1 for k in data if k in md5)}; listing sha256 sizes {lst['_data_file_sizes.txt'][:16]} md5 {lst['_MD5SUM.txt'][:16]}")
        # B4 against the archive's table list
        exp = {c: vt.get((table, c)) for c in READ[product]}
        if any(v is None for v in exp.values()):
            P(f"  B4 STOP: column(s) not in vosi_tables.xml for {table}: {[c for c, v in exp.items() if v is None]}"); allok = False

        def one(rel):
            md, fsha, flen = F.get(product, rel, sizes[rel])
            sch = md.schema.to_arrow_schema()
            bad = [c for c in READ[product] if c not in sch.names or sch.field(c).type != VO2ARROW.get(exp[c])]
            rec = dict(file=rel, size=sizes[rel], md5=md5.get(rel), footer_sha256=fsha, footer_bytes=flen, num_rows=md.num_rows,
                       row_groups=md.num_row_groups, b4_bad=bad,
                       rg_source_id=R.stats_of(md, "source_id"))
            if key != "source_id": rec["rg_" + key] = R.stats_of(md, key)
            nulls = {}
            names = [md.schema.column(i).path for i in range(md.num_columns)]
            for c in READ[product]:
                j = names.index(c) if c in names else None
                if j is None: continue
                nc = [md.row_group(g).column(j).statistics.null_count if md.row_group(g).column(j).statistics is not None else None
                      for g in range(md.num_row_groups)]
                nulls[c] = None if any(x is None for x in nc) else int(sum(nc))
            rec["null_counts"] = nulls
            return rec
        with ThreadPoolExecutor(R.MAX_CONN) as ex:
            recs = list(ex.map(one, data))
        b4bad = [r for r in recs if r["b4_bad"]]
        P(f"  footers: {len(recs)} read; {sum(r['footer_bytes'] for r in recs) / 1e6:.1f} MB; rows {sum(r['num_rows'] for r in recs):,}; "
          f"row groups {sum(r['row_groups'] for r in recs):,}")
        P(f"  B4 columns {READ[product]} with archive types {[exp[c] for c in READ[product]]}: "
          f"{'PASS in every file' if not b4bad else 'FAIL in ' + str(len(b4bad)) + ' files, e.g. ' + str(b4bad[0]['file']) + ' ' + str(b4bad[0]['b4_bad'])}")
        if b4bad: allok = False
        # B2 structure: statistics present? files disjoint and ordered in source_id? key ranges overlapping?
        for col in ["source_id"] + ([key] if key != "source_id" else []):
            st = [(r["file"], g, n, lo, hi) for r in recs for g, (n, lo, hi) in enumerate(r["rg_" + col])]
            missing = sum(1 for x in st if x[3] is None)
            iv = sorted((lo, hi, f) for f, g, n, lo, hi in st if lo is not None)
            ov = sum(1 for a, b in zip(iv, iv[1:]) if b[0] <= a[1])
            P(f"  B2 {col}: row groups {len(st)}, without min/max {missing}; row-group ranges overlapping the next (sorted by min) {ov}")
        json.dump(dict(product=product, table=table, key=key, listing_sha256=lst, columns_read=READ[product],
                       vosi_types=exp, files=recs), open(out / f"m1_map_{product.replace('/', '__')}.json", "w"))
    P(f"bytes transferred by this step {net.bytes:,} in {net.ngets} GETs; {time.time() - t0:.0f} s; peak RSS {R.rss_mb():.0f} MB")
    P(f"B4: {'PASS' if allok else 'FAIL (lane stops)'}")
    open(out / "m1_map.out", "w").write("\n".join(L) + "\n")
    return 0 if allok else 2


if __name__ == "__main__":
    sys.exit(main(sys.argv[1]))
