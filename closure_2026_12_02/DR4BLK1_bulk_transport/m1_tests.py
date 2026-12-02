#!/usr/bin/env python3
"""DR4BLK1 check B1 (offline, no network): the M1 reader and query layer on Parquet files written here.

  python3 -B m1_tests.py WORKDIR            (twin T1:  M1_MUTATE=1 python3 -B m1_tests.py WORKDIR  -> must FAIL)

Checks: 19-digit identifiers survive as integers; float32 and float64 keep stored type and value; NULL comes back as NULL
(arrow null, astropy masked, None in SPM1's own row dictionaries; never 0 or a fill value); rows from row-group selection
equal the rows of a full scan (sorted file, shuffled file, file without statistics); SPM1's unmodified code run end to
end on a toy catalogue through the bulk query layer gives the expected file. Sockets are disabled before anything runs.
Every number here is a code-path number, not a DR4 number. kappa = 1/2 FITTED; footings never pooled.
"""
import sys, os
sys.dont_write_bytecode = True
import socket
def _no_net(*a, **k): raise RuntimeError("network disabled in m1_tests")
class _NoNetSocket(socket.socket):
    def connect(self, *a, **k): _no_net()
    def connect_ex(self, *a, **k): _no_net()
socket.socket = _NoNetSocket; socket.create_connection = _no_net
import importlib.util, csv, json, math, struct
from pathlib import Path
import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
sys.path.insert(0, str(HERE))
import m1_reader as R
import m1_query as Q

W = Path(sys.argv[1]).resolve(); W.mkdir(parents=True, exist_ok=True)
rng = np.random.default_rng(20261202)
OK = []
def check(name, cond, detail=""):
    OK.append(bool(cond)); print(f"[{'PASS' if cond else 'FAIL'}] {name}" + (f"  ({detail})" if detail else ""), flush=True)

print(f"M1_MUTATE={R.MUTATE}")


class LocalNet:
    """Stands in for R.Net: serves byte ranges of local files named by fake URLs under the repository root URL."""
    def __init__(self): self.files, self.bytes = {}, 0
    def add(self, path):
        url = R.ROOT + "TEST/" + Path(path).name; self.files[url] = Path(path); return url
    def range(self, url, a, b, size):
        assert url.startswith(R.ROOT) and 0 <= a < b <= size
        with open(self.files[url], "rb") as fh: fh.seek(a); d = fh.read(b - a)
        assert len(d) == b - a; self.bytes += len(d); return d


def footer_bytes(path):
    d = Path(path).read_bytes(); n = struct.unpack("<I", d[-8:-4])[0]; return d[-(n + 8):]


net = LocalNet()
N = 50000
base = np.int64(6_917_528_000_000_000_000)
ids = np.sort(base + rng.choice(10**15, N, replace=False).astype(np.int64))
f32 = rng.normal(0, 1, N).astype(np.float32); f64 = rng.normal(0, 1, N)
null32 = rng.random(N) < 0.05; null64 = rng.random(N) < 0.05
check("ids are 19-digit and float64 would change some", all(len(str(int(i))) == 19 for i in ids[:5]) and
      sum(int(float(i)) != int(i) for i in ids) > N // 2)
tab = pa.table({"source_id": pa.array(ids, pa.int64()), "pmra": pa.array(f64, pa.float64(), mask=null64),
                "pmra_error": pa.array(f32, pa.float32(), mask=null32), "flag": pa.array(rng.random(N) < 0.5)})
files = {}
files["sorted"] = W / "t_sorted.parquet"; pq.write_table(tab, files["sorted"], row_group_size=4000, compression="zstd")
perm = rng.permutation(N)
files["shuffled"] = W / "t_shuffled.parquet"; pq.write_table(tab.take(perm), files["shuffled"], row_group_size=7000, compression="zstd")
files["nostats"] = W / "t_nostats.parquet"; pq.write_table(tab, files["nostats"], row_group_size=5000, write_statistics=False)

want = np.sort(np.concatenate([rng.choice(ids, 700, replace=False), ids[-3:], ids[:2],
                               base + np.arange(5, dtype=np.int64) * 7]))   # last ones mostly absent
truth = {int(i): k for k, i in enumerate(ids)}
for name, p in files.items():
    url = net.add(p); size = p.stat().st_size; fb = footer_bytes(p); md = R.metadata_from_footer(fb)
    st = R.stats_of(md, "source_id")
    rgs = R.select_row_groups(st, want)
    sel, ranges = R.read_selected(net, url, size, md, fb, rgs, ["source_id", "pmra", "pmra_error"], "source_id", want)
    full, allids, _ = R.full_scan(net, url, size, md, fb, "source_id", want)
    a = sorted(zip(sel["source_id"].to_pylist(), sel["__rg"].to_pylist(), sel["__row"].to_pylist())) if sel is not None else []
    b = sorted(zip(full["source_id"].to_pylist(), full["__rg"].to_pylist(), full["__row"].to_pylist()))
    check(f"{name}: row-group selection equals full scan", a == b and len(b) == len(set(want) & set(truth)),
          f"{len(a)} vs {len(b)} rows; {len(rgs)} of {md.num_row_groups} row groups selected; stats present {st[0][1] is not None}")
    two, _, hit = R.read_two_stage(net, url, size, md, fb, rgs, ["source_id", "pmra", "pmra_error"], "source_id", want)
    same = (sel is None and two is None) or (sel is not None and two is not None and
            sorted(zip(*[sel[c].to_pylist() for c in ("source_id", "pmra", "pmra_error", "__rg", "__row")])) ==
            sorted(zip(*[two[c].to_pylist() for c in ("source_id", "pmra", "pmra_error", "__rg", "__row")])))
    check(f"{name}: two-stage read (identifier column, then the rest at the found rows) equals the one-stage read", same,
          f"row groups with a wanted row {len(hit)}")
    if name == "shuffled" and sel is not None:
        got = {r: (x, y) for r, x, y in zip(sel["source_id"].to_pylist(), sel["pmra"].to_pylist(), sel["pmra_error"].to_pylist())}
        ex32 = all((got[r][1] is None) == bool(null32[truth[r]]) and (got[r][1] is None or np.float32(got[r][1]) == f32[truth[r]]) for r in got)
        ex64 = all((got[r][0] is None) == bool(null64[truth[r]]) and (got[r][0] is None or got[r][0] == f64[truth[r]]) for r in got)
        check("19-digit ids exact after the read", all(int(r) in truth for r in got) and sel.schema.field("source_id").type == pa.int64())
        check("float32 keeps type and value; NULL stays NULL", sel.schema.field("pmra_error").type == pa.float32() and ex32)
        check("float64 keeps type and value; NULL stays NULL", sel.schema.field("pmra").type == pa.float64() and ex64)
        at = Q.to_astropy(sel, ["source_id", "pmra", "pmra_error"])
        check("astropy view: int64 / float64 / float32, NULL masked",
              str(at["source_id"].dtype) == "int64" and str(at["pmra"].dtype) == "float64" and str(at["pmra_error"].dtype) == "float32"
              and int(np.sum(at["pmra_error"].mask)) == sel["pmra_error"].null_count and int(np.sum(at["pmra"].mask)) == sel["pmra"].null_count)

# ---- query layer + SPM1's unmodified code, end to end on a toy catalogue
spm1_path = REPO / "closure_2026_12_01" / "SPM1_sb1_dr4_pm_fetch" / "spm1_fetch_pm.py"
h0 = R.sha256(spm1_path.read_bytes())
from astropy.table import Table
from astropy.io import fits
n = 400
cid = np.sort(np.int64(4_295_806_720_000_000_000) + rng.choice(10**15, n, replace=False).astype(np.int64))
pm3 = rng.normal(0, 5, (n, 2)).astype(np.float32)
cat = Table(dict(GAIAEDR3_SOURCE_ID_x=cid, GAIAEDR3_PMRA=pm3[:, 0], GAIAEDR3_PMDEC=pm3[:, 1], RA=rng.uniform(0, 360, n),
                 DEC=rng.uniform(-60, 60, n), GAIAEDR3_PHOT_G_MEAN_MAG=np.full(n, 14.0, np.float32), RGC=rng.uniform(5, 25, n)))
catf = W / "toy_catalogue.fits"; fits.BinTableHDU(cat).writeto(catf, overwrite=True)
# cases: 0-9 no row; 10-19 gaia_source pm NULL -> all-source; 20-24 NULL both; 25-29 two candidates (nearer wins); rest plain
xs, xd, xa, xm_ = [], [], [], []
gs = {}; al = {}
for i, s in enumerate(cid):
    s = int(s)
    if i < 10: continue
    if 25 <= i < 30:
        xs += [s + 1, s]; xd += [s, s]; xa += [2.0, 1.0]; xm_ += [0.1, None]
    else:
        xs.append(s); xd.append(s); xa.append(1.0); xm_.append(0.05)
    pr = [float(pm3[i, 0]) + 0.01, float(pm3[i, 1]) - 0.01, 0.03, 0.04, 0.1]
    if 10 <= i < 20: gs[s] = [None, None, 0.03, 0.04, None]; al[s] = pr
    elif 20 <= i < 25: gs[s] = [None] * 5; al[s] = [None] * 5
    else: gs[s] = pr
    if 25 <= i < 30: gs[s + 1] = [99.0, 99.0, 0.03, 0.04, 0.1]
xt = pa.table({"source_id": pa.array(xs, pa.int64()), "dr3_source_id": pa.array(xd, pa.int64()),
               "angular_distance": pa.array(xa, pa.float32()), "magnitude_difference": pa.array(xm_, pa.float32())})
def astro_tab(d, gmag=True):
    k = sorted(d)
    cols = {"source_id": pa.array(k, pa.int64()), "ra": pa.array([1.0] * len(k)), "dec": pa.array([2.0] * len(k))}
    for j, (c, t) in enumerate((("pmra", pa.float64()), ("pmdec", pa.float64()), ("pmra_error", pa.float32()),
                                ("pmdec_error", pa.float32()), ("pmra_pmdec_corr", pa.float32()))):
        cols[c] = pa.array([d[x][j] for x in k], t)
    if gmag: cols["phot_g_mean_mag"] = pa.array([14.0] * len(k), pa.float32())
    return pa.table(cols)
arch = Q.BulkArchive({"gaiadr4.dr3_neighbourhood": (xt, "dr3_source_id"), "gaiadr4.gaia_source": (astro_tab(gs), "source_id"),
                      "gaiadr4.all_source_astrometry": (astro_tab(al, False), "source_id")})
Q.install(arch)
spec = importlib.util.spec_from_file_location("spm1_m1test", spm1_path)
spm1 = importlib.util.module_from_spec(spec); spec.loader.exec_module(spm1)
out = W / "spm1_out"
import contextlib
with contextlib.redirect_stdout(open(W / "spm1_toy_stdout.txt", "w")):
    rc = spm1.main(["--catalog", str(catf), "--release", "dr4", "--out-dir", str(out), "--owner-go-recorded", "offline toy test"])
rows = {int(r["source_id"]): r for r in csv.DictReader(open(out / "sb1_pm_dr4.csv"))}
rep = json.load(open(out / "spm1_dr4_report.json"))
c = rep["counts"]
exp_written = n - 10 - 5
check("SPM1 ran unmodified on the bulk layer (exit 0, K4 PASS)", rc == 0 and rep["K4_pass"], f"exit {rc}, queries {arch.nq}")
check("toy counts: no row 10, NULL-both 5 dropped, 10 from all-source, 5 with two candidates",
      c["written"] == exp_written and c["no_counterpart"] == 10 and c["dropped"].get("pm_null") == 5
      and c["from_all_source"] == 10 and c["several"] == 5, json.dumps(c))
okv = all(int(rows[int(s)]["dr4_source_id"]) == int(s) and float(rows[int(s)]["pmra"]) == float(pm3[i, 0]) + 0.01
          for i, s in enumerate(cid) if i >= 25)
check("toy values and identifiers exact in SPM1's file (nearer candidate chosen)", okv)
cached = [json.load(open(p)) for p in sorted((out / "cache").glob("*.json"))]
nulls_none = any(r.get("pmra") is None for b in cached for r in b) and not any(r.get("pmra") == 0.0 for b in cached for r in b)
check("SPM1's cached row dictionaries hold None for NULL (never 0)", nulls_none)
check("SPM1 script unchanged by the run (sha256)", R.sha256(spm1_path.read_bytes()) == h0, h0[:16])
try:
    R.Net(log=lambda s: None).range("https://example.org/x", 0, 1, 2); refused = False
except ValueError: refused = True
check("reader refuses any URL outside the bulk repository", refused)
print(f"B1: {sum(OK)} of {len(OK)} checks pass -> {'PASS' if all(OK) else 'FAIL'}")
sys.exit(0 if all(OK) else 1)
