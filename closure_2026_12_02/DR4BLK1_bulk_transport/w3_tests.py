#!/usr/bin/env python3
"""DR4BLK1 W3 offline tests (C1 of ADDENDUM_W3_2026-12-02.md, with twins T1 and T3). NO NETWORK: every name resolution is
refused and astroquery is stubbed. Test files are written here; DR3 stage-A sources (real ids) are planted in a mock sky so
the fetcher's completeness check is exercised; DR3 numbers are code-path numbers, never results.

R1  19-digit identifiers survive as int64; float32 / float64 keep type and value; a NULL comes back as NULL (valid False in
    the reader, masked -> NaN after the archive form), never 0 or a fill value.
R2  rows obtained through row-group + page selection equal a full scan (pyarrow's own reader), for data pages v1 and v2,
    ZSTD and SNAPPY, on many random range sets.
J1  LEFT OUTER JOIN: an astrometry row with no photometry row and a row whose photometry G is NULL both come back with a
    NULL G; no astrometry row is dropped or duplicated; a photometry row with a NULL source_id matches nothing.
J2  a duplicated photometry row multiplies the join (SQL semantics) and the fetcher's join-multiplicity gate stops the run.
E1  end to end on a mock repository: the W3 neighbours file (single mode = the fetcher's own run_fetch with fetch_units
    replaced) equals, row for row and value for value, the file the fetcher writes from a MOCK ARCHIVE answering its own
    SQL text over the same tables (including NULL G rows, rows without a photometry row, NULL parallaxes).
E2  the chunked mode gives the same rows and values, the same manifest counts, and its streamed FITS is byte-identical
    to the fetcher's write_fits on the concatenated chunks.
E3  a planted local-extract source removed from the mock table: the fetcher's count `lost` is 1 in every path and W3
    lists exactly that (pair_id, comp, source_id).
E4  the fetcher modules are unchanged (sha256 equal to the committed blobs and the release script's registered hashes,
    before and after), and the neighbour row order does not change cut13_allsource.assemble's catalogue.
Twins: W3_MUTATE=1 (drop the last selected row group) -> R2 and E1 must FAIL; W3_MUTATE=3 (inner join) -> J1 and E1 must FAIL.
Run: python3 -B closure_2026_12_02/DR4BLK1_bulk_transport/w3_tests.py    (writes w3_tests.out or w3_tests_MUTATEn.out)"""
import sys
sys.dont_write_bytecode = True
import hashlib, io, json, os, re, shutil, socket, tempfile, time
from pathlib import Path
import numpy as np

MUT = os.environ.get("W3_MUTATE", "").strip()


def _blocked(*a, **k):
    raise RuntimeError("network access attempted in an offline test (blocked)")


HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import w3_cones as WC
WC.guard_network(allow="(no host)")
socket.socket.connect = socket.socket.connect_ex = socket.create_connection = _blocked
import w3_reader as RD
import pyarrow as pa
import pyarrow.parquet as pq
from astropy.table import Table

LOG, CHK = [], {}
REPO = WC.REPO
STAGE_A = REPO / "real_research" / "data" / "widebinaries" / "dr3_extract" / "stage_A.npz"
PAIRS = REPO / "real_research" / "data" / "widebinaries" / "dr3_extract" / "dr4_ready_1" / "q1_delta_pairs.csv"
NP = 60
OUT = HERE / (f"w3_tests_MUTATE{MUT}.out" if MUT else "w3_tests.out")


def P(s=""):
    print(s, flush=True); LOG.append(str(s))


def C(name, ok, detail=""):
    CHK[name.split()[0]] = bool(ok)
    P(f"  [{'PASS' if ok else 'FAIL'}] {name}" + (f"\n         {detail}" if detail else ""))


def write_pq(path, cols, version="1.0", codec="zstd", rg_rows=None, page_bytes=2048):
    t = pa.table(cols)
    pq.write_table(t, path, row_group_size=rg_rows or len(t), data_page_size=page_bytes, write_page_index=True, use_dictionary=False, compression=codec,
                   data_page_version=version, write_statistics=True)


def full_scan(path):
    return pq.read_table(path)


# ================================================================================================ R1, R2: reader
P("DR4BLK1 W3 OFFLINE TESTS (no network; DR3 code-path numbers, never results)" + (f"   *** W3_MUTATE={MUT}: " + {"1": "twin T1, drop the last selected row group (R2, E1 must FAIL)", "3": "twin T3, inner join (J1, E1 must FAIL)"}.get(MUT, "?") + " ***" if MUT else ""))
h_before = WC.module_hashes()
TD = Path(tempfile.mkdtemp(prefix="w3t_"))
rng = np.random.default_rng(42)
n = 30000
sid = np.sort(rng.integers(5 * 10 ** 18, 6_900_000_000_000_000_000, n, dtype=np.int64))           # 19-digit identifiers
plx = rng.normal(2, 1, n); plx_null = rng.random(n) < 0.3
f32 = rng.normal(0, 1, n).astype(np.float32); f32[:3] = [np.float32(1e-38), np.float32(3.4e38), np.float32(-0.0)]
cols = {"source_id": pa.array(sid, pa.int64()),
        "ra": pa.array(rng.uniform(0, 360, n), pa.float64()),
        "parallax": pa.array(np.where(plx_null, 0.0, plx), pa.float64(), mask=plx_null),
        "parallax_error": pa.array(f32, pa.float32(), mask=plx_null)}
fpaths = {}
for ver, codec in (("1.0", "zstd"), ("2.0", "zstd"), ("1.0", "snappy")):
    p = TD / f"r_{ver}_{codec}.parquet"; write_pq(p, cols, ver, codec, rg_rows=7000); fpaths[(ver, codec)] = p
led = RD.Ledger(); ltr = RD.LocalTransport(TD, led)
foot = {k: RD.Footer(p.name, p.stat().st_size, p.read_bytes()[-(int.from_bytes(p.read_bytes()[-8:-4], "little") + 8):], keep_raw=True) for k, p in fpaths.items()}
r1, r2, r2_detail = True, True, []
for k, p in fpaths.items():
    T = full_scan(p); fsid = T["source_id"].to_numpy(); f = foot[k]
    pages_total = 0
    for trial in range(25):
        picks = rng.choice(n, 6, replace=False)
        rr = sorted((int(fsid[i]) - int(rng.integers(0, 10 ** 15)), int(fsid[i]) + int(rng.integers(1, 10 ** 16))) for i in picks)
        m = []
        for lo, hi in rr:
            if m and lo <= m[-1][1]:
                m[-1][1] = max(m[-1][1], hi)
            else:
                m.append([lo, hi])
        R = RD.Ranges([tuple(x) for x in m])
        got, rec = RD.read_file_rows(ltr, f, R, ["ra", "parallax", "parallax_error"], TD / "pi")
        msk = R.contains(fsid)
        same = np.array_equal(got["source_id"], fsid[msk])
        r2 &= bool(same)
        if trial == 0:
            pages_total = sum(g["pages_total"] for g in rec["row_groups"])
        if same:
            for c in ("ra", "parallax", "parallax_error"):
                fv = T[c].to_numpy(zero_copy_only=False)[msk]; fn = T[c].is_null().to_numpy(zero_copy_only=False)[msk]
                r1 &= bool(np.array_equal(got[c + "__valid"], ~fn) and np.array_equal(got[c][~fn].view(np.uint8), fv[~fn].view(np.uint8)) and got[c].dtype == fv.dtype)
            r1 &= got["source_id"].dtype == np.int64 and bool(np.array_equal(got["source_id"], fsid[msk]))
    r2_detail.append(f"pages v{k[0]} {k[1]}: {pages_total} id pages in {len(f.rgs)} row groups")
C("R1 19-digit ids exact as int64; float64 / float32 bit-identical (incl. 1e-38, 3.4e38, -0.0); NULL -> valid False, never a value", r1)
C("R2 row-group + page selection = full scan on 75 random range sets (data pages v1 and v2, ZSTD and SNAPPY)", r2, "; ".join(r2_detail))
# NULL through the archive form: masked -> NaN, never 0
F, Q1, W1 = WC.load_fetcher()
joined = {"source_id": sid[:5], "source_id__valid": np.ones(5, bool)}
for c, dt in (("ra", np.float64), ("dec", np.float64), ("parallax", np.float64), ("parallax_error", np.float32), ("pmra", np.float64), ("pmdec", np.float64), ("pmra_error", np.float32), ("pmdec_error", np.float32)):
    joined[c] = np.arange(5).astype(dt); joined[c + "__valid"] = np.array([True, False, True, True, True])
g = np.array([10, 0, 0, 12, 13], np.float32); gok = np.array([True, True, False, True, False])
arrs, _ = WC.archive_form(F, joined, g, gok, {c: c for c in F.OUT_COLS if c != "phot_g_mean_mag"}, {"phot_g_mean_mag": "phot_g_mean_mag"}, TD / "af.fits")
ok = (np.isnan(arrs["parallax"][1]) and np.isnan(arrs["parallax_error"][1]) and arrs["parallax"][0] == 0.0 and np.isnan(arrs["phot_g_mean_mag"][[2, 4]]).all()
      and arrs["phot_g_mean_mag"][1] == 0.0 and arrs["source_id"].dtype.kind == "i" and np.array_equal(arrs["source_id"], sid[:5])
      and arrs["parallax_error"].dtype.itemsize == 4 and arrs["ra"].dtype.itemsize == 8 and arrs["phot_g_mean_mag"].dtype.itemsize == 4)
C("R1b archive form (FITS written and read back through the fetcher's table_arrays): NULL -> NaN, a real 0.0 stays 0.0, int64 ids exact, float32 / float64 widths kept", ok)

# ================================================================================================ J1, J2: the join
ast = {"source_id": np.array([10, 11, 12, 13, 14], np.int64), "source_id__valid": np.ones(5, bool), "x": np.arange(5.0), "x__valid": np.ones(5, bool)}
ps = np.array([10, 12, 13, 99], np.int64); pg = np.array([15.0, 16.0, 0.0, 17.0], np.float32); pok = np.array([True, True, False, True])
out, gg, gok, js = WC.left_outer_join(ast, ps, pg, pok, mutate_inner=(MUT == "3"))
okj = (np.array_equal(out["source_id"], ast["source_id"]) and np.array_equal(gok, [True, False, True, False, False]) and gg[0] == 15.0 and gg[2] == 16.0
       and js["no_phot_row"] == 2 and js["null_g"] == 1 and js["rows_out"] == 5)
C("J1 LEFT OUTER JOIN: rows 11 and 14 (no photometry row) and 13 (photometry G NULL) keep a NULL G; 5 astrometry rows in, 5 out, none dropped or duplicated", okj,
  f"out ids {out['source_id'].tolist()}, G valid {gok.tolist()}")
ps2 = np.array([10, 10, 12], np.int64); pg2 = np.array([15.0, 15.5, 16.0], np.float32); pok2 = np.ones(3, bool)
out2, gg2, gok2, js2 = WC.left_outer_join(ast, ps2, pg2, pok2)
C("J2a a duplicated photometry row multiplies the join (SQL semantics: 6 rows from 5, source 10 twice)", js2["rows_out"] == 6 and (out2["source_id"] == 10).sum() == 2)

# ================================================================================================ the mock sky, repository and archive
import healpy as hp
from scipy.spatial import cKDTree
spec_all = F.load_spec("dr4_all_source")[0]
plan0 = F.plan_pairs(STAGE_A, PAIRS, spec_all, NP)
A = plan0["A"]


def disc_points(v, rad_deg, m):
    th = np.sqrt(rng.random(m)) * np.radians(rad_deg); ph = rng.random(m) * 2 * np.pi
    e1 = np.cross(v, [0, 0, 1.0]); e1 /= np.linalg.norm(e1); e2 = np.cross(v, e1)
    pts = v[None, :] * np.cos(th)[:, None] + np.sin(th)[:, None] * (np.cos(ph)[:, None] * e1 + np.sin(ph)[:, None] * e2)
    return np.degrees(np.arctan2(pts[:, 1], pts[:, 0])) % 360, np.degrees(np.arcsin(np.clip(pts[:, 2], -1, 1)))


def build_sky(plan):
    cols = {k: [] for k in ("source_id", "ra", "dec", "parallax", "parallax_error", "pmra", "pmdec", "pmra_error", "pmdec_error")}
    for k in range(len(plan["R"])):
        for v in (plan["va"][k], plan["vb"][k]):
            rad = (plan["R"][k] + 45.0) / 3600.0
            m = rng.poisson(6.0e3 * np.pi * rad ** 2)
            if m == 0:
                continue
            ra, dec = disc_points(v, rad, m)
            pix = hp.ang2pix(2 ** 12, ra, dec, nest=True, lonlat=True).astype(np.int64)
            cols["source_id"].append(pix * 2 ** 35 + rng.integers(0, 2 ** 35, m)); cols["ra"].append(ra); cols["dec"].append(dec)
            cols["parallax"].append(rng.uniform(0.1, 6, m)); cols["parallax_error"].append(rng.uniform(0.02, 0.5, m).astype(np.float32))
            cols["pmra"].append(rng.normal(0, 8, m)); cols["pmdec"].append(rng.normal(0, 8, m))
            cols["pmra_error"].append(rng.uniform(0.02, 0.5, m).astype(np.float32)); cols["pmdec_error"].append(rng.uniform(0.02, 0.5, m).astype(np.float32))
    tree_A = cKDTree(Q1.vec(np.asarray(A["ra"], float), np.asarray(A["dec"], float)))
    real = set()
    for k in range(len(plan["R"])):
        for v in (plan["va"][k], plan["vb"][k]):
            real.update(tree_A.query_ball_point(v, r=2 * np.sin(np.radians((plan["R"][k] + 45.0) / 3600) / 2)))
    real = np.array(sorted(real), int)
    for c in ("source_id", "ra", "dec", "parallax"):
        cols[c].append(np.asarray(A[c])[real])
    for c in ("parallax_error", "pmra_error", "pmdec_error"):
        cols[c].append(rng.uniform(0.02, 0.5, len(real)).astype(np.float32))
    for c in ("pmra", "pmdec"):
        cols[c].append(rng.normal(0, 8, len(real)))
    ast = {k: np.concatenate(v) for k, v in cols.items()}
    o = np.argsort(ast["source_id"], kind="stable"); ast = {k: v[o] for k, v in ast.items()}
    _, uq = np.unique(ast["source_id"], return_index=True); ast = {k: v[np.sort(uq)] for k, v in ast.items()}
    nn = len(ast["source_id"])
    null5 = rng.random(nn) < 0.2                                                  # 2-parameter rows: NULL parallax and proper motions
    has_phot = rng.random(nn) > 0.15                                             # 15 % without a photometry row
    g = rng.uniform(8, 21, nn).astype(np.float32); gnull = rng.random(nn) < 0.08   # 8 % with a NULL G in their photometry row
    return ast, null5, has_phot, g, gnull, set(np.asarray(A["source_id"])[real].tolist())


def write_repo(root, ast, null5, has_phot, g, gnull, n_files=5):
    """the mock bulk repository: both products split into files (2 row groups each) by source_id, listing files."""
    root = Path(root)
    nn = len(ast["source_id"])
    cuts = np.linspace(0, nn, n_files + 1).astype(int)
    for product, folder in RD.PRODUCTS.items():
        lines, md5 = [], []
        if product == "astrometry":
            idx_all = np.arange(nn)
        else:
            idx_all = np.flatnonzero(has_phot)
        for fi in range(n_files):
            sel = idx_all[(idx_all >= cuts[fi]) & (idx_all < cuts[fi + 1])]
            if product == "astrometry":
                cols = {"solution_id": pa.array(np.zeros(len(sel), np.int64)), "source_id": pa.array(ast["source_id"][sel], pa.int64())}
                for c in ("ra", "dec", "parallax", "parallax_error", "pmra", "pmdec", "pmra_error", "pmdec_error"):
                    v = ast[c][sel]
                    msk = null5[sel] if c not in ("ra", "dec") else None
                    cols[c] = pa.array(np.where(msk, 0, v).astype(v.dtype) if msk is not None else v, pa.float32() if v.dtype == np.float32 else pa.float64(), mask=msk)
                ver = "1.0"
            else:
                cols = {"solution_id": pa.array(np.zeros(len(sel), np.int64)), "source_id": pa.array(ast["source_id"][sel], pa.int64()),
                        "phot_g_mean_mag": pa.array(np.where(gnull[sel], 0, g[sel]).astype(np.float32), pa.float32(), mask=gnull[sel])}
                ver = "2.0"
            rel = f"data/region=00{fi}/sector_001/{folder}_00{fi}_001_001.parquet"
            p = root / folder / rel; p.parent.mkdir(parents=True, exist_ok=True)
            write_pq(p, cols, ver, "zstd", rg_rows=max(1, (len(sel) + 1) // 2), page_bytes=4096)
            lines.append(f"./{rel}\t{p.stat().st_size}"); md5.append(f"{hashlib.md5(p.read_bytes()).hexdigest()}  ./{rel}")
        (root / folder / "_data_file_sizes.txt").write_text("\n".join(lines) + "\n")
        (root / folder / "_MD5SUM.txt").write_text("\n".join(md5) + "\n")


class MiniArchive:
    """answers the fetcher's own SQL text (literal source_id ranges; LEFT OUTER or inner JOIN; TOP n; the silent
    2,000-row cap) over the same tables, with the archive's datatypes and NULLs; an independent evaluator."""

    def __init__(self, ast, null5, has_phot, g, gnull):
        self.ast, self.null5, self.has_phot, self.g, self.gnull = ast, null5, has_phot, g, gnull
        self.calls = 0

    def query(self, q):
        self.calls += 1
        m = re.match(r"^SELECT (?:TOP (\d+) )?(.+?) FROM (\S+) AS a (LEFT OUTER JOIN|JOIN) (\S+) AS p ON p\.source_id = a\.source_id WHERE (.+)$", q, re.S)
        assert m, q[:200]
        top, sel, t1, kind, t2, where = m.groups()
        assert t1 == "gaiadr4.all_source_astrometry" and t2 == "gaiadr4.all_source_photometry"
        rr = [(int(a), int(b)) for a, b in re.findall(r"\(a\.source_id >= (\d+) AND a\.source_id < (\d+)\)", where)]
        assert len(rr) == where.count(" OR ") + 1
        s = self.ast["source_id"]
        mask = np.zeros(len(s), bool)
        for lo, hi in rr:
            mask |= (s >= lo) & (s < hi)
        if kind == "JOIN":
            mask &= self.has_phot
        rows = np.flatnonzero(mask)
        T = Table()
        for item in sel.split(", "):
            al, col = item.split(".")
            if al == "a":
                v = self.ast[col][rows]
                msk = self.null5[rows] if col not in ("source_id", "ra", "dec") else np.zeros(len(rows), bool)
            else:
                v = self.g[rows]; msk = ~self.has_phot[rows] | self.gnull[rows]
            from astropy.table import MaskedColumn
            T[col] = MaskedColumn(v, mask=msk) if msk.any() else v
        k = min(int(top) if top else len(T), len(T), 2000)
        return T[:k]


def run_archive(td, arch, tag="t"):
    def fake_launch(q, path):
        arch.query(q).write(path, format="fits", overwrite=True)
    Q1.launch_query = fake_launch; Q1.TIMEOUT_S = 30; F.PAUSE_S = 0.0
    sl = time.sleep; time.sleep = lambda s: None
    try:
        return F.run_fetch("dr4_all_source", STAGE_A, PAIRS, td, td / "man.json", tag, caps=dict(accepted_bytes=5e8, received_bytes=5e8, max_queries=100000),
                           go_text="test: offline mini archive", max_pairs=NP)
    finally:
        time.sleep = sl


def run_w3(td, repo, mode, chunk=7, tag="t"):
    a = WC.parser().parse_args(["--stage-a", str(STAGE_A), "--pairs-csv", str(PAIRS), "--tag", tag, "--out-dir", str(td), "--manifest", str(td / "w3man.json"),
                                "--max-pairs", str(NP), "--footer-cache", str(td / "fc"), "--mode", mode, "--chunk-pairs", str(chunk), "--cap-gb", "1", "--label", "offline test"])
    return WC.run(a, log=lambda s: None, transport_factory=lambda ledger: RD.LocalTransport(repo, ledger), mutate_inner=(MUT == "3"))


def rows_of(path):
    """{(pair_id, comp, source_id): raw bytes of the other columns} from the FITS data as stored (NaN kept as NaN), the column formats, and a Table."""
    from astropy.io import fits
    with fits.open(path) as h:
        D = h[1].data
        cols = h[1].columns
        dt = {c.name: c.format for c in cols}
        arr = {c.name: np.array(D[c.name]) for c in cols}
    d = {}
    other = [c for c in F.OUT_COLS[1:]]
    for i in range(len(arr["source_id"])):
        key = (int(arr["pair_id"][i]), int(arr["comp"][i]), int(arr["source_id"][i]))
        d[key] = b"".join(arr[c][i:i + 1].tobytes() for c in other)
    T = Table(arr)
    return d, dt, T


ast_, null5, has_phot, g_, gnull, realset = build_sky(plan0)
REPO_T = TD / "repo"; write_repo(REPO_T, ast_, null5, has_phot, g_, gnull)
P(f"mock sky: {len(ast_['source_id']):,d} astrometry rows ({len(realset)} real stage-A sources planted), {int(has_phot.sum()):,d} photometry rows "
  f"({int((has_phot & gnull).sum())} with NULL G), {int(null5.sum())} rows with NULL parallax / proper motions; {NP} pairs; {len(plan0['units'])} planned ranges; 5 files per product, 2 row groups each")
arch = MiniArchive(ast_, null5, has_phot, g_, gnull)
ta = TD / "arc"; ta.mkdir()
man_a = run_archive(ta, arch)
ra_, dta, Ta = rows_of(ta / "q1_t_neighbours.fits")
ts = TD / "single"; ts.mkdir()
try:
    man_s = run_w3(ts, REPO_T, "single")
    rs_, dts, Ts = rows_of(ts / "q1_t_neighbours.fits")
    e1 = (ra_ == rs_) and dta == dts and all(man_a[k] == man_s[k] for k in ("rows_raw_unique", "rows_exact", "rows_without_g_raw", "rows_without_g_exact", "local_extract_sources_missing_from_fetch", "n_pairs", "plan_hash"))
    det = (f"archive path: {man_a['rows_exact']:,d} exact rows from {man_a['rows_raw_unique']:,d} raw ({man_a['rows_without_g_raw']} raw without G), {man_a['queries_total']} mock queries; "
           f"W3 single: {man_s['rows_exact']:,d} from {man_s['rows_raw_unique']:,d} ({man_s['rows_without_g_raw']} without G); missing from W3 {len(set(ra_) - set(rs_))}, extra {len(set(rs_) - set(ra_))}, "
           f"value differences {sum(1 for k in set(ra_) & set(rs_) if ra_[k] != rs_[k])}; dtypes equal {dta == dts}")
except Exception as exc:
    e1, det, man_s = False, f"W3 single raised {type(exc).__name__}: {str(exc)[:200]}", None
C("E1 W3 (single mode: the fetcher's run_fetch with fetch_units replaced) = the fetcher's own archive path, row for row and value for value (bitwise), NULL G and NULL parallax included", e1, det)
if man_s:
    extra = sorted(set(man_s) - set(man_a)); missing = sorted(set(man_a) - set(man_s))
    C("E1b the W3 manifest carries every field of the fetcher's manifest, plus the transport fields", not missing,
      f"missing {missing}; added {extra}")
tc = TD / "chunked"; tc.mkdir()
try:
    _orig_rc = WC.run_chunked
    WC.run_chunked = lambda *x, **k: _orig_rc(*x, **{**k, "keep_intermediate": True})
    man_c = run_w3(tc, REPO_T, "chunked", chunk=7)
    WC.run_chunked = _orig_rc
    rc_, dtc, Tc = rows_of(tc / "q1_t_neighbours.fits")
    parts = sorted((tc / "q1_t_bulkcache" / "chunks").glob("c*.fits"))
    cat = {}
    for p_ in parts:
        tt = Table.read(p_, format="fits")
        for c in tt.colnames:
            cat.setdefault(c, []).append(np.asarray(tt[c]))
    F.write_fits({k: np.concatenate(v) for k, v in cat.items()}, TD / "concat_ref.fits")
    same_bytes = WC.sha(TD / "concat_ref.fits") == WC.sha(tc / "q1_t_neighbours.fits")
    e2 = (rc_ == ra_) and dtc == dta and same_bytes and all(man_a[k] == man_c[k] for k in ("rows_raw_unique", "rows_exact", "rows_without_g_raw", "rows_without_g_exact", "local_extract_sources_missing_from_fetch"))
    det2 = (f"chunked ({len(parts)} chunks of 7 pairs): {man_c['rows_exact']:,d} exact rows from {man_c['rows_raw_unique']:,d} raw; missing {len(set(ra_) - set(rc_))}, extra {len(set(rc_) - set(ra_))}; "
            f"streamed FITS byte-identical to write_fits(concatenated chunks): {same_bytes}; same manifest keys as single: {set(man_c) == set(man_s or {})}")
except Exception as exc:
    e2, det2 = False, f"W3 chunked raised {type(exc).__name__}: {str(exc)[:200]}"
C("E2 chunked mode = the archive path (rows, values, counts), and its streamed FITS = the fetcher's write_fits on the concatenated chunks", e2, det2)

# E5: the C7 spot-check tool on the mock (units and full modes; and a planted difference)
import w3_spotcheck as SC
import types as _types
def sc_args(arch_dir, bulk_dir, full=False, am=None, bm=None):
    return _types.SimpleNamespace(tag="t", archive_dir=str(arch_dir), bulk_dir=str(bulk_dir), stage_a=str(STAGE_A), pairs_csv=str(PAIRS), spec_json=None, min_pairs=10,
                                  full=full, archive_manifest=str(am or arch_dir / "man.json"), bulk_manifest=str(bm or bulk_dir / "w3man.json"), report=None)
w_u = SC.units_mode(sc_args(ta, ts), F, Q1) if man_s else ("(no W3 run)", "")
w_f = SC.full_mode(sc_args(ta, ts, True), F) if man_s else ("(no W3 run)", "")
# E3: a planted local-extract source removed
victim = sorted(realset)[len(realset) // 2]
keep = ast_["source_id"] != victim
ast3 = {k: v[keep] for k, v in ast_.items()}
REPO3 = TD / "repo3"; write_repo(REPO3, ast3, null5[keep], has_phot[keep], g_[keep], gnull[keep])
arch3 = MiniArchive(ast3, null5[keep], has_phot[keep], g_[keep], gnull[keep])
t3a = TD / "arc3"; t3a.mkdir(); m3a = run_archive(t3a, arch3)
res3 = []
for mode in ("single", "chunked"):
    t3 = TD / f"w3_{mode}_3"; t3.mkdir()
    try:
        m3 = run_w3(t3, REPO3, mode)
        res3.append((mode, m3["local_extract_sources_missing_from_fetch"], m3["local_extract_missing_ids"], m3["usable"]))
    except Exception as exc:
        res3.append((mode, f"raised {type(exc).__name__}", None, None))
w_d = SC.units_mode(sc_args(t3a, ts), F, Q1) if man_s else ("(no W3 run)", "")
C("E5 the C7 spot-check tool: archive cache vs W3 raw rows TRANSPORT IDENTICAL, neighbour files TRANSPORT IDENTICAL; an archive table missing one source -> TRANSPORT DIFFERS",
  w_u[0] == "TRANSPORT IDENTICAL" and w_f[0] == "TRANSPORT IDENTICAL" and w_d[0] == "TRANSPORT DIFFERS", f"units: {w_u[0]} ({w_u[1][:220]}); full: {w_f[0]}; planted: {w_d[0]} ({w_d[1][-200:]})")
exp_n = m3a["local_extract_sources_missing_from_fetch"]
e3 = exp_n >= 1 and all(r[1] == exp_n and r[3] is False and len(r[2]) == exp_n and all(x[2] == victim for x in r[2]) for r in res3)
C("E3 a planted local-extract source removed: the fetcher's `lost` equals the archive path's in both modes, usable false, and W3 lists that source's (pair_id, comp, source_id)", e3,
  f"archive path lost {exp_n}; W3 {[(r[0], r[1], r[2]) for r in res3]}")

# J2b: duplicated photometry row -> the fetcher's join-multiplicity gate stops W3
hp2 = has_phot.copy()
REPO4 = TD / "repo4"; write_repo(REPO4, ast_, null5, hp2, g_, gnull)
dup_rel = sorted((REPO4 / RD.PRODUCTS["photometry"]).rglob("*.parquet"))[2]
t_ = pq.read_table(dup_rel); t_ = pa.concat_tables([t_, t_.slice(0, 3)]).sort_by("source_id")
pq.write_table(t_, dup_rel, row_group_size=(len(t_) + 1) // 2, data_page_size=4096, write_page_index=True, use_dictionary=False, compression="zstd", data_page_version="2.0")
lines = [f"./{p.relative_to(REPO4 / RD.PRODUCTS['photometry'])}\t{p.stat().st_size}" for p in sorted((REPO4 / RD.PRODUCTS["photometry"]).rglob("*.parquet"))]
(REPO4 / RD.PRODUCTS["photometry"] / "_data_file_sizes.txt").write_text("\n".join(lines) + "\n")
t4 = TD / "w3_dup"; t4.mkdir()
try:
    run_w3(t4, REPO4, "single"); j2b, d4 = False, "no stop"
except F.JoinMultiplicity as exc:
    j2b, d4 = True, f"stopped: {str(exc)[:120]}"
except Exception as exc:
    j2b, d4 = False, f"other error {type(exc).__name__}: {str(exc)[:150]}"
C("J2b a duplicated photometry row stops W3 through the fetcher's join-multiplicity gate (nothing repaired)", j2b, d4)

# E4: modules unchanged; row order does not change the catalogue cut13_allsource.assemble builds
h_after = WC.module_hashes()
mods_ok = h_before == h_after and all(v["disk"] == v["committed"] and (v["registered"] in (None, v["disk"])) for v in h_after.values())
nb = {c: np.asarray(Ta[c]) for c in Ta.colnames}
pairs = {"source_id_a": np.asarray(A["source_id"])[:3], "source_id_b": np.asarray(A["source_id"])[3:6]}
for suf, rows in (("_a", np.arange(3)), ("_b", np.arange(3, 6))):
    for c in W1.COLS[1:] + ("phot_g_mean_mag",):
        pairs[c + suf] = np.zeros(3) + 1.0
perm = np.random.default_rng(7).permutation(len(nb["source_id"]))
c1_, a1_, b1_ = W1.assemble(pairs, nb); c2_, a2_, b2_ = W1.assemble(pairs, {k: v[perm] for k, v in nb.items()})
order_ok = all(np.array_equal(np.asarray(c1_[k]), np.asarray(c2_[k]), equal_nan=True) for k in c1_) and np.array_equal(a1_, a2_) and np.array_equal(b1_, b2_)
C("E4 fetcher modules unchanged (sha256 = committed blob = registered hash, before and after); permuting the neighbour rows leaves cut13_allsource.assemble's catalogue identical", mods_ok and order_ok,
  "; ".join(f"{Path(k).name} {v['disk'][:12]} reg {(v['registered'] or '-')[:12]}" for k, v in h_after.items()))

shutil.rmtree(TD, ignore_errors=True)
P("")
if MUT:
    expect = {"1": ("R2", "E1"), "3": ("J1", "E1")}[MUT]
    bit = all(not CHK.get(e, True) for e in expect)
    P(f"TWIN W3_MUTATE={MUT}: {'BITES' if bit else 'DOES NOT BITE'} (expected FAIL: {', '.join(expect)}; got " + ", ".join(f"{e} {'FAIL' if not CHK.get(e, True) else 'PASS'}" for e in expect) + ")")
else:
    P(f"ALL {len(CHK)} CHECKS {'PASS' if all(CHK.values()) else 'DO NOT ALL PASS'}: " + ", ".join(f"{k} {'PASS' if v else 'FAIL'}" for k, v in CHK.items()))
OUT.write_text("\n".join(LOG) + "\n")
