#!/usr/bin/env python3
"""DR4BLK1 product W3 reader (criteria: FROZEN_CRITERIA.md sections 1 and 3; ADDENDUM_W3_2026-12-02.md W3.2).

Reads ESA's Gaia DR4 bulk-download VOParquet files of the all-source products by HTTP byte ranges: the footer first,
then the page index (column index of `source_id`, offset index of the needed columns) of the row groups whose footer
statistics of `source_id` overlap a requested set of source_id ranges, then only the data pages of those row groups whose
`source_id` page minimum / maximum overlap a range, and, for the other needed columns, the pages that hold the same rows.
Rows are kept when their `source_id` lies in a range (half-open [lo, hi), SQL semantics: a NULL source_id never matches).
Independent of the M1 and W1 readers of this lane (none of their code is imported).

Decoded here, and nothing else (anything else raises; C4 checks every footer for it before a run): flat INT64 / DOUBLE /
FLOAT columns, REQUIRED or OPTIONAL (definition level <= 1), PLAIN values, RLE / bit-packed definition levels, data
pages v1 or v2, ZSTD / SNAPPY / GZIP / uncompressed (pyarrow's codecs), no dictionary page.

Network: anonymous HTTPS GETs with a Range header to cdn.gea.esac.esa.int under /Gaia/gdr4/All-source/ only (asserted
for every URL), a generic client name, no login, no credentials, proxies and netrc ignored, at most 8 connections at once
(a global semaphore), back-off on errors, a byte counter with a hard stop (CapReached), footer and page-index caches on
disk. Transport only: no cut, no selection rule, no value is changed. kappa = 1/2 FITTED; footings never pooled.

Twin T1 (W3_MUTATE=1): the selection silently drops the last selected row group of a file (C3 must then fail).
"""
import sys
sys.dont_write_bytecode = True
import hashlib, io, json, os, struct, threading, time
from pathlib import Path
import numpy as np
import pyarrow as pa

HOST = "cdn.gea.esac.esa.int"
BASE = f"https://{HOST}/Gaia/gdr4/All-source/"
UA = "generic-parquet-range-reader/1.0"
MAX_CONN = 8
WAITS = (2, 5, 15, 30, 60, 120, 300)
TAIL = 1 << 17
MUTATE = os.environ.get("W3_MUTATE", "").strip()

PRODUCTS = {"astrometry": "AllSourceAstrometry", "photometry": "AllSourcePhotometry"}
TABLES = {"astrometry": "gaiadr4.all_source_astrometry", "photometry": "gaiadr4.all_source_photometry"}
PTYPE = {0: "BOOLEAN", 1: "INT32", 2: "INT64", 3: "INT96", 4: "FLOAT", 5: "DOUBLE", 6: "BYTE_ARRAY", 7: "FIXED_LEN_BYTE_ARRAY"}
NPT = {"INT64": "<i8", "DOUBLE": "<f8", "FLOAT": "<f4", "INT32": "<i4"}
CODEC = {0: None, 1: "snappy", 2: "gzip", 6: "zstd"}
CODEC_NAME = {0: "UNCOMPRESSED", 1: "SNAPPY", 2: "GZIP", 3: "LZO", 4: "BROTLI", 5: "LZ4", 6: "ZSTD", 7: "LZ4_RAW"}
ENC = {0: "PLAIN", 2: "PLAIN_DICTIONARY", 3: "RLE", 4: "BIT_PACKED", 5: "DELTA_BINARY_PACKED", 6: "DELTA_LENGTH_BYTE_ARRAY", 7: "DELTA_BYTE_ARRAY", 8: "RLE_DICTIONARY",
       9: "BYTE_STREAM_SPLIT"}


class CapReached(RuntimeError):
    pass


class Unsupported(RuntimeError):
    pass


# ================================================================================================ thrift compact protocol (read only)
class TC:
    def __init__(self, b, pos=0):
        self.b, self.p = memoryview(b), pos

    def u8(self):
        v = self.b[self.p]; self.p += 1
        return v

    def var(self):
        r = s = 0
        while True:
            x = self.u8(); r |= (x & 0x7F) << s; s += 7
            if x < 0x80:
                return r

    def zz(self):
        v = self.var()
        return (v >> 1) ^ -(v & 1)

    def val(self, t):
        if t == 1:
            return True
        if t == 2:
            return False
        if t == 3:
            v = self.u8()
            return v - 256 if v > 127 else v
        if t in (4, 5, 6):
            return self.zz()
        if t == 7:
            v = struct.unpack_from("<d", self.b, self.p)[0]; self.p += 8
            return v
        if t == 8:
            n = self.var(); v = bytes(self.b[self.p:self.p + n]); self.p += n
            return v
        if t in (9, 10):
            h = self.u8(); n, et = h >> 4, h & 0x0F
            if n == 15:
                n = self.var()
            if et in (1, 2):
                return [self.u8() == 1 for _ in range(n)]
            return [self.val(et) for _ in range(n)]
        if t == 11:
            n = self.var()
            if n == 0:
                return {}
            kv = self.u8()
            return {self.val(kv >> 4): self.val(kv & 0x0F) for _ in range(n)}
        if t == 12:
            return self.st()
        raise Unsupported(f"thrift type {t}")

    def st(self):
        out, last = {}, 0
        while True:
            h = self.u8()
            if h == 0:
                return out
            d, t = h >> 4, h & 0x0F
            fid = last + d if d else self.zz()
            last = fid
            out[fid] = self.val(t)


# ================================================================================================ transport
class Ledger:
    """bytes and GETs, with a hard cap; thread safe."""

    def __init__(self, cap_bytes=None, start=0):
        self.bytes, self.gets, self.cap = int(start), 0, cap_bytes
        self.lock = threading.Lock()

    def check(self, upcoming):
        with self.lock:
            if self.cap is not None and self.bytes + upcoming > self.cap:
                raise CapReached(f"transfer cap: {self.bytes:,d} + {upcoming:,d} > {int(self.cap):,d} bytes; stopping (the caches keep every finished unit)")

    def add(self, n):
        with self.lock:
            self.bytes += n; self.gets += 1


class HttpTransport:
    """GET with a Range header under BASE only. One requests.Session per thread; a global semaphore keeps at most
    `conn` requests in flight."""

    def __init__(self, ledger, conn=6):
        assert 1 <= conn <= MAX_CONN
        self.ledger = ledger
        self.sem = threading.BoundedSemaphore(conn)
        self.tls = threading.local()
        self.name = f"HTTPS byte ranges, {BASE}, client '{UA}', at most {conn} connections"

    def _s(self):
        s = getattr(self.tls, "s", None)
        if s is None:
            import requests
            s = requests.Session()
            s.trust_env = False                                   # no proxy, no netrc credentials from the environment
            s.headers["User-Agent"] = UA
            self.tls.s = s
        return s

    def url(self, rel):
        u = BASE + rel
        if not u.startswith(BASE) or ".." in rel or "?" in rel:
            raise ValueError(f"refused URL {u}")
        return u

    def get(self, rel, start=None, end=None):
        """bytes [start, end) of BASE + rel, or the whole (small) file when start is None."""
        u = self.url(rel)
        if start is not None:
            assert 0 <= start < end
            self.ledger.check(end - start)
        for k in range(len(WAITS) + 1):
            try:
                with self.sem:
                    h = {"Range": f"bytes={start}-{end - 1}"} if start is not None else {}
                    r = self._s().get(u, headers=h, timeout=120)
                if start is not None:
                    if r.status_code != 206:
                        raise IOError(f"HTTP {r.status_code} for a range request")
                    b = r.content
                    if len(b) != end - start:
                        raise IOError(f"short range {len(b)} != {end - start}")
                else:
                    if r.status_code != 200 or r.content.lstrip()[:1] == b"<":
                        raise IOError(f"HTTP {r.status_code}, starts {r.content[:20]!r}")
                    b = r.content
                self.ledger.add(len(b))
                return b
            except CapReached:
                raise
            except Exception as exc:
                if k == len(WAITS):
                    raise
                print(f"  GET retry {k + 1} for {rel} [{start}, {end}): {type(exc).__name__}: {str(exc)[:100]}", flush=True)
                time.sleep(WAITS[k])


class LocalTransport:
    """same interface over a local folder laid out like BASE (offline tests)."""

    def __init__(self, root, ledger):
        self.root, self.ledger = Path(root), ledger
        self.name = f"local files under a test folder"

    def get(self, rel, start=None, end=None):
        p = self.root / rel
        with open(p, "rb") as f:
            if start is None:
                b = f.read()
            else:
                self.ledger.check(end - start)
                f.seek(start); b = f.read(end - start)
                assert len(b) == end - start
        self.ledger.add(len(b))
        return b


# ================================================================================================ listings and footers
def load_listing(tr, product, cache_dir):
    """[(relpath, size)], {'sizes': sha256, 'md5': sha256}, {relpath: md5}; the two listing files are kept in cache_dir/listing."""
    folder = PRODUCTS[product]
    d = Path(cache_dir) / "listing"; d.mkdir(parents=True, exist_ok=True)
    out, sha = {}, {}
    for k, name in (("sizes", "_data_file_sizes.txt"), ("md5", "_MD5SUM.txt")):
        p = d / f"{folder}{name}"
        if not p.exists():
            p.write_bytes(tr.get(f"{folder}/{name}"))
        b = p.read_bytes(); sha[k] = hashlib.sha256(b).hexdigest(); out[k] = b.decode()
    files = []
    for line in out["sizes"].splitlines():
        if line.strip():
            rel, sz = line.split("\t")
            assert rel.startswith("./data/") and rel.endswith(".parquet"), rel
            files.append((f"{folder}/{rel[2:]}", int(sz)))
    md5 = {}
    for line in out["md5"].splitlines():
        if line.strip():
            h, rel = line.split()
            md5[f"{folder}/{rel[2:]}"] = h
    return files, sha, md5


class Footer:
    """one file's FileMetaData, parsed from the footer bytes by the thrift reader above. `keep` (a set of column names)
    limits what is held in memory to those columns (all files of a product are held at once); the raw bytes are kept
    only with keep_raw (audits)."""

    def __init__(self, rel, size, raw, keep=None, keep_raw=False):
        import re
        self.rel, self.size = rel, size
        self.raw = raw if keep_raw else None
        if raw[-4:] != b"PAR1":
            raise IOError(f"{rel}: no PAR1 trailer")
        n = struct.unpack("<I", raw[-8:-4])[0]
        if len(raw) != n + 8:
            raise IOError(f"{rel}: footer length mismatch")
        self.footer_len = len(raw)
        self.sha256 = hashlib.sha256(raw).hexdigest()
        fm = TC(raw[:n]).st()
        self.num_rows = fm[3]
        kv = {d.get(1, b"").decode(): d.get(2, b"") for d in fm.get(5, [])}
        self.kv_keys = sorted(kv)
        vot = kv.get("IVOA.VOTable-Parquet.content", b"").decode(errors="replace")
        self.vot = {m.group(1): m.group(2) for m in re.finditer(r'<FIELD[^>]*?name="([^"]+)"[^>]*?datatype="([^"]+)"', vot) if keep is None or m.group(1) in keep}
        self.created_by = fm.get(6, b"").decode(errors="replace")
        sch = fm[2]
        self.schema = {}                                          # top-level flat columns (nested ones are listed in self.nested, never read)
        self.nested, self.all_names = [], []
        i, top = 1, sch[0].get(5, 0)
        for _ in range(top):
            e = sch[i]
            nm = e[4].decode(); self.all_names.append(nm)
            if e.get(5):                                          # a group: skip its subtree
                self.nested.append(nm)
                stack, i = e[5], i + 1
                while stack:
                    stack += sch[i].get(5, 0) - 1; i += 1
                continue
            if keep is None or nm in keep:
                self.schema[nm] = dict(ptype=PTYPE.get(e.get(1)), rep=e.get(3), converted=e.get(6), logical=e.get(10))
            i += 1
        assert i == len(sch), f"{rel}: schema walk ended at {i} of {len(sch)}"
        self.names = list(self.schema)
        self.rgs = []
        for g in fm[4]:
            cols = {}
            for cc in g[1]:
                md = cc[3]
                name = b".".join(md[3]).decode()
                if keep is not None and name not in keep:
                    continue
                stt = md.get(12, {})
                cols[name] = dict(ptype=PTYPE.get(md[1]), encodings=[ENC.get(e, e) for e in md[2]], codec=md[4], num_values=md[5], usize=md[6], csize=md[7],
                                  data_page_offset=md[9], dict_page_offset=md.get(11), min=stt.get(6, stt.get(2)), max=stt.get(5, stt.get(1)), nulls=stt.get(3),
                                  oi=(cc.get(4), cc.get(5)), ci=(cc.get(6), cc.get(7)))
            self.rgs.append(dict(num_rows=g[3], cols=cols))

    def sid_span(self, g, col="source_id"):
        """(min, max, nulls) of the identifier column in row group g from the footer statistics (None if absent)."""
        c = self.rgs[g]["cols"][col]
        if c["min"] is None or c["max"] is None:
            return None
        return struct.unpack("<q", c["min"])[0], struct.unpack("<q", c["max"])[0], c["nulls"]


def fetch_footer(tr, rel, size, cache_dir, keep=None, keep_raw=False):
    d = Path(cache_dir) / "footers" / rel.split("/")[0]
    d.mkdir(parents=True, exist_ok=True)
    p = d / (Path(rel).name + ".footer")
    if p.exists():
        raw = p.read_bytes()
        return Footer(rel, size, raw, keep, keep_raw), False
    t0 = max(0, size - TAIL)
    tail = tr.get(rel, t0, size)
    n = struct.unpack("<I", tail[-8:-4])[0]
    if n + 8 > len(tail):
        s0 = size - n - 8
        tail = tr.get(rel, s0, t0) + tail
    raw = tail[-(n + 8):]
    f = Footer(rel, size, raw, keep, keep_raw)
    tmp = p.with_suffix(".tmp"); tmp.write_bytes(raw); tmp.replace(p)
    return f, True


def fetch_all_footers(tr, files, cache_dir, workers=6, log=print, keep=None):
    from concurrent.futures import ThreadPoolExecutor
    out, new = {}, 0
    t0 = time.time()
    with ThreadPoolExecutor(workers) as ex:
        for i, (f, fresh) in enumerate(ex.map(lambda x: fetch_footer(tr, x[0], x[1], cache_dir, keep), files)):
            out[f.rel] = f; new += fresh
            if (i + 1) % 500 == 0:
                log(f"  footers {i + 1}/{len(files)} ({new} fetched now, {time.time() - t0:.0f} s)")
    return out, new


# ================================================================================================ partition map and selection
class Ranges:
    """sorted, disjoint half-open [lo, hi) int64 ranges."""

    def __init__(self, rng):
        a = np.array(sorted((int(l), int(h)) for l, h in rng), np.int64).reshape(-1, 2)
        if len(a) and np.any(a[1:, 0] < a[:-1, 1]):
            raise ValueError("ranges overlap")
        self.lo, self.hi = a[:, 0].copy(), a[:, 1].copy()

    def contains(self, v):
        v = np.asarray(v, np.int64)
        if not len(self.lo):
            return np.zeros(v.shape, bool)
        j = np.searchsorted(self.lo, v, side="right") - 1
        return (j >= 0) & (v < self.hi[np.clip(j, 0, None)])

    def overlaps(self, vmin, vmax):
        """does some range meet [vmin, vmax] (inclusive bounds, as statistics are)?"""
        j = np.searchsorted(self.lo, vmax, side="right") - 1
        return bool(j >= 0 and self.hi[j] > vmin)


def partition_map(footers, col="source_id"):
    """per product: rows (rel, g, min, max, nulls, num_rows) sorted by min; checks: statistics present everywhere, spans disjoint."""
    rows, nostats = [], []
    for rel, f in footers.items():
        for g in range(len(f.rgs)):
            s = f.sid_span(g, col)
            if s is None:
                nostats.append((rel, g)); continue
            rows.append((rel, g, s[0], s[1], s[2], f.rgs[g]["num_rows"]))
    rows.sort(key=lambda r: (r[2], r[3]))
    overl = [(rows[i][0], rows[i][1], rows[i + 1][0], rows[i + 1][1]) for i in range(len(rows) - 1) if rows[i + 1][2] <= rows[i][3]]
    return dict(rows=rows, no_stats=nostats, overlaps=overl)


def range_coverage(pmap, ranges):
    """for each requested range: the number of row groups whose [min, max] meets it; ranges meeting none hold no row."""
    mins = np.array([r[2] for r in pmap["rows"]], np.int64); maxs = np.array([r[3] for r in pmap["rows"]], np.int64)
    # spans are disjoint and sorted: a range [lo, hi) meets spans with min < hi and max >= lo
    a = np.searchsorted(maxs, ranges.lo, side="left")          # first span with max >= lo
    b = np.searchsorted(mins, ranges.hi, side="left")          # spans with min < hi are [0, b)
    n = np.maximum(b - a, 0)
    return n


def select_row_groups(footer, ranges, col="source_id"):
    """row groups of the file whose footer statistics of `col` meet a range; a row group without statistics is read (conservative)."""
    gs = []
    for g in range(len(footer.rgs)):
        s = footer.sid_span(g, col)
        if s is None or ranges.overlaps(s[0], s[1]):
            gs.append(g)
    if MUTATE == "1" and gs:                                    # twin T1
        gs = gs[:-1]
    return gs


# ================================================================================================ page index
def fetch_page_index(tr, footer, g, cols, cache_dir, id_col="source_id"):
    """the column index of `id_col` and the offset indexes of `cols` for row group g (one GET for the column index, one
    for the span of offset indexes). Cached per (file, row group, column set)."""
    d = Path(cache_dir) / "pageindex" / footer.rel.split("/")[0]
    d.mkdir(parents=True, exist_ok=True)
    key = hashlib.sha256(json.dumps([footer.sha256, g, sorted(cols), id_col]).encode()).hexdigest()[:16]
    p = d / f"{Path(footer.rel).stem}_rg{g}_{key}.json"
    if p.exists():
        return json.loads(p.read_text()), False
    rg = footer.rgs[g]["cols"]
    if any(rg[c]["oi"][0] is None for c in cols) or rg[id_col]["ci"][0] is None:
        raise Unsupported(f"{footer.rel} rg {g}: no page index")
    co, cl = rg[id_col]["ci"]
    cib = tr.get(footer.rel, co, co + cl)
    ci = TC(cib).st()
    lo = min(rg[c]["oi"][0] for c in cols); hi = max(rg[c]["oi"][0] + rg[c]["oi"][1] for c in cols)
    if hi - lo > 4 * sum(rg[c]["oi"][1] for c in cols) + 65536:          # far apart: one GET per column
        parts = {c: tr.get(footer.rel, rg[c]["oi"][0], rg[c]["oi"][0] + rg[c]["oi"][1]) for c in cols}
    else:
        blk = tr.get(footer.rel, lo, hi)
        parts = {c: blk[rg[c]["oi"][0] - lo: rg[c]["oi"][0] - lo + rg[c]["oi"][1]] for c in cols}
    out = dict(ci=dict(null_pages=ci[1], min=[struct.unpack("<q", x)[0] if len(x) == 8 else None for x in ci[2]],
                       max=[struct.unpack("<q", x)[0] if len(x) == 8 else None for x in ci[3]], boundary=ci.get(4)),
               oi={c: [[p[1], p[2], p[3]] for p in TC(parts[c]).st()[1]] for c in cols},
               sha256=hashlib.sha256(cib + b"".join(parts[c] for c in sorted(cols))).hexdigest())
    tmp = p.with_suffix(".tmp"); tmp.write_text(json.dumps(out)); tmp.replace(p)
    return out, True


def selected_pages(pi, ranges, id_col="source_id"):
    """indices of the identifier column's pages whose [min, max] meets a range (null-only pages never do)."""
    ci = pi["ci"]
    return [j for j in range(len(ci["min"])) if not ci["null_pages"][j] and ci["min"][j] is not None and ranges.overlaps(ci["min"][j], ci["max"][j])]


def page_row_spans(oi, num_rows):
    fr = [p[2] for p in oi] + [num_rows]
    return [(fr[j], fr[j + 1]) for j in range(len(oi))]


def pages_for_rows(oi, num_rows, spans):
    """pages of a column (offset index) that meet any of the row spans [a, b)."""
    ps = page_row_spans(oi, num_rows)
    need = set()
    for a, b in spans:
        for j, (x, y) in enumerate(ps):
            if x < b and y > a:
                need.add(j)
    return sorted(need)


def coalesce(oi, pages, gap):
    """GET spans [start, end) covering the pages, adjacent pages merged and gaps up to `gap` bytes read through."""
    out = []
    for j in pages:
        s, e = oi[j][0], oi[j][0] + oi[j][1]
        if out and s - out[-1][1] <= gap:
            out[-1][1] = max(out[-1][1], e); out[-1][2].append(j)
        else:
            out.append([s, e, [j]])
    return out


# ================================================================================================ page decoding
def rle_bp(buf, n, width):
    """RLE / bit-packed hybrid decoder (levels), n values of bit width `width` (<= 8)."""
    out = np.empty(n, np.int32); i = 0; t = TC(buf)
    bw = (width + 7) // 8
    while i < n:
        h = t.var()
        if h & 1:
            ng = h >> 1; nb = ng * width
            raw = np.frombuffer(bytes(t.b[t.p:t.p + nb]), np.uint8); t.p += nb
            bits = np.unpackbits(raw, bitorder="little")
            vals = bits[:ng * 8 * width].reshape(-1, width) @ (1 << np.arange(width)) if width > 1 else bits
            k = min(len(vals), n - i); out[i:i + k] = vals[:k]; i += k
        else:
            run = h >> 1; v = int.from_bytes(bytes(t.b[t.p:t.p + bw]), "little"); t.p += bw
            k = min(run, n - i); out[i:i + k] = v; i += k
    return out


def decode_page(raw, colmeta, max_def):
    """raw = one page (header + body). Returns (values, valid) over the page's rows; NULL slots hold 0 and valid False."""
    t = TC(raw); ph = t.st(); body = raw[t.p:]
    typ, usize, csize = ph[1], ph[2], ph[3]
    if len(body) < csize:
        raise IOError("page body shorter than its header says")
    body = body[:csize]
    codec = colmeta["codec"]
    if codec not in CODEC:
        raise Unsupported(f"codec {CODEC_NAME.get(codec, codec)}")
    cname = CODEC[codec]
    dt = np.dtype(NPT[colmeta["ptype"]])
    if typ == 0:
        dh = ph[5]; n = dh[1]
        if dh[2] != 0:
            raise Unsupported(f"value encoding {ENC.get(dh[2], dh[2])}")
        data = body if cname is None else pa.Codec(cname).decompress(body, decompressed_size=usize).to_pybytes()
        if max_def:
            ln = struct.unpack_from("<I", data, 0)[0]
            valid = rle_bp(data[4:4 + ln], n, 1).astype(bool) if dh.get(3, 3) == 3 else None
            if valid is None:
                raise Unsupported("bit-packed (deprecated) definition levels")
            vals = data[4 + ln:]
        else:
            valid = np.ones(n, bool); vals = data
    elif typ == 3:
        dh = ph[8]; n = dh[1]; dl = dh[5]; rl = dh[6]; comp = dh.get(7, True)
        if dh[4] != 0:
            raise Unsupported(f"value encoding {ENC.get(dh[4], dh[4])}")
        if rl:
            raise Unsupported("repetition levels")
        valid = rle_bp(body[:dl], n, 1).astype(bool) if (max_def and dl) else np.ones(n, bool)
        rest = body[dl:]
        vals = rest if (cname is None or not comp) else pa.Codec(cname).decompress(rest, decompressed_size=usize - dl).to_pybytes()
    else:
        raise Unsupported(f"page type {typ} (a dictionary or index page where a data page was expected)")
    nv = int(valid.sum())
    v = np.frombuffer(vals, dt, count=nv)
    out = np.zeros(n, dt)
    out[valid] = v
    return out, valid


def page_list(raw_span, span_start, oi, pages):
    """split a coalesced GET into its pages."""
    return {j: raw_span[oi[j][0] - span_start: oi[j][0] - span_start + oi[j][1]] for j in pages}


# ================================================================================================ the reading of one file
def read_file_rows(tr, footer, ranges, cols, cache_dir, gap=1 << 18, id_col="source_id", log=None):
    """rows of `footer`'s file with id_col in `ranges`: dict(col -> values, col + '__valid' -> bool), plus a record of what was
    read (row groups, pages per column, bytes, sha256 per (row group, column) of the bytes read). Values keep the file's
    physical type; a NULL is valid False (its value slot holds 0, never used)."""
    cols = list(dict.fromkeys([id_col] + list(cols)))
    for c in cols:
        if c not in footer.schema:
            raise KeyError(f"{footer.rel}: no column {c}")
    rec = dict(file=footer.rel, size=footer.size, footer_sha256=footer.sha256, row_groups=[], bytes=0, gets=0, pageindex_fetched=0)
    parts = {c: [] for c in cols}; valids = {c: [] for c in cols}
    for g in select_row_groups(footer, ranges, id_col):
        rg = footer.rgs[g]; nrows = rg["num_rows"]
        pi, fresh = fetch_page_index(tr, footer, g, cols, cache_dir, id_col)
        rec["pageindex_fetched"] += int(fresh)
        sp = selected_pages(pi, ranges, id_col)
        grec = dict(rg=g, num_rows=nrows, pages_selected=len(sp), pages_total=len(pi["ci"]["min"]), pageindex_sha256=pi["sha256"], columns={})
        if not sp:
            rec["row_groups"].append(grec); continue
        spans = [page_row_spans(pi["oi"][id_col], nrows)[j] for j in sp]
        decoded = {}
        for c in cols:
            oi = pi["oi"][c]
            need = pages_for_rows(oi, nrows, spans) if c != id_col else sp
            h = hashlib.sha256(); nb = 0; ng = 0
            pages = {}
            for s, e, js in coalesce(oi, need, gap):
                b = tr.get(footer.rel, s, e); h.update(b); nb += len(b); ng += 1
                pages.update(page_list(b, s, oi, js))
            maxdef = 1 if footer.schema[c]["rep"] == 1 else 0
            pr = page_row_spans(oi, nrows)
            decoded[c] = [(pr[j], decode_page(pages[j], rg["cols"][c], maxdef)) for j in need]
            for (a, b_), (v, ok) in decoded[c]:
                if len(v) != b_ - a:
                    raise IOError(f"{footer.rel} rg {g} {c}: page decoded {len(v)} values, offset index says {b_ - a}")
            grec["columns"][c] = dict(pages=len(need), gets=ng, bytes=nb, sha256=h.hexdigest())
            rec["bytes"] += nb; rec["gets"] += ng
        # the identifier pages give the row indices
        rows_idx, ids, idv = [], [], []
        for (a, b_), (v, ok) in decoded[id_col]:
            m = ok & ranges.contains(v)
            rows_idx.append(np.arange(a, b_)[m])
        rows_idx = np.concatenate(rows_idx) if rows_idx else np.zeros(0, np.int64)
        for c in cols:
            buf_v = {}
            vals = np.zeros(len(rows_idx), decoded[c][0][1][0].dtype) if decoded[c] else np.zeros(0)
            ok = np.zeros(len(rows_idx), bool)
            for (a, b_), (v, okp) in decoded[c]:
                m = (rows_idx >= a) & (rows_idx < b_)
                vals[m] = v[rows_idx[m] - a]; ok[m] = okp[rows_idx[m] - a]
                buf_v[a] = m
            cover = np.zeros(len(rows_idx), bool)
            for m in buf_v.values():
                cover |= m
            if not cover.all():
                raise IOError(f"{footer.rel} rg {g} {c}: rows not covered by the fetched pages")
            parts[c].append(vals); valids[c].append(ok)
        grec["rows"] = int(len(rows_idx))
        rec["row_groups"].append(grec)
    out = {}
    for c in cols:
        out[c] = np.concatenate(parts[c]) if parts[c] else np.zeros(0, np.dtype(NPT[footer.schema[c]["ptype"]]))
        out[c + "__valid"] = np.concatenate(valids[c]) if valids[c] else np.zeros(0, bool)
    rec["rows"] = int(len(out[id_col]))
    return out, rec


# ================================================================================================ independent full reads (audits)
class SegFile(io.RawIOBase):
    """read-only seekable file over prefetched segments; a read outside them raises (so nothing unplanned is fetched)."""

    def __init__(self, size, segs):
        self._size, self.segs, self.pos = size, segs, 0

    def readable(self):
        return True

    def seekable(self):
        return True

    def tell(self):
        return self.pos

    def seek(self, off, whence=0):
        self.pos = off if whence == 0 else (self.pos + off if whence == 1 else self._size + off)
        return self.pos

    def read(self, n=-1):
        if n is None or n < 0:
            n = self._size - self.pos
        n = min(n, self._size - self.pos)
        if n <= 0:
            return b""
        a, b = self.pos, self.pos + n
        for s, d in self.segs.items():
            if s <= a and b <= s + len(d):
                self.pos = b
                return d[a - s:b - s]
        raise IOError(f"read outside the fetched segments: [{a}, {b})")

    def readinto(self, buf):
        d = self.read(len(buf)); buf[:len(d)] = d
        return len(d)


def full_read_columns(tr, footer, g, cols):
    """pyarrow's own decoder on the WHOLE column chunks of `cols` in row group g (independent of decode_page)."""
    import pyarrow.parquet as pq
    assert footer.raw is not None, "full_read_columns needs a footer read with keep_raw=True"
    segs = {footer.size - len(footer.raw): footer.raw}
    nb = 0
    for c in cols:
        m = footer.rgs[g]["cols"][c]
        s = m["dict_page_offset"] if m["dict_page_offset"] else m["data_page_offset"]
        s = min(s, m["data_page_offset"])
        b = tr.get(footer.rel, s, s + m["csize"]); segs[s] = b; nb += len(b)
    md = pq.read_metadata(pa.BufferReader(b"PAR1" + footer.raw))
    pf = pq.ParquetFile(SegFile(footer.size, segs), metadata=md, pre_buffer=False)
    t = pf.read_row_group(g, columns=list(cols))
    return t, nb
