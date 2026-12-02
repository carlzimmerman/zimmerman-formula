#!/usr/bin/env python3
"""DR4BLK1 M1 reader (criteria FROZEN_CRITERIA.md): remote VOParquet files of ESA's Gaia DR4 bulk-download repository
read by HTTP byte ranges, footer first; only the needed columns of the needed row groups, the row groups chosen from the
footer's own min / max statistics of the identifier column. Transport only: no cut, selection rule or value is changed.

Network: anonymous HTTPS GETs (Range header) to cdn.gea.esac.esa.int under /Gaia/gdr4/ only; a generic client name;
at most 8 concurrent connections; back-off on errors; a byte counter; a local cache of footers and of the filtered rows
so a run resumes. kappa = 1/2 FITTED; footings never pooled; not theory closed. Nothing here says the data favour the
framework.
"""
import sys
sys.dont_write_bytecode = True
import hashlib, io, json, os, struct, threading, time
from pathlib import Path
import numpy as np
import pyarrow as pa
import pyarrow.compute as pc
import pyarrow.parquet as pq

HOST = "https://cdn.gea.esac.esa.int"
ROOT = HOST + "/Gaia/gdr4/"
UA = "Mozilla/5.0 (compatible; generic-parquet-reader)"
MAX_CONN = 8
WAITS = (2, 5, 15, 30, 60, 120, 300)
TAIL = 65536
MUTATE = int(os.environ.get("M1_MUTATE", "0"))   # twin T1: 1 = drop the last selected row group

PRODUCTS = {
    # product folder -> (archive table, identifier column used for selection)
    "Cross_match/Dr3Neighbourhood": ("gaiadr4.dr3_neighbourhood", "dr3_source_id"),
    "GaiaSource": ("gaiadr4.gaia_source", "source_id"),
    "All-source/AllSourceAstrometry": ("gaiadr4.all_source_astrometry", "source_id"),
}


class Net:
    """Anonymous range GETs with a byte counter, a connection cap and back-off."""
    def __init__(self, cap_bytes=None, log=print):
        import requests
        self.requests = requests
        self.sem = threading.BoundedSemaphore(MAX_CONN)
        self.lock = threading.Lock()
        self.bytes = 0
        self.ngets = 0
        self.cap = cap_bytes
        self.log = log
        self.local = threading.local()
        import urllib3
        self.urllib3 = urllib3
        self.pm = urllib3.PoolManager(num_pools=4, maxsize=MAX_CONN, block=True)

    def _pool(self): return self.pm

    def _session(self):
        s = getattr(self.local, "s", None)
        if s is None:
            s = self.requests.Session(); s.headers["User-Agent"] = UA
            s.trust_env = False                       # no proxy / netrc credentials picked up from the environment
            self.local.s = s
        return s

    def _check_url(self, url):
        if not url.startswith(ROOT): raise ValueError(f"refused: {url} is not under {ROOT}")

    def _account(self, n):
        with self.lock:
            self.bytes += n; self.ngets += 1
            if self.cap is not None and self.bytes > self.cap:
                raise RuntimeError(f"TRANSFER CAP reached: {self.bytes} bytes > {self.cap}")

    def get(self, url):
        """A whole small file (listing files). Refuses an HTML page (the CDN answers a missing path with its index page)."""
        self._check_url(url)
        for k in range(len(WAITS) + 1):
            try:
                with self.sem:
                    r = self._session().get(url, timeout=120)
                if r.status_code == 200 and not r.content.lstrip().startswith(b"<"):
                    self._account(len(r.content)); return r.content
                raise IOError(f"HTTP {r.status_code}, {len(r.content)} bytes, starts {r.content[:20]!r}")
            except RuntimeError: raise
            except Exception as e:
                if k == len(WAITS): raise
                self.log(f"  GET {url[len(ROOT):]} failed ({str(e)[:120]}); retry in {WAITS[k]} s"); time.sleep(WAITS[k])

    def range(self, url, start, end, size):
        """Bytes [start, end) of a file whose listed size is `size`; the server's Content-Range must agree."""
        self._check_url(url)
        if not (0 <= start < end <= size): raise ValueError(f"bad range {start}-{end} of {size}")
        n = end - start
        for k in range(len(WAITS) + 1):
            try:
                with self.sem:
                    # streamed into one buffer of the exact size (no chunk list kept: bounded memory under threads)
                    r = self._pool().request("GET", url, headers={"Range": f"bytes={start}-{end - 1}", "User-Agent": UA,
                                                                  "Accept-Encoding": "identity"},
                                             preload_content=False, timeout=self.urllib3.Timeout(connect=30, read=300),
                                             retries=False, redirect=False)
                    try:
                        cr = r.headers.get("Content-Range", "")
                        if r.status != 206 or cr != f"bytes {start}-{end - 1}/{size}":
                            raise IOError(f"HTTP {r.status}, Content-Range {cr!r} (wanted {start}-{end - 1}/{size})")
                        buf = bytearray(n); mv = memoryview(buf); got = 0
                        while got < n:
                            m = r.readinto(mv[got:])
                            if not m: break
                            got += m
                        if got != n or r.read(1): raise IOError(f"short or long body: {got} bytes of {n}")
                        del mv
                    finally:
                        r.release_conn()
                self._account(n); return bytes(buf) if n < 65536 else buf
            except RuntimeError: raise
            except Exception as e:
                if k == len(WAITS): raise
                self.log(f"  range {url[len(ROOT):]} failed ({str(e)[:120]}); retry in {WAITS[k]} s"); time.sleep(WAITS[k])


def sha256(b): return hashlib.sha256(b).hexdigest()


def parse_sizes(text):
    out = {}
    for line in text.decode().splitlines():
        if not line.strip(): continue
        p, s = line.split("\t"); out[p.strip().lstrip("./")] = int(s)
    return out


def parse_md5(text):
    out = {}
    for line in text.decode().splitlines():
        if not line.strip(): continue
        h, p = line.split(None, 1); out[p.strip().lstrip("*").lstrip("./")] = h
    return out


def metadata_from_footer(fb):
    """fb = the file's last (footer length + 8) bytes. Parsed by pyarrow with the leading magic prepended."""
    assert fb[-4:] == b"PAR1"
    return pq.read_metadata(io.BytesIO(b"PAR1" + fb))


class Footers:
    """Footer cache: <cache>/footers/<product>/<file>.tail holds the footer bytes (length + magic included)."""
    def __init__(self, net, cache):
        self.net, self.cache = net, Path(cache)

    def path(self, product, rel):
        return self.cache / "footers" / product.replace("/", "__") / (rel.replace("/", "__") + ".tail")

    def get(self, product, rel, size):
        p = self.path(product, rel)
        if p.exists():
            fb = p.read_bytes()
        else:
            url = ROOT + product + "/" + rel
            n0 = min(TAIL, size)
            tail = self.net.range(url, size - n0, size, size)
            if tail[-4:] != b"PAR1": raise IOError(f"{rel}: no Parquet magic at the end")
            n = struct.unpack("<I", tail[-8:-4])[0]
            if n + 8 > n0: tail = self.net.range(url, size - (n + 8), size, size)
            fb = tail[-(n + 8):]
            p.parent.mkdir(parents=True, exist_ok=True)
            tmp = p.with_suffix(".part"); tmp.write_bytes(fb); os.replace(tmp, p)
        return metadata_from_footer(fb), sha256(fb), len(fb)


class RangeFile:
    """A read-only file object over a remote Parquet file; every read is one range GET (the footer comes from cache)."""
    def __init__(self, net, url, size, footer_bytes=None):
        self.net, self.url, self.sz, self.pos, self.closed = net, url, size, 0, False
        self.fb = footer_bytes
        self.ranges = []
    def readable(self): return True
    def seekable(self): return True
    def writable(self): return False
    def tell(self): return self.pos
    def size(self): return self.sz
    def seek(self, off, whence=0):
        self.pos = off if whence == 0 else (self.pos + off if whence == 1 else self.sz + off); return self.pos
    def read(self, n=-1):
        if n is None or n < 0: n = self.sz - self.pos
        n = min(n, self.sz - self.pos)
        if n <= 0: return b""
        a, b = self.pos, self.pos + n
        if self.fb is not None and a >= self.sz - len(self.fb):
            data = self.fb[a - (self.sz - len(self.fb)): b - (self.sz - len(self.fb))]
        else:
            data = self.net.range(self.url, a, b, self.sz); self.ranges.append([a, b])
        self.pos = b; return data
    def close(self): self.closed = True


def stats_of(md, col):
    """Per row group: (num_rows, min, max) of column `col` from the footer, (n, None, None) when no statistics."""
    names = [md.schema.column(i).path for i in range(md.num_columns)]
    j = names.index(col)
    out = []
    for g in range(md.num_row_groups):
        c = md.row_group(g).column(j); st = c.statistics
        if st is not None and st.has_min_max: out.append((md.row_group(g).num_rows, int(st.min), int(st.max)))
        else: out.append((md.row_group(g).num_rows, None, None))
    return out


def select_row_groups(stats, ids_sorted):
    """Row groups whose [min, max] holds at least one wanted id; a row group without statistics is always selected."""
    sel = []
    for g, (_, lo, hi) in enumerate(stats):
        if lo is None: sel.append(g); continue
        i = np.searchsorted(ids_sorted, lo, side="left")
        if i < len(ids_sorted) and ids_sorted[i] <= hi: sel.append(g)
    if MUTATE == 1 and sel: sel = sel[:-1]                   # twin T1
    return sel


def read_selected(net, url, size, md, fb, rgs, columns, id_col, ids_sorted):
    """Rows of the chosen row groups whose id_col is in ids_sorted, with their row group and row index.
    Returns (pyarrow Table with columns + __rg + __row, list of byte ranges read)."""
    if not rgs: return None, []
    rf = RangeFile(net, url, size, fb)
    f = pq.ParquetFile(rf, metadata=md, pre_buffer=False, buffer_size=0)
    want = pa.array(ids_sorted, type=pa.int64())
    parts = []
    for g in rgs:
        t = f.read_row_group(g, columns=columns)
        m = pc.is_in(t[id_col], value_set=want)
        idx = pc.indices_nonzero(m)
        tt = t.take(idx)
        tt = tt.append_column("__rg", pa.array(np.full(len(tt), g, np.int32)))
        tt = tt.append_column("__row", pa.array(np.asarray(idx, dtype=np.int64)))
        parts.append(tt); del t
    return pa.concat_tables(parts), rf.ranges


def read_two_stage(net, url, size, md, fb, rgs, columns, id_col, ids_sorted):
    """Stage 1: the identifier column of the chosen row groups (read_selected), giving the exact rows wanted.
    Stage 2: the other columns only of row groups with at least one wanted row, taken at those row indices.
    Same rows as read_selected(columns) would give; fewer bytes when a chosen row group holds no wanted id."""
    k, r1 = read_selected(net, url, size, md, fb, rgs, [id_col], id_col, ids_sorted)
    if k is None or k.num_rows == 0: return k, r1, []
    rest = [c for c in columns if c != id_col]
    rf = RangeFile(net, url, size, fb)
    f = pq.ParquetFile(rf, metadata=md, pre_buffer=False, buffer_size=0)
    rg_arr = np.asarray(k["__rg"].to_numpy()); row_arr = np.asarray(k["__row"].to_numpy())
    parts = []
    for g in sorted(set(rg_arr.tolist())):
        sel = rg_arr == g
        t = f.read_row_group(g, columns=rest).take(pa.array(row_arr[sel]))
        kk = k.filter(pa.array(sel))
        cols = {c: (kk[c] if c == id_col else t[c]) for c in columns}
        parts.append(pa.table({**cols, "__rg": kk["__rg"], "__row": kk["__row"]})); del t
    hit = sorted(set(rg_arr.tolist()))
    return pa.concat_tables(parts), r1 + rf.ranges, hit


def full_scan(net, url, size, md, fb, id_col, ids_sorted):
    """Every row group's whole identifier column; rows whose id is wanted (the B3 reference)."""
    rf = RangeFile(net, url, size, fb)
    f = pq.ParquetFile(rf, metadata=md, pre_buffer=False, buffer_size=0)
    want = pa.array(ids_sorted, type=pa.int64())
    parts, allids = [], []
    for g in range(md.num_row_groups):
        t = f.read_row_group(g, columns=[id_col])
        idx = pc.indices_nonzero(pc.is_in(t[id_col], value_set=want))
        parts.append(pa.table({id_col: t[id_col].take(idx), "__rg": pa.array(np.full(len(idx), g, np.int32)),
                               "__row": pa.array(np.asarray(idx, dtype=np.int64))}))
        allids.append(np.asarray(t[id_col].to_numpy(zero_copy_only=False)))
    return pa.concat_tables(parts), allids, rf.ranges


def rss_mb():
    import resource
    r = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return r / 1e6 if sys.platform == "darwin" else r / 1e3
