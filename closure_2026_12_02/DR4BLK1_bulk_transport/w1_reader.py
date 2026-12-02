#!/usr/bin/env python3
"""DR4BLK1 product W1: remote Parquet reader by HTTP byte ranges (criteria FROZEN_CRITERIA.md, sections 1 and 3).

Independent of the M1 reader. Reads the footer, then only the column chunks it is asked for, row group by row group.
Every byte fetched is counted (global counter, hard cap) and hashed (sha256 per column chunk and footer).

Network: anonymous HTTPS GETs with a Range header to cdn.gea.esac.esa.int under /Gaia/gdr4/GaiaSource/ only.
A generic client name, no login, no credentials. Concurrency is set by the caller (at most 8 connections).

Twin T1 (W1_MUTATE=1): read_columns() silently drops the last selected row group (B3 must then fail).
"""
import sys
sys.dont_write_bytecode = True
import hashlib, io, os, threading, time

import pyarrow as pa
import pyarrow.parquet as pq

BASE = "https://cdn.gea.esac.esa.int/Gaia/gdr4/GaiaSource/"
UA = "generic-parquet-range-reader/1.0"
MUTATE = os.environ.get("W1_MUTATE", "")


class CapReached(RuntimeError):
    pass


class ByteCounter:
    def __init__(self, start=0, cap=None):
        self.n = start
        self.cap = cap
        self.lock = threading.Lock()

    def add(self, k):
        with self.lock:
            self.n += k
            if self.cap is not None and self.n > self.cap:
                raise CapReached(f"transfer cap reached: {self.n:,d} > {self.cap:,d} bytes")

    def check(self, upcoming=0):
        with self.lock:
            if self.cap is not None and self.n + upcoming > self.cap:
                raise CapReached(f"transfer cap would be exceeded: {self.n:,d} + {upcoming:,d} > {self.cap:,d}")


class HttpSource:
    """Byte ranges of one remote file. One requests.Session per thread (connection reuse)."""
    _tls = threading.local()

    def __init__(self, relpath, size, counter):
        assert relpath.startswith("./data/") and relpath.endswith(".parquet"), relpath
        self.url = BASE + relpath[2:]
        assert self.url.startswith(BASE)
        self.size = size
        self.counter = counter
        self.n_requests = 0
        self.bytes = 0

    def _session(self):
        s = getattr(self._tls, "s", None)
        if s is None:
            import requests
            s = requests.Session()
            s.headers["User-Agent"] = UA
            self._tls.s = s
        return s

    def get(self, start, end):
        """bytes [start, end) (end exclusive)."""
        assert 0 <= start < end <= self.size
        self.counter.check(end - start)
        wait = 5
        for attempt in range(8):
            try:
                r = self._session().get(self.url, headers={"Range": f"bytes={start}-{end - 1}"}, timeout=120)
                if r.status_code == 206:
                    b = r.content
                    self.n_requests += 1
                    self.bytes += len(b)
                    self.counter.add(len(b))
                    if len(b) != end - start:
                        raise IOError(f"short range: {len(b)} != {end - start}")
                    return b
                if r.status_code == 200:
                    raise IOError("server ignored the Range header (200); refusing a whole-file read")
                raise IOError(f"HTTP {r.status_code}")
            except CapReached:
                raise
            except Exception as exc:  # back off and retry
                if attempt == 7:
                    raise
                time.sleep(wait)
                wait = min(wait * 2, 300)


class LocalSource:
    """Same interface on a local file (offline tests B1)."""

    def __init__(self, path, counter):
        self.path = path
        self.size = os.path.getsize(path)
        self.counter = counter
        self.n_requests = 0
        self.bytes = 0

    def get(self, start, end):
        assert 0 <= start < end <= self.size
        with open(self.path, "rb") as f:
            f.seek(start)
            b = f.read(end - start)
        self.n_requests += 1
        self.bytes += len(b)
        self.counter.add(len(b))
        return b


class CachedRangeFile(io.RawIOBase):
    """Seekable read-only file over a range source: reads hit prefetched segments; a miss fetches exactly the
    requested range (counted as a miss)."""

    def __init__(self, src):
        self.src = src
        self.pos = 0
        self.segs = {}  # start -> bytes
        self.misses = 0

    def readable(self):
        return True

    def seekable(self):
        return True

    def tell(self):
        return self.pos

    def seek(self, off, whence=0):
        self.pos = off if whence == 0 else (self.pos + off if whence == 1 else self.src.size + off)
        return self.pos

    def size(self):
        return self.src.size

    def put(self, start, data):
        self.segs[start] = data

    def drop(self, keep=()):
        self.segs = {k: v for k, v in self.segs.items() if k in keep}

    def read(self, n=-1):
        if n is None or n < 0:
            n = self.src.size - self.pos
        n = min(n, self.src.size - self.pos)
        if n <= 0:
            return b""
        a, b = self.pos, self.pos + n
        for s, d in self.segs.items():
            if s <= a and b <= s + len(d):
                self.pos = b
                return d[a - s:b - s]
        self.misses += 1
        d = self.src.get(a, b)
        self.segs[a] = d
        self.pos = b
        return d

    def readinto(self, buf):
        d = self.read(len(buf))
        buf[:len(d)] = d
        return len(d)


def chunk_range(colmeta):
    start = colmeta.data_page_offset
    if colmeta.has_dictionary_page and colmeta.dictionary_page_offset is not None:
        start = min(start, colmeta.dictionary_page_offset)
    return start, start + colmeta.total_compressed_size


class RemoteParquet:
    """Footer + projected column chunks per row group."""

    def __init__(self, src):
        self.src = src
        self.f = CachedRangeFile(src)
        tail = min(src.size, 1 << 17)
        t0 = src.size - tail
        self.f.put(t0, src.get(t0, src.size))
        import struct
        flen = struct.unpack("<i", self.f.segs[t0][-8:-4])[0]
        if self.f.segs[t0][-4:] != b"PAR1":
            raise IOError("not a Parquet file (no PAR1 trailer)")
        if flen + 8 > tail:
            s0 = src.size - flen - 8
            self.f.put(s0, src.get(s0, t0) + self.f.segs.pop(t0))
            t0 = s0
        footer = self.f.segs[t0][-(flen + 8):]
        self.footer_sha256 = hashlib.sha256(footer).hexdigest()
        self.footer_start = t0
        self.pf = pq.ParquetFile(self.f, pre_buffer=False)
        self.md = self.pf.metadata
        self.schema = self.pf.schema_arrow
        self.names = [self.md.schema.column(i).path for i in range(self.md.num_columns)]

    def rg_stats(self, name):
        i = self.names.index(name)
        out = []
        for g in range(self.md.num_row_groups):
            c = self.md.row_group(g).column(i)
            st = c.statistics
            out.append(dict(rows=self.md.row_group(g).num_rows,
                            min=(st.min if st is not None and st.has_min_max else None),
                            max=(st.max if st is not None and st.has_min_max else None),
                            nulls=(st.null_count if st is not None and st.has_null_count else None)))
        return out

    def prefetch(self, g, cols, gap=1 << 16):
        """Fetch the column chunks of `cols` in row group g, coalescing ranges closer than `gap` bytes.
        Returns {col: sha256 of its chunk bytes}."""
        rg = self.md.row_group(g)
        rngs = sorted((chunk_range(rg.column(self.names.index(c))), c) for c in cols)
        merged = []
        for (a, b), c in rngs:
            if merged and a - merged[-1][1] <= gap:
                merged[-1][1] = max(merged[-1][1], b)
                merged[-1][2].append((a, b, c))
            else:
                merged.append([a, b, [(a, b, c)]])
        hashes = {}
        for a, b, parts in merged:
            d = self.src.get(a, b)
            self.f.put(a, d)
            for x, y, c in parts:
                hashes[c] = hashlib.sha256(d[x - a:y - a]).hexdigest()
        return hashes

    def read_columns(self, g, cols):
        """Prefetch then decode row group g, columns cols. Returns (pyarrow Table, sha256 map)."""
        h = self.f.misses
        hashes = self.prefetch(g, cols)
        t = self.pf.read_row_group(g, columns=list(cols))
        self.f.drop(keep=(self.footer_start,))
        self.last_misses = self.f.misses - h
        return t, hashes

    def selected_row_groups(self):
        gs = list(range(self.md.num_row_groups))
        if MUTATE == "1":           # twin T1: drop the last selected row group
            gs = gs[:-1]
        return gs
