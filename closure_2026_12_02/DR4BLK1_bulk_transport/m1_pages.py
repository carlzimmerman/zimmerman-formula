#!/usr/bin/env python3
"""DR4BLK1 M1 page reader: the Parquet offset index (written by parquet-mr into every bulk file) locates the data pages
that hold given rows, so only those pages of a column chunk are fetched. Used after stage 1 (the identifier column read
whole, row indices known) for the other columns, to keep GaiaSource within the 70 GB cap.

Decodes only what the bulk files use for these columns: flat OPTIONAL INT64 / DOUBLE / FLOAT, PLAIN values,
RLE / bit-packed definition levels (max level 1), data page v1 or v2, ZSTD / SNAPPY / GZIP / uncompressed via pyarrow's
codecs. Anything else raises (the caller then reads the whole chunk). Checked against whole-chunk reads in
m1_pages_audit.py. Transport only. kappa = 1/2 FITTED; footings never pooled; not theory closed.
"""
import sys
sys.dont_write_bytecode = True
import struct
import numpy as np
import pyarrow as pa


# ---------------------------------------------------------------- thrift compact protocol (read only)
class TC:
    def __init__(self, b, pos=0): self.b, self.p = memoryview(b), pos

    def byte(self):
        v = self.b[self.p]; self.p += 1; return v

    def varint(self):
        r = s = 0
        while True:
            x = self.byte(); r |= (x & 0x7F) << s; s += 7
            if not x & 0x80: return r

    def zz(self):
        v = self.varint(); return (v >> 1) ^ -(v & 1)

    def value(self, t):
        if t in (1, 2): return t == 1                       # bool encoded in the type
        if t == 3: v = self.b[self.p]; self.p += 1; return v - 256 if v > 127 else v
        if t in (4, 5, 6): return self.zz()
        if t == 7: v = struct.unpack_from("<d", self.b, self.p)[0]; self.p += 8; return v
        if t == 8: n = self.varint(); v = bytes(self.b[self.p:self.p + n]); self.p += n; return v
        if t in (9, 10):
            h = self.byte(); n = h >> 4; et = h & 0x0F
            if n == 15: n = self.varint()
            if et in (1, 2): return [self.byte() == 1 for _ in range(n)]
            return [self.value(et) for _ in range(n)]
        if t == 11:
            h = self.byte(); n = self.varint() if h else 0
            if n:
                kv = self.byte(); return {self.value(kv >> 4): self.value(kv & 0x0F) for _ in range(n)}
            return {}
        if t == 12: return self.struct()
        raise ValueError(f"thrift type {t}")

    def struct(self):
        out, last = {}, 0
        while True:
            h = self.byte()
            if h == 0: return out
            d, t = h >> 4, h & 0x0F
            fid = last + d if d else self.zz()
            last = fid
            out[fid] = self.value(t)


def footer_offset_indexes(fb):
    """From footer bytes (length + magic at the end): per row group, per column, (offset_index_offset, length)."""
    n = struct.unpack("<I", fb[-8:-4])[0]
    fm = TC(fb[len(fb) - 8 - n:len(fb) - 8]).struct()
    out = []
    for rg in fm[4]:
        out.append([(c.get(4), c.get(5)) for c in rg[1]])
    return out


def parse_offset_index(b):
    """OffsetIndex -> list of (offset, compressed_page_size, first_row_index)."""
    oi = TC(b).struct()
    return [(p[1], p[2], p[3]) for p in oi[1]]


# ---------------------------------------------------------------- page decoding
CODECS = {0: None, 1: "snappy", 2: "gzip", 6: "zstd"}
NPT = {"INT64": "<i8", "DOUBLE": "<f8", "FLOAT": "<f4"}
PAT = {"INT64": pa.int64(), "DOUBLE": pa.float64(), "FLOAT": pa.float32()}


def rle_bp_1bit(buf, n):
    """RLE / bit-packed hybrid, bit width 1, n values."""
    out = np.empty(n, np.uint8); i = 0; t = TC(buf)
    while i < n:
        h = t.varint()
        if h & 1:
            ng = h >> 1; nb = ng                     # ng groups of 8 values, 1 byte each at width 1
            bits = np.unpackbits(np.frombuffer(bytes(t.b[t.p:t.p + nb]), np.uint8), bitorder="little")
            t.p += nb; k = min(len(bits), n - i); out[i:i + k] = bits[:k]; i += k
        else:
            run = h >> 1; v = t.byte(); k = min(run, n - i); out[i:i + k] = v; i += k
    return out


def decode_page(raw, codec, ptype, uncompressed_hint=None):
    """raw = page header + page body. Returns (values ndarray, valid mask ndarray) for the page's rows."""
    t = TC(raw); ph = t.struct(); body = bytes(raw[t.p:])
    typ, usize, csize = ph[1], ph[2], ph[3]
    if len(body) != csize: raise ValueError(f"page body {len(body)} != compressed size {csize}")
    cname = CODECS.get(codec, "x")
    if cname == "x": raise ValueError(f"codec {codec}")
    if typ == 0:                                     # DATA_PAGE v1
        dh = ph[5]; n = dh[1]
        if dh[2] != 0: raise ValueError(f"encoding {dh[2]} not PLAIN")
        data = body if cname is None else pa.Codec(cname).decompress(body, decompressed_size=usize).to_pybytes()
        ln = struct.unpack_from("<I", data, 0)[0]
        valid = rle_bp_1bit(data[4:4 + ln], n).astype(bool)
        vals = data[4 + ln:]
    elif typ == 3:                                   # DATA_PAGE v2
        dh = ph[8]; n = dh[1]; dl = dh[5]; rl = dh[6]; comp = dh.get(7, True)
        if dh[4] != 0: raise ValueError(f"encoding {dh[4]} not PLAIN")
        valid = rle_bp_1bit(body[rl:rl + dl], n).astype(bool) if dl else np.ones(n, bool)
        rest = body[rl + dl:]
        vals = rest if (cname is None or not comp) else pa.Codec(cname).decompress(rest, decompressed_size=usize - rl - dl).to_pybytes()
    else:
        raise ValueError(f"page type {typ}")
    nv = int(valid.sum())
    v = np.frombuffer(vals, NPT[ptype], count=nv)
    full = np.zeros(n, NPT[ptype]); full[valid] = v
    return full, valid


def read_rows_by_pages(net, url, size, md, fb, rg, columns, rows):
    """Values of `columns` at row indices `rows` (sorted) of row group rg, fetching only the pages holding them.
    Returns ({col: pyarrow array}, bytes fetched)."""
    rows = np.asarray(rows, np.int64)
    names = [md.schema.column(i).path for i in range(md.num_columns)]
    oix = footer_offset_indexes(fb)[rg]
    nrows = md.row_group(rg).num_rows
    out, nbytes = {}, 0
    # fetch all needed offset indexes in one range (they sit together before the footer)
    js = [names.index(c) for c in columns]
    lo = min(oix[j][0] for j in js); hi = max(oix[j][0] + oix[j][1] for j in js)
    blob = net.range(url, lo, hi, size); nbytes += hi - lo
    for c, j in zip(columns, js):
        cc = md.row_group(rg).column(j)
        if md.schema.column(j).max_repetition_level != 0 or md.schema.column(j).max_definition_level > 1:
            raise ValueError(f"{c}: not a flat optional column")
        ptype = cc.physical_type
        if ptype not in NPT: raise ValueError(f"{c}: type {ptype}")
        codec = {"UNCOMPRESSED": 0, "SNAPPY": 1, "GZIP": 2, "ZSTD": 6}[cc.compression]
        pages = parse_offset_index(bytes(blob[oix[j][0] - lo: oix[j][0] - lo + oix[j][1]]))
        firsts = np.array([p[2] for p in pages] + [nrows], np.int64)
        pidx = np.searchsorted(firsts, rows, side="right") - 1
        need = sorted(set(pidx.tolist()))
        # coalesce adjacent needed pages into single ranges
        groups, cur = [], [need[0]]
        for k in need[1:]:
            if k == cur[-1] + 1 and pages[cur[-1]][0] + pages[cur[-1]][1] == pages[k][0]: cur.append(k)
            else: groups.append(cur); cur = [k]
        groups.append(cur)
        vals = np.zeros(len(rows), NPT[ptype]); valid = np.zeros(len(rows), bool)
        for g in groups:
            a = pages[g[0]][0]; b = pages[g[-1]][0] + pages[g[-1]][1]
            buf = net.range(url, a, b, size); nbytes += b - a
            for k in g:
                p0 = pages[k][0] - a
                v, ok = decode_page(memoryview(buf)[p0:p0 + pages[k][1]], codec, ptype)
                if len(v) != firsts[k + 1] - firsts[k]: raise ValueError(f"{c}: page {k} holds {len(v)} values, offset index says {firsts[k + 1] - firsts[k]}")
                sel = pidx == k
                loc = rows[sel] - firsts[k]
                vals[sel] = v[loc]; valid[sel] = ok[loc]
        out[c] = pa.array(vals, PAT[ptype], mask=~valid)
    return out, nbytes
