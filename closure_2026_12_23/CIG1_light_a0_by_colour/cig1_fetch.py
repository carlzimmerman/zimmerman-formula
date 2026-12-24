"""CIG1 step 0, NOT RUN before Carl's yes: DESI DR1's CIGALE star masses (7.3 GB) read as a stream; only the galaxies of our group catalogue and eleven columns are kept, the big file never lies on disk.
python3 -W ignore -B cig1_fetch.py [SOURCE] --yes      SOURCE: the web address (default) or a local FITS file of the same layout (for tests, see cig1_fetch_test.py)
Size, table layout and sha256 of the whole stream must be right, or it stops with an error and leaves no output. A broken connection is taken up again at the same byte; a stopped program starts from the beginning (nothing half-done is left behind)."""
import os, sys, argparse, hashlib, re, shutil, time, urllib.request
import numpy as np
from astropy.io import fits
HERE = os.path.dirname(os.path.abspath(__file__)); EXT = os.path.join(os.path.dirname(os.path.dirname(HERE)), "_external_data")
URL = "https://data.desi.lbl.gov/public/dr1/vac/dr1/cigale/iron/v1.2/IronPhysProp_v1.2.fits"
SIZE, SHA, ROWS, WIDTH, NCOL = 7322716800, "8752fe4e5ce357472fb22e38bc2c8a235efabf311e3e593520ced786eded2cc9", 17149172, 427, 69
KEEP = ("TARGETID", "SURVEY", "PROGRAM", "Z", "CHI2", "LOGM", "LOGM_ERR", "LOGSFR", "LOGSFR_ERR", "FLAG_MASSPDF", "FLAG_SFRPDF")
CATALOGUE = os.path.join(EXT, "wfi10", "ML", "bgs-groups-dr1-v1.0.fits"); OUT = os.path.join(EXT, "cig1", "cigale_ours.fits")
CODE = {"L": ("S", 1), "B": ("u1", 1), "I": (">i2", 2), "J": (">i4", 4), "K": (">i8", 8), "E": (">f4", 4), "D": (">f8", 8), "A": ("S", 1)}

class Wrong(Exception): pass

def open_at(src, at):
    """(readable, bytes still to come or None) from byte `at` on"""
    if not src.startswith("http"):
        f = open(src, "rb"); f.seek(at); return f, os.path.getsize(src) - at
    q = urllib.request.Request(src, headers={"User-Agent": "python-urllib", **({"Range": f"bytes={at}-"} if at else {})}); r = urllib.request.urlopen(q, timeout=120)
    if at and (r.status != 206 or not r.headers.get("Content-Range", "").startswith(f"bytes {at}-")): r.close(); raise Wrong("the server does not take up a broken download; start again")
    n = r.headers.get("Content-Length"); return r, None if n is None else int(n)

class Stream:
    """bytes in order, counted and hashed; reconnects at the same byte"""
    def __init__(s, src, size, opener=open_at, tries=20, wait=10.):
        s.src, s.size, s.open, s.tries, s.wait = src, size, opener, tries, wait; s.at, s.h, s.f, s.again = 0, hashlib.sha256(), None, 0; s.connect()
    def connect(s):
        s.f, left = s.open(s.src, s.at)
        if left is not None and s.at + left != s.size: raise Wrong(f"size {s.at + left:,} is not the expected {s.size:,}")
    def read(s, n):
        """exactly n bytes, fewer only at the end of the file"""
        o = bytearray(); bad = 0
        while len(o) < n:
            try: b = s.f.read(min(n - len(o), 1 << 22)); err = None if b or s.at >= s.size else "ended early"
            except OSError as e: b, err = b"", e
            except Exception as e:
                if type(e).__name__ != "IncompleteRead": raise
                b, err = e.partial, None if e.partial else e
            if b: o += b; s.at += len(b); s.h.update(b); bad = 0; continue
            if err is None: break
            while True:
                bad += 1; s.again += 1
                if bad > s.tries: raise Wrong(f"connection lost at byte {s.at:,} and not restored: {err}")
                time.sleep(s.wait)
                try: s.f.close(); s.connect(); break
                except OSError as e: err = e
        return bytes(o)

def header(st):
    b = b""
    while True:
        q = st.read(2880)
        if len(q) != 2880: raise Wrong("file ends inside a header")
        b += q
        if any(q[i:i + 80].rstrip() == b"END" for i in range(0, 2880, 80)): return fits.Header.fromstring(b.decode("ascii"))

def layout(h, rows, width, ncol):
    if h.get("XTENSION", "").strip() != "BINTABLE" or h["NAXIS1"] != width or h["NAXIS2"] != rows or h["TFIELDS"] != ncol or h.get("PCOUNT", 0): raise Wrong(f"table is {h.get('NAXIS2')} rows of {h.get('NAXIS1')} bytes in {h.get('TFIELDS')} columns, expected {rows} of {width} in {ncol}")
    names, forms, off, at = [], [], [], 0
    for i in range(1, ncol + 1):
        n, f = h[f"TTYPE{i}"].strip(), h[f"TFORM{i}"].strip(); m = re.fullmatch(r"(\d*)([A-Z]).*", f)
        if not m or m[2] not in CODE: raise Wrong(f"column {n}: format {f} not known here")
        r = int(m[1] or 1); c, w = CODE[m[2]]
        if n in KEEP:
            if (h.get(f"TSCAL{i}", 1) != 1) or h.get(f"TZERO{i}", 0) != 0: raise Wrong(f"column {n} is stored scaled")
            if m[2] != "A" and r != 1: raise Wrong(f"column {n} holds {r} numbers per row")
            names.append(n); forms.append(f"S{r}" if m[2] == "A" else c); off.append(at)
        at += r * w
    if at != width or sorted(names) != sorted(KEEP): raise Wrong(f"columns add up to {at} bytes; found {names}")
    return np.dtype(dict(names=names, formats=forms, offsets=off, itemsize=width))

def fetch(src=URL, out=OUT, catalogue=CATALOGUE, size=SIZE, sha=SHA, rows=ROWS, width=WIDTH, ncol=NCOL, opener=open_at, chunk=1 << 26, wait=10., say=print):
    part = out + ".part"; T = time.time()
    try:
        ids = np.sort(np.array(fits.getdata(catalogue, 1)["TARGETID"]).astype("i8")); st = Stream(src, size, opener, wait=wait); h = header(st)
        if h.get("NAXIS", 0): raise Wrong("the first part of the file is not empty")
        h = header(st); dt = layout(h, rows, width, ncol); got, done, n = [], 0, chunk // width; flat = np.dtype([(k, dt.fields[k][0]) for k in KEEP]); told = 0
        while done < rows:
            m = min(n, rows - done); b = st.read(m * width)
            if len(b) != m * width: raise Wrong("file ends inside the table")
            a = np.frombuffer(b, dt); t = a["TARGETID"].astype("i8"); i = np.minimum(np.searchsorted(ids, t), len(ids) - 1); a = a[ids[i] == t]; g = np.empty(len(a), flat)
            for k in KEEP: g[k] = a[k]
            got.append(g); done += m
            if time.time() - told > 60: told = time.time(); say(f"{done:,} of {rows:,} rows, {sum(map(len, got)):,} kept, {time.time() - T:.0f} s")
        while st.read(1 << 22): pass
        if st.at != size: raise Wrong(f"size {st.at:,} is not the expected {size:,}")
        if st.h.hexdigest() != sha: raise Wrong(f"sha256 {st.h.hexdigest()} is not the expected {sha}")
        g = np.concatenate(got); hd = fits.Header(); hd["SRCSIZE"] = size; hd["SRCSHA"] = sha; hd["SRCROWS"] = rows; hd["STANDIN"] = False; hd["COMMENT"] = "rows of the CIGALE catalogue whose TARGETID is in the group catalogue; values as published"
        fits.BinTableHDU(g, hd).writeto(part, overwrite=True); os.replace(part, out); say(f"sha256 right; {len(g):,} rows kept for {len(np.unique(g['TARGETID'])):,} of {len(ids):,} galaxies; connection taken up again {st.again} times; {time.time() - T:.0f} s"); return len(g)
    except BaseException:
        for f in (part, out):
            if os.path.exists(f): os.remove(f)
        raise

if __name__ == "__main__":
    p = argparse.ArgumentParser(); p.add_argument("source", nargs="?", default=URL); p.add_argument("--out", default=OUT); p.add_argument("--yes", action="store_true", help="Carl has said yes to this download"); a = p.parse_args()
    if a.source.startswith("http") and not a.yes: sys.exit("not run: 7.3 GB from the network needs Carl's yes (--yes)")
    if os.path.exists(a.out): sys.exit("output is already there; move it away first")
    os.makedirs(os.path.dirname(os.path.abspath(a.out)), exist_ok=True)
    if shutil.disk_usage(os.path.dirname(os.path.abspath(a.out))).free < 2e9: sys.exit("less than 2 GB free")
    try: fetch(a.source, a.out)
    except Wrong as e: sys.exit(f"STOPPED, output deleted: {e}")
