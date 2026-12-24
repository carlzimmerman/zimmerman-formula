"""CIG1: cig1_fetch.py tried on a small made-up local file of the same layout (69 columns, 427 bytes a row). No network. python3 -W ignore -B cig1_fetch_test.py -> cig1_fetch_test.out"""
import os, sys, hashlib, tempfile, subprocess; sys.dont_write_bytecode = True
import numpy as np; from astropy.io import fits; import cig1_fetch as F
OUT = []; bad = 0
def ck(ok, s):
    global bad; bad += not ok; t = ("PASS " if ok else "FAIL ") + s; print(t); OUT.append(t)
D = tempfile.mkdtemp(prefix="fetchtest_", dir=os.path.join(F.EXT, "cig1")); J = lambda n: os.path.join(D, n); g = np.random.default_rng(1); N = 50000
form = dict(TARGETID=">i8", SURVEY="S7", PROGRAM="S8", FLAG_MASSPDF=">f8", FLAG_SFRPDF=">f8", Z=">f8", CHI2=">f8", LOGM=">f8", LOGM_ERR=">f8", LOGSFR=">f8", LOGSFR_ERR=">f8")
nf = 58; left = 427 - sum(np.dtype(v).itemsize for v in form.values()); w = [8] * ((left - 4 * nf) // 4) + [4] * (nf - (left - 4 * nf) // 4)             # the other 58 columns fill the row up
names = [f"X{i}" for i in range(nf)]; dt = [(n, ">f8" if q == 8 else ">f4") for n, q in zip(names, w)]; keep = list(form.items()); dt = [keep[0]] + dt[:20] + keep[1:6] + dt[20:41] + keep[6:] + dt[41:]; a = np.zeros(N, dt)
for n, f in dt: a[n] = g.normal(size=N) if ">f" in f else a[n]
a["TARGETID"] = g.permutation(np.arange(N) + 39627380670601556); a["TARGETID"][100:200] = a["TARGETID"][:100]; a["SURVEY"] = g.choice([b"main", b"sv1", b"special"], N); a["PROGRAM"] = g.choice([b"bright", b"dark"], N); a["LOGM"][5] = np.nan
fits.BinTableHDU(a).writeto(J("src.fits")); ids = np.r_[a["TARGETID"][:3000], np.arange(500) + 7]; fits.BinTableHDU(np.rec.array([ids], names="TARGETID")).writeto(J("cat.fits"))
b = open(J("src.fits"), "rb").read(); kw = dict(catalogue=J("cat.fits"), size=len(b), sha=hashlib.sha256(b).hexdigest(), rows=N, chunk=1 << 20, wait=0., say=lambda *_: None)
ck(a.dtype.itemsize == 427 and len(dt) == 69 and len(b) % 2880 == 0, f"made-up file: {len(dt)} columns, {a.dtype.itemsize} bytes a row, {N:,} rows, {len(b):,} bytes")
def same(p):
    t = fits.open(p)[1]; m = np.isin(a["TARGETID"], ids); return len(t.data) == m.sum() and tuple(t.columns.names) == F.KEEP and all(np.array_equal(np.char.strip(np.asarray(t.data[k]).astype(str)), np.char.strip(a[k][m].astype(str))) if a[k].dtype.kind == "S" else np.array_equal(t.data[k], a[k][m], equal_nan=True) for k in F.KEEP) and t.header["SRCSHA"] == kw["sha"]
n = F.fetch(J("src.fits"), J("o1.fits"), **kw); ck(same(J("o1.fits")), f"right file: {n:,} rows kept (100 galaxies twice), every value of the eleven columns the same")
class Drop:                       # breaks off after some bytes, now by an error, now by an early end
    c = 0
    def __init__(s, src, at): s.f = open(src, "rb"); s.f.seek(at); s.left = 3_000_001; Drop.c += 1; s.k = Drop.c
    def read(s, m):
        if s.left <= 0:
            if s.k % 2: raise ConnectionResetError("made-up break")
            return b""
        x = s.f.read(min(m, s.left)); s.left -= len(x); return x
    def close(s): s.f.close()
F.fetch(J("src.fits"), J("o2.fits"), opener=lambda s, at: (Drop(s, at), len(b) - at), **kw); ck(same(J("o2.fits")) and Drop.c > 5, f"connection broken {Drop.c - 1} times: taken up at the same byte, same result")
def fails(lab, name, src="src.fits", **o):
    p = J(name); msg = ""
    try: F.fetch(J(src), p, **{**kw, **o})
    except F.Wrong as e: msg = str(e)
    ck(bool(msg) and not os.path.exists(p) and not os.path.exists(p + ".part"), f"{lab}: stops, no output left ({msg[:70]})")
c = bytearray(b); c[len(b) // 2] ^= 1; open(J("bit.fits"), "wb").write(c); open(J("short.fits"), "wb").write(b[:-2880])
fails("one bit changed", "o3.fits", "bit.fits"); fails("file too short", "o4.fits", "short.fits"); fails("too short and size not told beforehand", "o5.fits", "short.fits", opener=lambda s, at: (F.open_at(s, at)[0], None)); fails("other number of rows", "o6.fits", rows=N - 1)
r = subprocess.run([sys.executable, "-W", "ignore", "-B", os.path.join(F.HERE, "cig1_fetch.py"), "--out", J("o7.fits")], capture_output=True, text=True); ck(r.returncode != 0 and "Carl's yes" in r.stderr, "started without --yes: refuses before any connection")
for f in os.listdir(D): os.remove(J(f))
os.rmdir(D); s = "ALL PASS" if not bad else f"{bad} FAIL"; print(s); open(os.path.join(F.HERE, "cig1_fetch_test.out"), "w").write("\n".join(["made-up local file only; the web part (urllib, taking up by Range) has not been tried", *OUT, s]) + "\n")
