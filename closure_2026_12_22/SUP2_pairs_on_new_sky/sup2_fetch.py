"""SUP2 step 0: DECADE's selected shapes round DESI's lone galaxies, from NOIRLab Astro Data Lab (table delve_dr3.decade_shear, anonymous), by HEALPix cell. Six columns: ra, dec, g1, g2, weight, distance bin. Resumable: a finished block is a file and is skipped. No signal is computed here. python3 -B sup2_fetch.py <threads> <block size> [order] (order = the list of sup2_order.py, addendum A3) -> _external_data/sup2/raw/<first cell>_<last cell>.npy, fetch.log. Stored as whole numbers: ra and dec times 1e5, shapes times 1e4, weight times 100, bin."""
import shutil; import os, sys, time, io, json, hashlib, threading, urllib.request, urllib.parse, urllib.error; import numpy as np; from concurrent.futures import ThreadPoolExecutor
HERE = os.path.dirname(os.path.abspath(__file__)); X = os.path.join(HERE, "..", "..", "_external_data"); W = os.path.join(X, "sup2"); RAW = os.path.join(W, "raw"); URL = "https://datalab.noirlab.edu/query/query"; NT = int(sys.argv[1]); BL = int(sys.argv[2]) if len(sys.argv) > 2 else 4; LK = threading.Lock(); T0 = time.time(); SC = np.array([1e5, 1e5, 1e4, 1e4, 1e2, 1]); st = dict(rows=0, bytes=0, done=0, fail=0)
COL = "round(ra::numeric,5) AS ra,round(dec::numeric,5) AS dec,round(mcal_g_1_noshear::numeric,4) AS g1,round(mcal_g_2_noshear::numeric,4) AS g2,round(mcal_w_noshear::numeric,2) AS w,mcal_sel_noshear AS b"; CUT = "mcal_sel_noshear>0 AND mcal_flags=0 AND flags_footprint=1 AND flags_foreground=0"
need = np.load(os.path.join(X, "sup1", "need.npy")); m = np.genfromtxt(os.path.join(X, "sup1", "map.csv"), delimiter=",", skip_header=1).astype(int); exp = np.zeros(12 * 64 ** 2); exp[m[:, 0]] = m[:, 1] * 1000.
def log(s):
    with LK: print(s, flush=True); open(os.path.join(W, "fetch.log"), "a").write(time.strftime("%H:%M:%S ") + s + "\n")
def blocks():
    """runs of wanted cells inside one parent block of BL cells (BL = 4: a cell of NSIDE 32); a gap splits a run"""
    o = []
    for p in np.unique(need // BL):
        c = need[need // BL == p]; o += [(int(r[0]), int(r[-1])) for r in np.split(c, np.flatnonzero(np.diff(c) > 1) + 1)]
    return o
DOOR = {"query": 0., "tap": 0.}; BAD = {"query": 0, "tap": 0}                     # when each of the two public doors may be tried again
def ask(a, z):
    """the query service, or the TAP service when the first is down or full; the same rows (checked on one cell)"""
    q = f"FROM delve_dr3.decade_shear WHERE nest4096 BETWEEN {a * 4096} AND {z * 4096 + 4095} AND {CUT}"
    while True:
        t = time.time(); d = "query" if DOOR["query"] <= t else "tap" if BAD["query"] >= 3 and DOOR["tap"] <= t else None      # the slow door only after three failures in a row
        if d is None: time.sleep(2); continue
        try:
            if d == "query": r = urllib.request.urlopen(urllib.request.Request(URL + "?" + urllib.parse.urlencode(dict(sql=f"SELECT {COL} {q}", ofmt="csv")) + "&async=False", headers={"X-DL-AuthToken": "anonymous.0.0.anon_access", "X-DL-TimeoutRequest": "280"}), timeout=300).read()
            else: r = urllib.request.urlopen("https://datalab.noirlab.edu/tap/sync?" + urllib.parse.urlencode(dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", MAXREC=5000000, QUERY=f"SELECT ra,dec,mcal_g_1_noshear AS g1,mcal_g_2_noshear AS g2,mcal_w_noshear AS w,mcal_sel_noshear AS b {q}")), timeout=300).read()
            if r.startswith(b"ra,dec,g1,g2,w,b"): BAD[d] = 0; return d, r
            raise ValueError(r[:300].decode("utf8", "replace").replace("\n", " ")[-150:])
        except Exception as x:
            m = x.read()[:120] if isinstance(x, urllib.error.HTTPError) else str(x)[:150]; BAD[d] += 1; DOOR[d] = time.time() + min(60, 10 * 2 ** (BAD[d] - 1)); log(f"{a}_{z} {d}: {type(x).__name__} {getattr(x, 'code', '')} {m!r}")
def get(b):
    a, z = b; f = os.path.join(RAW, f"{a}_{z}.npy")
    if os.path.exists(f): return
    for w in range(61):                              # swap comes and goes: wait for room, up to an hour
        if shutil.disk_usage(RAW).free > 4e9: break
        if w % 10 == 0: log('DISK below 4 GB free, waiting')
        time.sleep(60)
    else: log('DISK still full, stopped'); os._exit(3)
    for k in range(4):
        t = time.time(); door, r = ask(a, z); d = np.loadtxt(io.BytesIO(r), delimiter=",", skiprows=1, ndmin=2) if r.count(b"\n") > 1 else np.zeros((0, 6)); e = exp[a:z + 1].sum()
        if not (r.endswith(b"\n") and abs(len(d) - e) < 6 * np.sqrt(1000 * max(e, 3000)) + .05 * e): log(f"{a}_{z} {door}: {len(d)} rows against {e:.0f} expected, asked again"); time.sleep(20); continue
        np.save(f + ".tmp.npy", np.round(d * SC).astype("i4"));                 # whole numbers: half the disk, nothing lost os.replace(f + ".tmp.npy", f)
        with LK: st["rows"] += len(d); st["bytes"] += len(r); st["done"] += 1; n = st["done"]
        log(f"{a}_{z} {door} rows {len(d)} (expected {e:.0f}) {len(r)} B {time.time() - t:.0f} s sha256 {hashlib.sha256(r).hexdigest()[:16]} | {n} blocks, {st['rows'] / 1e6:.2f} M rows, {time.time() - T0:.0f} s"); return
    with LK: st["fail"] += 1
    log(f"{a}_{z} GIVEN UP")
if __name__ == "__main__":
    B = blocks(); os.makedirs(RAW, exist_ok=True); rng = np.random.default_rng(2); B = [B[i] for i in rng.permutation(len(B))] if "order" not in sys.argv else [tuple(map(int, b)) for b in np.load(os.path.join(W, "order.npy"))]; have = lambda a, z: os.path.exists(os.path.join(RAW, f"{a}_{z}.npy")); left = [b for b in B if not have(*b) and not all(have(c, c) for c in range(b[0], b[1] + 1))]; log(f"{len(B)} blocks, {sum(exp[a:z + 1].sum() for a, z in B) / 1e6:.1f} M rows expected; {len(left)} blocks to fetch, {NT} at a time")
    with ThreadPoolExecutor(NT) as ex: list(ex.map(get, left))
    log(f"END: {st}")
