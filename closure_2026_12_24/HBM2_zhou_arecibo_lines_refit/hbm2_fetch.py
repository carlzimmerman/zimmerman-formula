"""HBM2 fetch: ALFALFA spectrum on NED (addresses built directly, D1) for Zhou's 45 UDG-ALFALFA rows. Nothing else. Resumable, throttled."""
import urllib.error, os, re, json, time, hashlib, urllib.request, urllib.parse
H = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(H, "..", "..")); O = os.path.join(REPO, "_external_data", "hbm2"); os.makedirs(O + "/search", exist_ok=True)
T = os.path.join(REPO, "closure_2026_12_18/ZUD1_zhou_udg_independent_sample/raw/iop/apjae99dct2_mrt.txt"); P = os.path.join(H, "hbm2_manifest.json"); MAN = json.load(open(P)) if os.path.exists(P) else {}
def get(u, p):
    if os.path.exists(p) and os.path.getsize(p): return True
    for k in range(3):
        try:
            with urllib.request.urlopen(urllib.request.Request(u, headers={"User-Agent": "astro-research-client"}), timeout=60) as r: b = r.read(5_000_000)
            open(p, "wb").write(b); MAN[os.path.relpath(p, O)] = dict(url=u, bytes=len(b), sha256=hashlib.sha256(b).hexdigest()); json.dump(MAN, open(P, "w"), indent=0); time.sleep(.7); return True
        except Exception as e: print("  retry", u[-70:], str(e)[:60], flush=True); time.sleep(4 + 4 * k)
    return False
import glob
K = {}
for f in glob.glob(os.path.join(REPO, "closure_2026_12_09/RAW10_g10c_raw_hi/raw/manifest*.json")):
    for v in json.load(open(f)).values():
        m = re.search(r"49H/(\d+)/([A-Z]+)_0*(\d+):S", v["url"])
        if m: K.setdefault(int(m.group(1)), []).append(int(m.group(3)))
def exists(u):
    try:
        with urllib.request.urlopen(urllib.request.Request(u, headers={"User-Agent": "astro-research-client"}, method="HEAD"), timeout=30) as r: return r.status == 200
    except urllib.error.HTTPError as e:
        if e.code == 404: return False
        raise
n = 0; tried = 0
for l in open(T):
    if not l.startswith("SMDG") or l[19:30].strip() != "UDG-ALFALFA": continue
    a = int(l[31:42]); sp = f"{O}/{a}.fits.gz"
    if os.path.exists(sp): n += 1; continue
    nm = f"UGC_{a:05d}" if a < 13000 else f"AGC_{a}"
    order = sorted(range(1, 31), key=lambda d: (min((abs(x - a) for x in K.get(d, [])), default=20000), d)); hit = None
    for d in order:
        u = f"https://ned.ipac.caltech.edu/spc1/2018/2018ApJ...861...49H/{d:02d}/{nm}:S:HI:hgk2018.fits.gz"; tried += 1
        if exists(u): hit = u; K.setdefault(d, []).append(a); break
        time.sleep(.3)
    if hit and get(hit, sp): n += 1; print(a, "folder", d, flush=True)
    else: print("NO SPECTRUM", a, flush=True)
print("spectra on disk", n, "addresses tried", tried, "bytes in all", sum(v["bytes"] for v in MAN.values()))
