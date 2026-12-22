"""KTG1 fetch: read the needed columns of a few random chunks of the mock catalogues of arXiv:2612.13932 over the web and keep only the tracer stars.
  python3 -B ktg1_fetch.py MANIFEST.json OUTDIR galaxy NCHUNKS        (dust-free, error-free view; nothing but the kept stars is written)
Kept: settled stars for test 2 (logTe < 3.88, M_G < 4.5, 6 < R < 10.4 kpc, |z| < 3), red (logTe < 3.72, logg < 3.5, M_G < 3) and young (logTe > 4.0, logg > 3.0, M_G < 1) stars within 27 kpc of the Sun's place, and one in 20 of all stars toward the centre for the frame check."""
import json, os, random, sys, time
import numpy as np, requests, fsspec, pyarrow.parquet as pq
man, out, gal = sys.argv[1:4]; N = int(sys.argv[4])
fs = sorted([f for f in json.load(open(man))["galaxies"][gal]["files"] if f["view"] == "none_none"], key=lambda f: f["chunk"])
pick = sorted(random.Random(20261222).sample(range(len(fs)), N)); COL = ["l", "b", "dist", "pmra", "pmdec", "radial_velocity", "logTe", "logg", "phot_g_mean_mag"]
def resolve(u):
    r = requests.get(u, headers={"Range": "bytes=0-0"}, stream=True, timeout=60); r.close(); assert r.status_code in (200, 206), r.status_code; return r.url
for i in pick:
    p = os.path.join(out, f"{gal}_{fs[i]['chunk']}.npz")
    if os.path.exists(p): continue
    for tr in range(4):
        try:
            t0 = time.time(); keep = []; n = 0
            with fsspec.filesystem("https").open(resolve(fs[i]["url"]), size=fs[i]["bytes"], block_size=4 << 20) as fh:
                pf = pq.ParquetFile(fh, pre_buffer=True); units = None
                for g in range(pf.metadata.num_row_groups):
                    t = pf.read_row_group(g, columns=COL, use_threads=False); a = {c: t[c].to_numpy() for c in COL}; d = a["dist"].astype(float); n += len(d)
                    if g == 0 and np.nanmedian(d) > 200: print("dist looks like pc", np.nanmedian(d))
                    if np.nanmedian(d) > 200: d = d / 1000
                    M = a["phot_g_mean_mag"] - 5 * np.log10(np.maximum(d, 1e-6) * 100); red = (a["logTe"] < 3.72) & (a["logg"] < 3.5) & (M < 3); yg = (a["logTe"] > 4.0) & (a["logg"] > 3.0) & (M < 1)
                    cen = (np.abs(d - 8.122) < 1.5) & (np.abs(a["b"]) < 10) & (np.minimum(a["l"], 360 - a["l"]) < 10) & (np.arange(len(d)) % 20 == 0); lr, br = np.radians(a["l"]), np.radians(a["b"]); X, Y = d * np.cos(br) * np.cos(lr) - 8.122, d * np.cos(br) * np.sin(lr); R = np.hypot(X, Y); old = (a["logTe"] < 3.88) & (M < 4.5) & (R > 6) & (R < 10.4) & (np.abs(d * np.sin(br)) < 3); red &= R > 5; yg &= R > 5; k = (red | yg | cen | old) & (d < 27)
                    keep.append(np.stack([a["l"][k], a["b"][k], d[k], a["pmra"][k], a["pmdec"][k], a["radial_velocity"][k], M[k], (red * 1 + yg * 2 + cen * 4 + old * 8)[k]]))
            q = np.concatenate(keep, 1); np.savez(p, q=q.astype(np.float32), rows=n); print(gal, fs[i]["chunk"], "rows", n, "kept", q.shape[1], "red", int(((q[7].astype(int) & 1) > 0).sum()), "young", int(((q[7].astype(int) & 2) > 0).sum()), "settled", int(((q[7].astype(int) & 8) > 0).sum()), f"{time.time() - t0:.0f} s", flush=True); break
        except Exception as e: print(gal, fs[i]["chunk"], "try", tr, type(e).__name__, str(e)[:120].split("http")[0], flush=True); time.sleep(5)
