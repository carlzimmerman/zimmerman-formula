"""TLT1 run (FROZEN_CRITERIA.md).  Usage: python3 -I -B tlt1_run.py data | mocks | k2
data : methods (a) and (b) on the 11 Gault+2021 cubes and the record's two AGC 114905 C+D cubes -> tlt1_data.json
mocks: calibration (11 x 35), K1 (36) and MUTATE M2 (12) mocks, two workers, checkpointed per mock -> tlt1_mocks.jsonl
k2   : RHC1's SPARC control (i) as RHC1, (ii) tilt and PA held at Iorio+2017, (iii) methods (a), (b) -> tlt1_k2.json
Machine rules: two workers; disk watchdog (pause < 15 GB free, resume > 20 GB); SIGTERM checkpoints and exits.
No network.  Adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled."""
import os, sys, json, math, time, signal, shutil, io, contextlib, zipfile, resource
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
MODE = sys.argv[1] if len(sys.argv) > 1 else "data"
sys.argv = [sys.argv[0]]                                  # rhc1_run reads flags from argv: keep it clean (FM v1)
import tlt1_methods as TM, tlt1_mock as MK
fm = TM.fm
import rhc1_run as RR
RHC1 = TM.RHC1
SETUPS = json.load(open(os.path.join(HERE, "tlt1_setups_fmx1.json")))
MEDIAN9 = ["AGC 114905", "AGC 122966", "AGC 219533", "AGC 229110", "AGC 238764", "AGC 248937", "AGC 248945", "AGC 334315", "AGC 749290"]
CD12 = os.path.join(REPO, "deepseek_push", "AGENTS_2026_12_10", "CUBE_CD", "work", "agc114905_CD12.cube.fits")
CDRAW = os.path.join(REPO, "deepseek_push", "AGENTS_2026_12_10", "RAW_CUBE", "work", "agc114905_CD.cube.fits")

def J(x):
    if isinstance(x, dict): return {k: J(v) for k, v in x.items() if k != "header"}
    if isinstance(x, (list, tuple)): return [J(v) for v in x]
    if isinstance(x, np.ndarray): return J(x.tolist())
    if isinstance(x, (np.floating, np.integer, np.bool_)): return x.item()
    if isinstance(x, float) and not math.isfinite(x): return None
    return x

def disk_watch():
    if shutil.disk_usage(HERE).free / 1e9 >= 15: return
    while shutil.disk_usage(HERE).free / 1e9 <= 20: time.sleep(60)

def rss_gb(): return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e9   # macOS: bytes

# ------------------------------------------------------------------------------------------------ data
def run_data():
    out = []
    cubes = [(s["name"], os.path.join(RHC1, s["cube"]), s["D"], "Gault+2021") for s in SETUPS]
    cubes += [("AGC 114905", CD12, 78.7, "record C+D (CUBE_CD, RHC1 K0 cube)"), ("AGC 114905", CDRAW, 78.7, "record C+D (RAW_CUBE)")]
    for name, path, D, src in cubes:
        disk_watch(); t = time.time(); c = fm.load_cube(path)
        a = TM.method_a(c); b = TM.method_b(c, D)
        out.append(dict(name=name, src=src, D=D, beam=list(c["beam"]), pix=c["pix"], a=a, b=b, secs=time.time() - t))
        print(f"{name:11s} [{src[:10]}] a: q_obs {a['q_obs']:.3f} +- {a['e_q']:.3f}; b: i {b['inc']:.1f} +- {b['e_inc']:.1f} (start {b['start']:.0f}; "
              + ", ".join(f"{r['start']:.0f}->{r['inc']:.1f}/{r['cost']:.0f}" for r in b["runs"]) + f"); {time.time() - t:.0f}s; rss {rss_gb():.2f} GB", flush=True)
    json.dump(J(out), open(os.path.join(HERE, "tlt1_data.json"), "w"), indent=1)

# ------------------------------------------------------------------------------------------------ mocks
def jobs():
    js = []
    for gi, s in enumerate(SETUPS):
        for k in range(35):
            js.append(dict(key=f"cal|{s['name']}|{k}", kind="cal", name=s["name"], i_true=float(10 * (1 + k // 5)), seed=20261210 + 1000 * gi + k, dlt=0.0))
    idx = 0
    for it in (12.0, 15.0, 22.0, 28.0):
        for n in MEDIAN9:
            js.append(dict(key=f"k1|{n}|{it:.0f}", kind="k1", name=n, i_true=it, seed=20269999 + idx, dlt=0.0)); idx += 1
    m = [(n, 20.0) for n in MEDIAN9] + [(n, 12.0) for n in MEDIAN9[:3]]
    for j, (n, it) in enumerate(m):
        js.append(dict(key=f"m2|{n}|{it:.0f}", kind="m2", name=n, i_true=it, seed=20268888 + j, dlt=-0.60))
    return js

def one_mock(jb):
    signal.signal(signal.SIGTERM, signal.SIG_DFL)
    fm.WORKERS = 1; disk_watch(); t = time.time()
    s = [x for x in SETUPS if x["name"] == jb["name"]][0]
    tpl = fm.load_cube(os.path.join(RHC1, s["cube"])); rng = np.random.default_rng(jb["seed"])
    pa = float(rng.uniform(0, 360)); z0 = float(rng.uniform(0.1, 0.5))
    c = MK.make_mock(rng, tpl, s["D"], s["Mst"], s["Rd"], s["MHI"], s["R_HI"] / 3.0, s["R_HI"], jb["i_true"], pa, 8.0, z0,
                     s["vsys"], s["rms"], dlt=jb["dlt"])
    r = dict(jb, pa=pa, z0=z0)
    try: r["a"] = TM.method_a(c)
    except Exception as ex: r["a"] = dict(q_obs=None, error=repr(ex)[:200])          # noqa: BLE001
    r["b"] = TM.method_b(c, s["D"])
    if jb["kind"] in ("k1", "m2"):
        try:
            fit, an, q = RR.fit_galaxy(c, s["D"], s["Mst"], s["Rd"])
            r["v1"] = dict(inc=float(fit["inc"]), Delta=an["Delta"], quality=q)
        except Exception as ex: r["v1"] = dict(inc=None, Delta=None, error=repr(ex)[:200])   # noqa: BLE001
    r["secs"] = time.time() - t; r["rss_gb"] = rss_gb()
    return J(r)

def run_mocks():
    from multiprocessing import Pool
    path = os.path.join(HERE, "tlt1_mocks.jsonl")
    done = set()
    if os.path.exists(path):
        for line in open(path):
            try: done.add(json.loads(line)["key"])
            except Exception: pass                                                   # noqa: BLE001 - torn last line
    todo = [j for j in jobs() if j["key"] not in done]
    print(f"mocks: {len(done)} done, {len(todo)} to run", flush=True)
    pool = Pool(int(os.environ.get('TLT1_WORKERS', '1')), maxtasksperchild=8)   # D2: one worker (peak RSS 2.2 GB each)
    def stop(*_):
        print("SIGTERM: checkpointed, exiting", flush=True); pool.terminate(); sys.exit(0)
    signal.signal(signal.SIGTERM, stop)
    with open(path, "a") as fh:
        for n, r in enumerate(pool.imap_unordered(one_mock, todo), 1):
            fh.write(json.dumps(r) + "\n"); fh.flush()
            if n % 10 == 0 or n == len(todo):
                print(f"  {n}/{len(todo)} {r['key']} i_true {r['i_true']:.0f} b {r['b']['inc']} {r['secs']:.0f}s rss {r['rss_gb']:.2f} GB", flush=True)
    pool.close(); pool.join()

# ------------------------------------------------------------------------------------------------ K2
def iorio(nm):
    z = zipfile.ZipFile(os.path.join(RHC1, "raw", "iorio", "finalrot.zip"))
    key = {"DDO154": "ddo154", "DDO168": "ddo168", "UGC05918": "ddo87"}[nm]
    txt = z.read(f"finalrot/{key}_onlinetab.txt").decode()
    i = float(txt.split("Mean Inclination:")[1].split()[0]); pa = float(txt.split("Mean PA:")[1].split()[0])
    return i, pa

def run_k2():
    with contextlib.redirect_stdout(io.StringIO()):
        sys.path.insert(0, os.path.join(REPO, "closure_2026_12_09", "LAW2_first_principles_search")); import law2_core as C
    DATA = C.LC["DATA"]; SP = C.LC["SP"]; rows = []
    lt = {"DDO154": "raw/lt/DDO154_NA_ICL001.FITS", "DDO168": "raw/lt/DDO168_NA_ICL001.FITS", "UGC05918": "raw/lt/DDO87_NA_ICL001.FITS"}
    for nm, rel in lt.items():
        disk_watch(); s = SP[nm]; D = s["D"]
        a = np.loadtxt(os.path.join(DATA, "sparc_data", nm + "_rotmod.dat"), comments="#")
        c = RR.prep_lt(fm.load_cube(os.path.join(RHC1, rel)), D, float(a[-1, 0]))
        Ms = 0.5 * s["L36"] * 1e9; Rd = max(s["Reff"], 0.05) / 1.678
        def score(fit):
            an = RR.analyse(fit, Ms, Rd); R = an["R"]; ins = a[:, 0] <= R[-1]
            lr = np.log10(np.interp(a[ins, 0], R, an["Vc"]) / a[ins, 1])
            return dict(inc=float(fit["inc"]), pa=float(fit["pa"]), n=int(ins.sum()), med_abs=float(np.median(np.abs(lr))),
                        med_signed=float(np.median(lr)), quality=RR.quality(fit), abs_lr=np.abs(lr).tolist())
        f1, _, _ = RR.fit_galaxy(c, D, Ms, Rd); s1 = score(f1)
        ii, pai = iorio(nm)
        rms = fm.robust_rms(c["data"]); mask = fm.make_mask(c, rms); mo = fm.morphology(c, mask, rms)
        pa0, _ = fm.kin_pa(c, mask, mo["xc"], mo["yc"])
        pa_use = pai if abs(((pai - pa0 + 180) % 360) - 180) <= 90 else (pai + 180) % 360     # DEPARTURES D1: PA sense
        f2 = fm.fit_cube(c, ii, 10.0, D, fix_i=ii, fix_pa=pa_use); s2 = score(f2)
        ma = TM.method_a(c); mb = TM.method_b(c, D)
        row = dict(name=nm, D=D, i_iorio=ii, pa_iorio=pai, pa_used=pa_use, pa_kin0=pa0, i_sparc=float(s["inc"]), v1_free=s1, v1_iorio=s2,
                   a=ma, a_i_q03=TM.incl_from_q(ma["q_obs"], 0.3), b=mb)
        rows.append(row)
        print(f"K2 {nm}: v1 free i {s1['inc']:.1f} med {s1['med_abs']:.3f} (signed {s1['med_signed']:+.3f}); v1 at Iorio i {ii:.1f} PA {pa_use:.1f}: "
              f"med {s2['med_abs']:.3f} (signed {s2['med_signed']:+.3f}) q {s2['quality'] or 'ok'}; (a) q {ma['q_obs']:.3f} -> i(q0 0.3) {row['a_i_q03']:.1f}; "
              f"(b) i {mb['inc']:.1f}; rss {rss_gb():.2f} GB", flush=True)
    json.dump(J(rows), open(os.path.join(HERE, "tlt1_k2.json"), "w"), indent=1)

if __name__ == "__main__":
    {"data": run_data, "mocks": run_mocks, "k2": run_k2}[MODE]()
