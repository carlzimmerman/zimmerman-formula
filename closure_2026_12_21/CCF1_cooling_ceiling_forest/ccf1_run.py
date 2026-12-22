#!/usr/bin/env python3
"""CCF1 (b6ecbb1d02) flux-level runner: one independent part per call, so parts run side by side. Box, realisation, gas, flux and streams are
FWN1R's, read-only (XJ1 build B's route). Tables are built once per redshift and cached outside the repository (CCF1_CACHE).
  python3 -B ccf1_run.py tab <z> | prim <z> <seed> <footing> <group> | br <z> <seed> <footing> <bracket>
      -> parts/<stage>_z<z>_s<seed>_<footing>_<group or bracket>.json
Groups: A = R, Ec3, CC (and twin TW1 at the anchors); B = CL, CZ0, CH; C = RT2, CCT2. The random streams depend on (z, seed) only, so
split parts carry the same haloes and the same smooth field.
Finished parts are skipped. Adopts nothing. kappa = 1/2 FITTED."""
import os, sys, json, math, time, pickle, resource, subprocess
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"): os.environ[_v] = "2"
sys.dont_write_bytecode = True
import numpy as np
import ccf1_lib as C
X = C.X; CACHE = os.environ["CCF1_CACHE"]; PARTS = os.path.join(C.HERE, "parts"); os.makedirs(PARTS, exist_ok=True)
stage, z = sys.argv[1], float(sys.argv[2]); TAB = os.path.join(CACHE, f"tab_z{z:.1f}.pkl")
if stage == "tab":
    if not os.path.exists(TAB):
        T = C.tables(z); pickle.dump(T, open(TAB + ".tmp", "wb")); os.replace(TAB + ".tmp", TAB)
    sys.exit(0)
s, ft, g = int(sys.argv[3]), sys.argv[4], sys.argv[5]
GROUP = dict(A=["R", "Ec3", "CC"], B=["CL", "CZ0", "CH"], C=["RT2", "CCT2"])
BRK = {"none": {}, "lam_x0.5": dict(lam=0.5 * X.LAM0), "lam_x2": dict(lam=2.0 * X.LAM0), "gam_1.2": dict(gam=1.2), "gam_1.6": dict(gam=1.6), "tau_x0.9": dict(stau=0.9), "tau_x1.1": dict(stau=1.1)}
out = os.path.join(PARTS, f"{stage}_z{z:.1f}_s{s}_{ft}_{g}.json")
if os.path.exists(out): sys.exit(0)
for _ in range(120):                                       # guard: wait for memory and disk, never crowd the machine
    st = os.statvfs(PARTS); vm = subprocess.run(["vm_stat"], capture_output=True, text=True).stdout.splitlines(); pg = int(vm[0].split("page size of ")[1].split()[0])
    q = {l.split(":")[0]: int(l.split(":")[1].strip().rstrip(".")) for l in vm[1:] if ":" in l and l.split(":")[1].strip().rstrip(".").isdigit()}
    if st.f_bavail * st.f_frsize > 10e9 and (q["Pages free"] + q["Pages inactive"]) * pg > 14e9: break
    time.sleep(5)
else: sys.exit("no room")
t0 = time.time(); TT = pickle.load(open(TAB, "rb")); box = X.Box(384, 20.0); names = GROUP[g] if stage == "prim" else ["R", "CC"]
assert np.array_equal(TT["canonical"]["W"], TT["alt"]["W"]) and np.array_equal(TT["canonical"]["lM"], TT["alt"]["lM"])
X.FOOTS = (ft,)                                            # one footing per process; counts and positions are footing-blind
FK, info = X.realise(box, TT, X.ZB.index(z), s, names); t1 = time.time()
fk = FK[ft]; T = TT[ft]; o = BRK[g] if stage == "br" else {}; anch = stage == "prim" and z in X.ANCH
res = dict(lane="CCF1", stage=stage, z=z, seed=s, footing=ft, group=g, info=dict(n_halo=info["n_halo"], **info[ft]), layout={k: T["info"][k] for k in names}, flux={}, floored={}, note="Adopts nothing. kappa = 1/2 FITTED.")
if anch:
    pk = {nm: X.pk3d(box, fk[nm]) for nm in names}; res["P3D"] = {nm: v[1].tolist() for nm, v in pk.items()}; res["P3D"]["k"] = pk[names[0]][0].tolist()
    res["expected"] = {nm: [float(np.interp(math.log(k), np.log(X.KT[1:]), (T["P"][nm] / T["P"][C.REF[nm]])[1:])) for k in (1.0, 3.0, 5.0)] for nm in names}
    if g == "A": fk["TW1"] = fk["R"] + np.complex64(2.0) * (fk["CC"] - fk["R"])
for nm in list(fk):
    rho, fl = X.gas(box, fk.pop(nm), o.get("lam", X.LAM0)); kv, p, i = X.flux_p1d(box, rho, z, gam=o.get("gam", 1.5), stau=o.get("stau", 1.0)); del rho
    res["flux"][nm] = dict(p=p.tolist(), **i); res["floored"][nm] = fl; res["kv"] = kv.tolist()
res["time_s"] = time.time() - t0; res["rss_gb"] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024 ** 3
json.dump(res, open(out + ".tmp", "w")); os.replace(out + ".tmp", out)
print(f"{stage} z {z} s {s} {ft} {g}: {time.time() - t0:.0f} s (paint {t1 - t0:.0f}), peak {res['rss_gb']:.1f} GB", flush=True)
