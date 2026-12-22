#!/usr/bin/env python3
"""CCF1 ADDENDUM_A1 (0a6f61a9e6) test (v): flux level with rule 6's switch at the r200c capacity limit, v*(z) (1 + 1/X) = 1.18484 v*(z) (case CAP).
Same box, streams, gas and flux as ccf1_run.py; R comes from the main run's parts (same streams), and is recomputed at the anchors as a control
and for the doubled-change twin.   python3 -B ccf1_a1_run.py tab <z> | prim <z> <seed> <footing> | br <z> <seed> <footing> <bracket>
-> parts_a1/. Adopts nothing. kappa = 1/2 FITTED."""
import os, sys, json, math, time, pickle, subprocess
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"): os.environ[_v] = "2"
sys.dont_write_bytecode = True
import numpy as np
import ccf1_lib as C
X = C.X; Q = (1 + C.XS) / C.XS; PARTS = os.path.join(C.HERE, "parts_a1"); os.makedirs(PARTS, exist_ok=True)
_b, _m = C.below, C.make
C.below = lambda hb, ft, z, b: (not X.rec()["F"]["v_vir"](hb) > b[1] * X.vstar(ft, z)) if isinstance(b, tuple) else _b(hb, ft, z, b)
C.make = lambda nm, ft, z: C.exact(ft, z, ("q", Q)) if nm == "CAP" else _m(nm, ft, z); C.REF["CAP"] = "R"
stage, z = sys.argv[1], float(sys.argv[2]); TAB = os.path.join(os.environ["CCF1_CACHE"], f"tab_a1_z{z:.1f}.pkl")
if stage == "tab":
    if not os.path.exists(TAB): pickle.dump(C.tables(z, ["R", "CAP"]), open(TAB + ".tmp", "wb")); os.replace(TAB + ".tmp", TAB)
    sys.exit(0)
s, ft = int(sys.argv[3]), sys.argv[4]; b = sys.argv[5] if stage == "br" else None
BRK = {None: {}, "lam_x0.5": dict(lam=0.5 * X.LAM0), "lam_x2": dict(lam=2.0 * X.LAM0), "gam_1.2": dict(gam=1.2), "gam_1.6": dict(gam=1.6), "tau_x0.9": dict(stau=0.9), "tau_x1.1": dict(stau=1.1)}
out = os.path.join(PARTS, f"{stage}_z{z:.1f}_s{s}_{ft}" + (f"_{b}" if b else "") + ".json")
if os.path.exists(out): sys.exit(0)
for _ in range(120):
    st = os.statvfs(PARTS); vm = subprocess.run(["vm_stat"], capture_output=True, text=True).stdout.splitlines(); pg = int(vm[0].split("page size of ")[1].split()[0])
    q = {l.split(":")[0]: int(l.split(":")[1].strip().rstrip(".")) for l in vm[1:] if ":" in l and l.split(":")[1].strip().rstrip(".").isdigit()}
    if st.f_bavail * st.f_frsize > 10e9 and (q["Pages free"] + q["Pages inactive"]) * pg > 14e9: break
    time.sleep(5)
else: sys.exit("no room")
t0 = time.time(); T = pickle.load(open(TAB, "rb")); box = X.Box(384, 20.0); anch = stage == "prim" and z in X.ANCH; names = ["R", "CAP"] if anch else ["CAP"]
X.FOOTS = (ft,); FK, info = X.realise(box, T, X.ZB.index(z), s, names); fk = FK[ft]; T = T[ft]; o = BRK[b]
res = dict(lane="CCF1", part="A1", stage=stage, z=z, seed=s, footing=ft, bracket=b, q=Q, layout=T["info"]["CAP"], flux={}, note="Adopts nothing. kappa = 1/2 FITTED.")
if anch:
    pk = {nm: X.pk3d(box, fk[nm]) for nm in names}; res["P3D"] = {nm: v[1].tolist() for nm, v in pk.items()}; res["P3D"]["k"] = pk["R"][0].tolist()
    res["expected"] = [float(np.interp(math.log(k), np.log(X.KT[1:]), (T["P"]["CAP"] / T["P"]["R"])[1:])) for k in (1.0, 3.0, 5.0)]; fk["TW1"] = fk["R"] + np.complex64(2.0) * (fk["CAP"] - fk["R"])
for nm in list(fk):
    rho, fl = X.gas(box, fk.pop(nm), o.get("lam", X.LAM0)); kv, p, i = X.flux_p1d(box, rho, z, gam=o.get("gam", 1.5), stau=o.get("stau", 1.0)); del rho
    res["flux"][nm] = dict(p=p.tolist(), floored=fl, **i); res["kv"] = kv.tolist()
json.dump(res, open(out + ".tmp", "w")); os.replace(out + ".tmp", out); print(f"A1 {stage} z {z} s {s} {ft} {b or ''}: {time.time() - t0:.0f} s", flush=True)
