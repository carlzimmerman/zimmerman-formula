#!/usr/bin/env python3
"""GWP15 flux-level runner, CCF1's ccf1_run.py with this lane's cases: one independent part per call. FWN1R's box, realisation, gas and flux, read only.
  python3 -W ignore -B gwp15_run.py tab Z | part Z SEED FOOT GROUP | br Z SEED FOOT BRACKET | all N  -> _external_data/gwp15/parts/*.json
Groups: A = R, NEW (and TW1, the change doubled, at the anchors), 8 seeds; B = FAST, SLOW, CALM and C = NOLOW, CAP, WIDE, seeds 0 to 3. The random streams hang on (z, seed) only. Information only; adopts nothing."""
import os, sys, json, math, time, pickle, resource, subprocess
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"): os.environ[v] = "2"
import numpy as np, gwp15_lib as G
C, X = G.C, G.X; PARTS = G.BIG + "/parts"; CACHE = G.BIG + "/tab"; [os.makedirs(p, exist_ok=True) for p in (PARTS, CACHE)]
GROUP = dict(A=["R", "NEW"], B=["FAST", "SLOW", "CALM"], C=["NOLOW", "CAP", "WIDE"]); ALL = ["R", "NEW", "FAST", "SLOW", "CALM", "NOLOW", "CAP", "WIDE"]
BRK = {"lam_x0.5": dict(lam=0.5 * X.LAM0), "lam_x2": dict(lam=2.0 * X.LAM0), "gam_1.2": dict(gam=1.2), "gam_1.6": dict(gam=1.6), "tau_x0.9": dict(stau=0.9), "tau_x1.1": dict(stau=1.1)}
tab = lambda z: CACHE + "/tab_z%.1f.pkl" % z; part = lambda st, z, s, ft, g: PARTS + "/%s_z%.1f_s%d_%s_%s.json" % (st, z, s, ft, g)
def jobs(seeds=range(8)):
    J = [("part", z, s, ft, "A") for s in seeds for z in X.ZB for ft in G.FT] + [("br", z, s, ft, b) for b in BRK for z in X.ANCH for s in (0, 1) for ft in G.FT] + [("part", z, s, ft, g) for g in "BC" for s in range(4) for z in X.ZB for ft in G.FT]
    return [j for j in J if not os.path.exists(part(*j))]
def room():
    for _ in range(400):
        st = os.statvfs(PARTS); vm = subprocess.run(["vm_stat"], capture_output=True, text=True).stdout.splitlines(); pg = int(vm[0].split("page size of ")[1].split()[0])
        q = {l.split(":")[0]: int(l.split(":")[1].strip().rstrip(".")) for l in vm[1:] if ":" in l and l.split(":")[1].strip().rstrip(".").isdigit()}
        if st.f_bavail * st.f_frsize > 10e9 and (q["Pages free"] + q["Pages inactive"]) * pg > 12e9: return
        time.sleep(5)
    sys.exit("no room")
if __name__ == "__main__":
    st = sys.argv[1]
    if st == "tab":
        z = float(sys.argv[2])
        if not os.path.exists(tab(z)): T = G.tables(z, ALL); pickle.dump(T, open(tab(z) + ".tmp", "wb")); os.replace(tab(z) + ".tmp", tab(z))
        sys.exit(0)
    if st == "all":
        me = [sys.executable, "-W", "ignore", "-B", os.path.abspath(__file__)]
        for z in X.ZB: subprocess.run(me + ["tab", str(z)], check=True)
        J, P, t, n = jobs(range(int(sys.argv[3]) if len(sys.argv) > 3 else 8)), [], time.time(), 0; N = len(J); print(N, "parts", flush=True)
        while J or P:
            while J and len(P) < int(sys.argv[2]): P.append(subprocess.Popen(me + [str(x) for x in J.pop(0)])); time.sleep(6)
            time.sleep(1); P = [p for p in P if p.poll() is None]
        print("done %d parts in %.0f s, missing %d" % (N, time.time() - t, len(jobs(range(int(sys.argv[3]) if len(sys.argv) > 3 else 8)))), flush=True); sys.exit(0)
    z, s, ft, g = float(sys.argv[2]), int(sys.argv[3]), sys.argv[4], sys.argv[5]; out = part(st, z, s, ft, g)
    if os.path.exists(out): sys.exit(0)
    room(); t0 = time.time(); TT = pickle.load(open(tab(z), "rb")); box = X.Box(384, 20.0); names = GROUP[g] if st == "part" else ["NEW"]; assert np.array_equal(TT["canonical"]["W"], TT["alt"]["W"])
    X.FOOTS = (ft,); FK, info = X.realise(box, TT, X.ZB.index(z), s, names); t1 = time.time(); fk = FK[ft]; T = TT[ft]; o = BRK[g] if st == "br" else {}; anch = st == "part" and z in X.ANCH
    res = dict(z=z, seed=s, footing=ft, group=g, info=dict(n_halo=info["n_halo"], **info[ft]), flux={}, floored={})
    if anch:
        pk = {nm: X.pk3d(box, fk[nm]) for nm in names}; res["P3D"] = {nm: v[1].tolist() for nm, v in pk.items()}; res["P3D"]["k"] = pk[names[0]][0].tolist(); res["expected"] = {nm: [float(np.interp(math.log(k), np.log(X.KT[1:]), (T["P"][nm] / T["P"]["R"])[1:])) for k in (1., 3., 5.)] for nm in names}
        if g == "A": fk["TW1"] = fk["R"] + np.complex64(2.) * (fk["NEW"] - fk["R"])
    for nm in list(fk):
        rho, fl = X.gas(box, fk.pop(nm), o.get("lam", X.LAM0)); kv, p, i = X.flux_p1d(box, rho, z, gam=o.get("gam", 1.5), stau=o.get("stau", 1.0)); del rho; res["flux"][nm] = dict(p=p.tolist(), **i); res["floored"][nm] = fl; res["kv"] = kv.tolist()
    res["time_s"] = time.time() - t0; res["rss_gb"] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024 ** 3; json.dump(res, open(out + ".tmp", "w")); os.replace(out + ".tmp", out)
    print("%s z %.1f s %d %s %s: %.0f s (paint %.0f), peak %.1f GB" % (st, z, s, ft, g, time.time() - t0, t1 - t0, res["rss_gb"]), flush=True)
