"""OPR12 A1: lone pairs scored with the simulated sky as it is (ASIS), with orphans as fast as other satellites (FAST), and with pairs that hold an orphan left out (OUT). AMENDMENT_A1.md.
python3 -B opr12_pairs.py prep | sky | move <part> <parts> | score -> opr12_pairs_*.out/.json; big files in _external_data/opr12. Information only; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, math, json, time, inspect; sys.dont_write_bytecode = True; HERE = os.path.dirname(os.path.abspath(__file__)); UP = os.path.dirname(HERE); REPO = os.path.dirname(UP); ST = os.path.join(REPO, "_external_data", "opr12"); os.makedirs(ST + "/mv", exist_ok=True); A_ = sys.argv[1:]
sys.argv = ["x", "own"]; sys.path.insert(0, os.path.join(UP, "OPR11_two_more_clocks")); import opr11_pairs as X; KP = X.KP; ML, WS, ALPHA, FT, T8 = KP.ML, KP.WS, KP.ALPHA, KP.FT, KP.T8; sys.argv = ["x"] + A_
import numpy as np; from concurrent.futures import ProcessPoolExecutor
SKY = ("ASIS", "FAST", "OUT"); LG = []; BAD = 0; cut = lambda T, k: {a: (b[k] if isinstance(b, np.ndarray) else b) for a, b in T.items()}
CL = [("none", 0)] + [("one", m) for m in (0., 2., 3.5)] + [("kwh", m) for m in (3.5, 5., 6.3, 8., 10.)] + [("own", y) for y in (.08, .10, .13)]; SIMR = {n: {a: b for a, b in o.items() if a != "desi"} for n, o in WS.DR.items()}
def P(s=""): print(s, flush=True); LG.append(s)
def ck(ok, s):
    global BAD; BAD += not ok; P(("PASS " if ok else "FAIL ") + s)
def end(nm): P("ALL PASS" if not BAD else f"{BAD} FAIL"); open(f"{HERE}/opr12_pairs_{nm}.out", "w").write("\n".join(LG) + "\n"); sys.exit(BAD > 0)
RAT = np.array([[.73 / .46, .80 / .48, .74 / .63, .78 / 1.06, .93 / 1.22], [.84 / .49, .83 / .47, .74 / .54, .68 / .78, .69 / .92], [.91 / .49, .86 / .50, .74 / .49, .67 / .49, .62 / .66]])           # WFI15's table, others over orphans
def prep():
    from scipy.spatial import cKDTree; g0 = ML.simbase(); d = np.memmap(os.path.join(REPO, "_external_data", "universemachine_dr1_bolshoip", "sfr_catalog_0.842842.bin"), ML.W2.DT, "r"); g = []
    for i in range(0, len(d), 2000000): x = d[i:i + 2000000]; g.append(np.array(x[(x["obs_sm"] > 10 ** 9.5) & ((x["flags"] & 16) == 0)]))
    g = np.concatenate(g); q, j = cKDTree(g["pos"][:, :3]).query(g0["P"], k=1); ck(q.max() < 1e-6 and len(np.unique(j)) == len(j), f"every galaxy of the pairs' sky found once in the catalogue: largest distance {q.max():.1e}"); g = g[j]; orp = (g["flags"] & 8) > 0
    so = np.argsort(g["id"]); q = np.clip(np.searchsorted(g["id"][so], g["upid"]), 0, len(so) - 1); hst = so[q]; ok = orp & (g["id"][hst] == g["upid"]); P(f"galaxies {len(orp)}, orphans {orp.sum()}, with their host in the table {ok.sum()}")
    i = np.flatnonzero(ok); D = g0["P"][i] - g0["P"][hst[i]]; D -= ML.BOX * np.round(D / ML.BOX); x = np.sqrt((D ** 2).sum(1)) * ML.K2 / g0["Rv"][hst[i]]; lM = np.log10(g0["M"][hst[i]]); f = RAT[np.clip(np.searchsorted((12, 12.7, 13.2, 14.), lM) - 1, 0, 2), np.clip(np.searchsorted([0, .15, .3, .5, .75, 1.], x) - 1, 0, 4)]
    V = g0["V"].astype(float).copy(); H = ML.HZ * ML.K2 * D; V[i] = V[hst[i]] + (g0["V"][i] - g0["V"][hst[i]] + H) * f[:, None] - H
    s = inspect.getsource(ML.truepairs).replace("def truepairs", "def tp").replace('np.savez(p + ".tmp.npz",', 'np.savez(p + ".tmp.npz", a=a, b=b,'); ns = dict(vars(ML), SC=ST); exec(s, ns); T = ns["tp"](); T0 = ML.truepairs(); ck(all(np.array_equal(T[k], T0[k]) for k in T0), f"the list of true pairs is MGP1's: {len(T['a'])}")
    a, b = T.pop("a"), T.pop("b"); o = orp[a] | orp[b]; E = cut(T, o); v = (V[b] - V[a]) + ML.HZ * T["r"]; E["v"] = v[o]; P(f"true pairs with an orphan: {o.sum()} of {len(o)}")
    np.savez(ST + "/prep.npz", orp=orp, V=V, o=o, **{k: np.concatenate([T[k], E[k]]) for k in T})
def tabs(q, o):
    """the three skies from the moved list: the list itself, then the orphan pairs again with their new speeds"""
    n = len(o); i = np.arange(len(q["l1"])); return dict(ASIS=cut(q, i < n), FAST=cut(q, np.r_[~o, np.ones(len(i) - n, bool)]), OUT=cut(q, np.r_[~o, np.zeros(len(i) - n, bool)]))
_g = {}
def simw(j):
    """widths of the simulated sky for one row of DESI's cuts and one seed, in the three skies, and the share of pairs with an orphan"""
    nm, k = j
    if "z" not in _g: _g["z"] = np.load(ST + "/prep.npz"); _g["b"] = ML.simbase()
    z = _g["z"]; D = {a: b for a, b in np.load(f"{ST}/desi_{list(WS.DR).index(nm)}.npz").items()}; D["W"] = float(D["W"]); r = []; g = _g["b"]; sb = ML.simbase
    for V in (g["V"], z["V"]): h = dict(g, V=V); ML.simbase = lambda: h; r.append(ML.sim(seed=max(k, 1), **SIMR[nm]))
    ML.simbase = sb; o = z["orp"][r[0]["a"]] | z["orp"][r[0]["b"]]; w = ML.weights(r[0], D); rb = np.digitize(r[0]["R"], ML.RG) - 1; sh = [float(np.average(o[rb == t], weights=w[rb == t])) for t in range(4)]; U = cut(r[0], ~o)
    return [ML.widths(S, ML.weights(S, D))[0][0].tolist() for S in (r[0], r[1], U)], sh, ML.widths(D)[0][0].tolist() if k == 0 else None
def desi(i): n = list(WS.DR)[i]; np.savez(f"{ST}/desi_{i}.npz", **ML.desi(**WS.DR[n]))
def move(j):
    f, nm, (kd, m), al = j; p = f"{ST}/mv/{f}_{nm.replace(' ', '-')}_{kd}_{m:g}_{al:g}.json"
    if os.path.exists(p): return
    z = np.load(ST + "/prep.npz"); T = {k: z[k] for k in ("r", "v", "l1", "l2", "M1", "M2", "Rv1", "Rv2")}; T = dict(T, M1=T["M1"] * al, M2=T["M2"] * al, Rv1=T["Rv1"] * al ** (1 / 3), Rv2=T["Rv2"] * al ** (1 / 3)); o = dict(WS.FR[nm]); b = o.pop("back", False); T = ML.run(T, T8, dt=.004, back=True) if b else T
    q = ML.run(T, T8, mu=None, foot=f, dt=.004) if kd == "none" else ML.run(T, T8, mu=m, foot=f, dt=.004, **o) if kd == "one" else KP.runW(T, T8, m, f, .5, **o) if kd == "kwh" else X.runX(T, T8, f, "own", m, **o)
    out = {s: [ML.widths(ML.project(t, seed=5 if k == 0 else 4 + k))[0][0].tolist() for k in WS.SD] for s, t in tabs(q, z["o"]).items()}; json.dump(out, open(p + ".tmp", "w")); os.replace(p + ".tmp", p)
JM = [("canonical", n, ("none", 0), 1.) for n in ("main", "back first")] + [("canonical", "main", ("none", 0), al) for _, al, _e in ALPHA] + [(f, n, c, 1.) for f in FT for c in CL[1:] for n in WS.FR] + [(f, "main", c, al) for _, al, _e in ALPHA for f in FT for c in CL[1:]]
if __name__ == "__main__":
    NP = int(os.environ.get("NPROC", 4)); t0 = time.time(); m = A_[0]
    if m == "prep": prep(); end("prep")
    if m == "desi":
        with ProcessPoolExecutor(3) as ex: list(ex.map(desi, range(len(WS.DR)))); sys.exit()
    if m == "sky":
        J = [(n, k) for n in WS.DR for k in WS.SD]
        with ProcessPoolExecutor(NP) as ex: R = dict(zip(J, ex.map(simw, J)))
        w = np.array([[R[n, k][0] for k in WS.SD] for n in WS.DR]); np.savez(ST + "/sky.npz", w=w, sh=np.array([R["main", k][1] for k in WS.SD])); z = np.load(os.path.join(KP.EXT, "wgh1", "score.npz"))["D"]; d = np.array([np.log(R[n, 0][2]) - np.log(w[i, :, 0]) for i, n in enumerate(WS.DR)])
        ck(np.abs(d - z[:, :, 0]).max() < .002, f"DESI over the sky as it is gives WGH1's stored ratios: largest difference in ln {np.abs(d - z[:, :, 0]).max():.4f}"); P("share of pairs with an orphan, by ring: " + " ".join(f"{x:.3f}" for x in np.array([R['main', k][1] for k in WS.SD]).mean(0)))
        for i, s in enumerate(SKY): P(f"{s}: speeds {np.round(w[0, :, i].mean(0)).astype(int).tolist()}, DESI over it {np.round(np.exp(np.log(R['main', 0][2]) - np.log(w[0, :, i]).mean(0)), 3).tolist()}")
        end("sky")
    if m == "move":
        a, b = int(A_[1]), int(A_[2])
        with ProcessPoolExecutor(NP) as ex: list(ex.map(move, JM[a::b]))
        print(f"part {a} of {b} done, {time.time() - t0:.0f} s")
