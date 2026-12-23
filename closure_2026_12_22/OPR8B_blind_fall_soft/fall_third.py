"""OPR8B, third reading: MGP1's blind program with only the push changed. Run inside a scratch copy of its folder (its functions unedited, area 2,680, MSS1's blind masses): python3 -B fall_third.py data | run <can|alt> [sabotage] -> third_data.npz, third_<footing>.json in the store.
kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing."""
import sys, os, json; sys.dont_write_bytecode = True; HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.getcwd()); sys.path.insert(1, HERE); import numpy as np; SC = os.environ["OPR8B_SCRATCH"]
if sys.argv[1] == "data":
    from D import go; R = {n: go(x, y, nb=200, verbose=False, **k)[:2] for n, x, y, k in (("main", "main", "main", {}), ("z < 0.10", "z10", "main", {}), ("third 0.6 dex", "t06", "t06", {}), ("|dv| < 1500", "v1500", "v1500", dict(vc=1500.)), ("DESI redshifts only", "both", "main", {}))}; np.savez(SC + "/third_data.npz", rows=list(R), D=np.array([R[k] for k in R])); print({k: np.round(v[0], 3).tolist() for k, v in R.items()}); sys.exit()
import replay as RP; from fall_replay import Push, MU, TH; P = np.load("P.npy", allow_pickle=True).item(); Z = RP.dirs(len(P["x"]), 12); W = lambda x, v: RP.widths(x, v, P["mt"], P["w"], Z)[0][:, 0].tolist(); foot = sys.argv[2]; full = {"can": "canonical", "alt": "alt"}[foot]; sab = "sabotage" in sys.argv
def acc(x, P_, S, mu, ft, mfix, **k):
    """its own attraction, softening and expansion; only the push is mine (F holds it)"""
    d = np.sqrt((x ** 2).sum(1) + 1e-6); M1, M2 = RP.Menc(d, P_["M1"], P_["r1"]), RP.Menc(d, P_["M2"], P_["r2"]); f = M1 + M2
    if S: f = f - S.push(d * 1e3, [np.maximum(M1 - P_["b1"], 0), np.maximum(M2 - P_["b2"], 0)])
    return x * (-RP.G * f / d ** 3 + 67.8 ** 2 * .693)[:, None]
RP.acc = acc; T = lambda Q: dict(l1=Q["l1"].astype(float), l2=Q["l2"].astype(float), M1=Q["M1"].astype(float), M2=Q["M2"].astype(float), Rv1=Q["r1"] * 1e3, Rv2=Q["r2"] * 1e3); al = .876; QA = dict(P, M1=P["M1"] * al, M2=P["M2"] * al, r1=P["r1"] * al ** (1 / 3), r2=P["r2"] * al ** (1 / 3)); run = lambda Q, F: RP.run(Q, S=F, T=3.8, dt=.004)[:2]; fn = f"{SC}/third_{'sabotage_' if sab else ''}{foot}.json"; out = json.load(open(fn)) if os.path.exists(fn) else {}
def put(n, f):
    if n not in out: out[n] = W(*f()); json.dump(out, open(fn, "w")); print(n, np.round(out[n], 1), flush=True)
B = dict(P); B["x"], B["v"], _ = RP.run(P, S=0, T=3.8, dt=.004, back=True); put("none|main", lambda: run(P, 0)); put("none|back", lambda: (P["x"], P["v"])); put("none|alpha", lambda: run(QA, 0)); rows = (("main", P, None), ("back", B, None), ("held 3", P, 3.), ("alpha", QA, None))
if not sab:
    for mu in (0., 2., 3.5):
        for n, Q, h in rows: put(f"const|{mu}|{n}", lambda: run(Q, Push(T(Q), full, mu, mode="const", held=h)))
for th in TH:
    for mu in MU:
        for n, Q, h in rows: put(f"key|{th}|{mu}|{n}", lambda: run(Q, Push(T(Q), full, mu, th, held=h, sign=-1. if sab else 1.)))
