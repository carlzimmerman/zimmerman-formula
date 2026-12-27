"""HBM5: planted skies for the repaired second program. usage: sky2.py check | sky2.py K ...   Restartable, one file per sky. Rules: SKIES2_CRITERIA.md"""
import both, samp, sys, os, json, time, numpy as np
cwd = os.getcwd(); os.chdir(both.D2); import load as ld, lines as ln, model as md, sky; os.chdir(cwd)
from scipy.interpolate import CubicSpline
data = ld.load(); G = md.Grid("std"); F = md.Grid("std"); T = ln.templates("fine"); U, S, R = ln.nodes("fine")
F.Bs, F.Br, F.Bu = CubicSpline(S, np.eye(len(S)))(F.sf), CubicSpline(R, np.eye(len(R)))(F.rf), CubicSpline(U, np.eye(len(U)))(F.uf)      # as retable.second
def table(g, j, v, f): return F.build(ln.lnlike(v, f, g["cz"][j], np.hypot(g["rms"][j], 30 * g["S"][j] / g["W50"][j]), T), g["xR"][j], ln.KP)
def check():
    for s, j in (("A", 3), ("A", 60), ("C", 7), ("C", 30)):
        t = time.time(); K = table(data[s], j, *data[s]["spec"][j][:2]); K0 = np.load(f"{both.W}/K2_{s}_3_1.npy", mmap_mode="r")[j]; print("known answer: table of real galaxy", s, j, "against retable.py, largest difference %.1e of %.2f, %.1f s" % (np.abs(K - K0).max(), K0.max(), time.time() - t), flush=True)
def one(n):
    fn = f"{both.W}/sky2_{n:02d}.json"
    if os.path.exists(fn): return
    D = 0. if n % 2 == 0 else -.5; a0 = ld.A0["canonical"]; t = time.time(); P, d = sky.plant(G, data, D, 7000 + n, a0); old = json.load(open(f"{ld.WORK}/sky_{n:02d}.json"))
    assert old["D"] == D and all(abs(d[k] - old["truth"][k]) < 1e-12 for k in d), "not the same sky"
    X = {s: (g, np.ascontiguousarray(np.stack([table(g, j, *sp[j]) for j in range(len(sp))])), G.widths(g["xR"], ln.KP, s)) for s, (g, sp) in P.items()}
    t1 = time.time(); f, x = samp.go(md.Model(G, X, a0), 50 + n, burn=2000, keep=3000, maxkeep=20000, need=700, rmax=1.015); o = old["fits"]["AC"]
    f.update(k=n, truth=dict(D=D, **d), old=o["q"], seconds=time.time() - t1); json.dump(f, open(fn + ".tmp", "w")); os.replace(fn + ".tmp", fn); print("sky2", n, D, np.round(f["q"], 3), "old %.3f" % o["q"][2], "rhat %.3f ess %.0f ok %s make %.0f fit %.0f s" % (f["rhat"], f["ess"], f["ok"], t1 - t, time.time() - t1), flush=True)
if __name__ == "__main__": check() if sys.argv[1] == "check" else [one(int(k)) for k in sys.argv[1:]]
