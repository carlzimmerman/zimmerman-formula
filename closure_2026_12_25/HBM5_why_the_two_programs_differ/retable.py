"""HBM5 repair of both programs' line tables. Nothing of either program is edited; only their steps are made finer.
usage: retable.py second SAMPLE ERR(0|3|6) PRESSURE(1|0) K N | join SAMPLE ERR PRESSURE | first SAMPLE ERR K N | join1 SAMPLE ERR
second: ln L on its own FINE nodes, then its own averaging onto its usual cells. first: centre every 1 km/s (was 4), lopsidedness in 21 values (was 5)."""
import both, sys, os, numpy as np
def f2(s, e, p): return f"{both.W}/K2_{s}_{e}_{p}"
def f1(s, e): return f"{both.W}/LL1_{s}_{e}"
def second(s, e, p, k, n):
    cwd = os.getcwd(); os.chdir(both.D2); import load as ld, lines as ln, model as md; os.chdir(cwd); from scipy.interpolate import CubicSpline
    g = ld.load()[s]; G = md.Grid("std"); T = ln.templates("fine"); U, S, R = ln.nodes("fine"); G.Bs, G.Br, G.Bu = CubicSpline(S, np.eye(len(S)))(G.sf), CubicSpline(R, np.eye(len(R)))(G.rf), CubicSpline(U, np.eye(len(U)))(G.uf)
    for j in range(k, len(g["cz"]), n):
        f = f"{f2(s, e, p)}_{j:02d}.npy"
        if os.path.exists(f) or os.path.exists(f2(s, e, p) + ".npy"): continue
        v, y = g["spec"][j][:2]; q = f"{both.W}/lnLfine_{s}_{e}_{j:02d}.npy"
        if not os.path.exists(q): np.save(q, ln.lnlike(v, y, g["cz"][j], np.hypot(g["rms"][j], e * 10 * g["S"][j] / g["W50"][j]), T))
        np.save(f, G.build(np.load(q), g["xR"][j], ln.KP * p))
def first(s, e, k, n):
    import hbm3; L = hbm3.L; hbm3.load_templates(); L.V0G = np.arange(-40, 40.5, 1.); L.AG = np.linspace(-.5, .5, 21); w = np.exp(-.5 * (L.AG / .25) ** 2); L.AW = w / w.sum(); rows = L.sample_A() if s == "A" else hbm3.hbm2.rows_C()
    for j in range(k, len(rows), n):
        f = f"{f1(s, e)}_{j:02d}.npy"
        if os.path.exists(f) or os.path.exists(f1(s, e) + ".npy"): continue
        r = rows[j]; np.save(f, np.maximum(L.line_like(r["v"], r["f"], hbm3.errn(r, e / 100), r["cz"]), -60).astype("f4"))
def join(b, n): K = np.stack([np.load(f"{b}_{j:02d}.npy") for j in range(n)]); np.save(b + ".npy", K); [os.remove(f"{b}_{j:02d}.npy") for j in range(n)]; print("joined", b.split("/")[-1], K.shape)
if __name__ == "__main__":
    a = sys.argv[1:]; N = lambda s: 99 if s == "A" else 44
    if a[0] == "second": second(a[1], *map(int, a[2:]))
    elif a[0] == "first": first(a[1], *map(int, a[2:]))
    elif a[0] == "join": join(f2(*a[1:]), N(a[1]))
    else: join(f1(*a[1:]), N(a[1]))
    print("done", *a)
