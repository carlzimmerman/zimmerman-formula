"""KTP1 blind: P = s(world) / s(no slow fall) per ring, seed by seed, mean of ten seeds; MGP1's sim, weights (to DESI's main sample), widths. python3 ptab.py world_file base_file ... (pairs of names)"""
from blib import *; import json
FD = OUT + "/desi_main.npz"
def desi():
    if not os.path.exists(FD): d = M1.desi(); np.savez(FD, **{k: v for k, v in d.items() if k != "W"})
    z = np.load(FD); return dict({k: z[k] for k in z.files}, W=1000.)
BASE = M1.simbase(); KEEP = (M1.a_, M1.HZ, M1.K2)
def setworld(fn):
    """fn None: the untouched simulation"""
    if fn is None: g = BASE; a = A1
    else: z = np.load(f"{OUT}/world_{fn}.npz"); g = dict(BASE, P=z["P"], V=z["V"], lm=np.where(z["dead"], -99., BASE["lm"])); a = float(z["a"])
    M1.a_ = a; M1.HZ = 100 * h_ * np.sqrt(M1.OmS / a ** 3 + 1 - M1.OmS) / 1e3; M1.K2 = 1e3 * a / h_; M1.simbase = lambda: g
def s10(fn, D, seeds=range(1, 11), cen=False):
    c = f"{OUT}/s_{fn or 'untouched'}.npz"
    if os.path.exists(c):
        z = np.load(c)
        if len(z["s"]) >= len(seeds) and (not cen or "sc" in z.files): return z["s"], z["n"]
    setworld(fn); s, n, sc, st, nc = [], [], [], [], []; ce = BASE["cen"]
    for k in seeds:
        S = M1.sim(seed=k); f = lambda S: M1.widths(S, M1.weights(S, D))[0][0]; both = ce[S["a"]] & ce[S["b"]]; cut = lambda q: dict({x: v[q] for x, v in S.items() if x != "W"}, W=S["W"]); s.append(f(S)); n.append(np.histogram(S["R"], M1.RG)[0])
        if cen: sc.append(f(cut(both))); st.append(f(cut(~both))); nc.append(np.histogram(S["R"][both], M1.RG)[0])                    # pairs of two centrals; pairs with a satellite
    np.savez(c, s=s, n=n, **(dict(sc=sc, st=st, nc=nc) if cen else {})); return np.array(s), np.array(n)
if __name__ == "__main__":
    D = desi(); print("DESI pairs per ring", np.histogram(D["R"], M1.RG)[0]); q = sys.argv[1:]
    for w, b in zip(q[::2], q[1::2]):
        s, n = s10(w, D); sb, nb = s10(None if b == "untouched" else b, D); r = s / sb; print(f"{w} / {b}: P {np.round(r.mean(0), 3).tolist()} +- {np.round(r.std(0, ddof=1) / len(r) ** .5, 3).tolist()} (seed scatter/sqrt10); s {np.round(s.mean(0), 1).tolist()} / {np.round(sb.mean(0), 1).tolist()}; pairs {n.mean(0).round().astype(int).tolist()} / {nb.mean(0).round().astype(int).tolist()}", flush=True)
