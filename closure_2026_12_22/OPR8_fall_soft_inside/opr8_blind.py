"""OPR8 step 3b: MGP1's blind program (replay.py, unedited, its own pairs and fit) with this lane's push. python3 -B opr8_blind.py known | run <theta>, working folder = the copy of the blind folder with area 2,680 -> OPR8_SCRATCH/pairs/b_*.npy"""
import sys, os; sys.dont_write_bytecode = True; HERE = os.path.dirname(os.path.abspath(__file__)); sys.path[:0] = [os.getcwd(), HERE]
import replay as R; from replay import np, Menc, mheld, a0u, dirs, widths; import opr8_push as O; from opr8_push import push, mterm; import time; OUT = O.SC + "/pairs/"; FN = dict(can="canonical", alt="alt"); AL = .876; MUS = (2, 3.5, 6.3, 10, 16); KW = {}
LG = np.linspace(np.log(1e-3), np.log(12.), 260); TB = {}
def acc(x, P, S, mu, foot, mfix, **k):
    """replay.acc with each pair's pull tabled against distance once; lengths turned into kpc for the push"""
    key = (id(P), S, mu, foot, mfix, KW.get("t"), KW.get("mode"))
    if key not in TB:
        TB.clear(); b1, b2 = P["b1"], P["b2"]; F_ = []; a = a0u(foot); m1, m2 = mheld(b1, a), mheld(b2, a); t, mode = KW.get("t"), KW.get("mode"); mt = (mterm(b1, t, FN[foot], mu), mterm(b2, t, FN[foot], mu)) if t and S else (m1, m2)
        for y in np.exp(LG):
            d = np.full(len(b1), y); M1, M2 = Menc(d, P["M1"], P["r1"]), Menc(d, P["M2"], P["r2"]); F_.append(M1 + M2 - (push(d * 1e3, b1, b2, np.maximum(M1 - b1, 0), np.maximum(M2 - b2, 0), m1, m2, *mt, a / 1e3, mu, t, mfix, mode) if S else 0))
        TB[key] = np.array(F_)
    F = TB[key]; d = np.sqrt((x ** 2).sum(1) + 1e-6); y = np.clip((np.log(d) - LG[0]) / (LG[1] - LG[0]), 0, 258.999); i = y.astype(int); u = y - i; I = np.arange(len(d)); p = (1 - u) * F[i, I] + u * F[i + 1, I]
    return x * (-R.G * p / d ** 3 + 67.8 ** 2 * .693)[:, None]
R.acc = acc; P = np.load("P.npy", allow_pickle=True).item(); Z = dirs(len(P["x"]), 12); W = lambda x, v: widths(x, v, P["mt"], P["w"], Z)[0][:, 0]
def fc(name, f):
    p = OUT + "b_" + name + ".npy"
    if not os.path.exists(p): t0 = time.time(); x = f(); np.save(p + ".tmp.npy", x); os.replace(p + ".tmp.npy", p); print(name, x.round(1), f"{time.time()-t0:.0f} s", flush=True)
    return np.load(p)
Q = dict(P, M1=P["M1"] * AL, M2=P["M2"] * AL, r1=P["r1"] * AL ** (1 / 3), r2=P["r2"] * AL ** (1 / 3)); _B = {}
def start(r):
    if r == "back first" and not _B: _B.update(P); _B["x"], _B["v"], _ = R.run(P, S=0, T=3.8, dt=.004, back=True)
    return dict(zip(("back first", "halos times alpha"), (_B, Q))).get(r, P)
go = lambda r, **k: W(*R.run(start(r), T=3.8, dt=.004, **k)[:2])
if __name__ == "__main__":
    s0, sb, sq = fc("none", lambda: go("main", S=0)), fc("none_back", lambda: W(P["x"], P["v"])), fc("none_alpha", lambda: go("halos times alpha", S=0))
    if sys.argv[1] == "known":
        z = np.load("wgh1_scoreb.npz")["p"]; KW.update(t=None, mode="one"); x = fc("known_2", lambda: go("main", mu=2., foot="can") / s0); print("one stiffness 2, canonical: largest difference from WGH1's stored p", np.abs(x - z[4, 0]).max())
    else:
        t = float(sys.argv[2]); KW.update(t=t, mode="soft")
        for f in ("can", "alt"):
            for mu in MUS:
                for r in ("main", "back first", "held 3") + (("halos times alpha",) if mu == 2 else ()): b = {"back first": sb, "halos times alpha": sq}.get(r, s0); fc(f"{FN[f]}_{t:g}_{mu}_{r}", lambda: go(r, mu=mu, foot=f, mfix=3. if r == "held 3" else None) / b)
