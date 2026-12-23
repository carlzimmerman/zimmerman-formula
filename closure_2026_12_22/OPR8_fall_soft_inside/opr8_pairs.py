"""OPR8 step 3: MGP1's replay with this lane's push, MGP1's own functions (criteria section 4). python3 -B opr8_pairs.py known | run <theta> | sabotage -> forecasts (13 draws of directions) in OPR8_SCRATCH/pairs/. MGP1_SCRATCH holds truepairs.npz (area 2,680, WGH1's)."""
import sys, os, time; sys.dont_write_bytecode = True; HERE = os.path.dirname(os.path.abspath(__file__)); C22 = os.path.dirname(HERE); sys.path[:0] = [HERE, C22 + "/MGP1_many_galaxy_pairs"]
from mgp1_lib import np, math, truepairs, project, widths, menc, m6, A0, OL, H0, GYR, G, FT; from opr8_push import push, mterm, SC; OUT = SC + "/pairs/"; T8 = 3.8; NT = 900; DIRECT = bool(os.environ.get('OPR8_DIRECT')); AL = .876; MUS = (2, 3.5, 6.3, 10, 16)
def run(T, mode, mu=None, t=None, foot="canonical", held=None, ton=0., back=False, sign=1., dt=.004, eps=5.):
    """mgp1_lib.run with the push taken from opr8_push; mode None = no push. Same steps, same order"""
    b1, b2 = 1.3 * 10 ** T["l1"], 1.3 * 10 ** T["l2"]; s1, s2 = m6(b1, foot), m6(b2, foot); mt = (mterm(b1, t, foot, mu), mterm(b2, t, foot, mu)) if t else (s1, s2); r, v = T["r"].copy(), T["v"].copy() * (-1 if back else 1); n = int(round(T8 / dt)); h = T8 / n * GYR
    LG = np.linspace(math.log(1.), math.log(12000.), 2 if DIRECT else NT); dl = LG[1] - LG[0]; F0, F1 = np.empty((NT, len(b1))), np.empty((NT, len(b1)))           # each pair's own pull against distance, tabled once (the load on the machine asks for it)
    for k, x in enumerate(np.exp(LG)):
        d = np.full(len(b1), x); M1, M2 = np.maximum(menc(T["M1"], T["Rv1"], d), b1), np.maximum(menc(T["M2"], T["Rv2"], d), b2); F0[k] = M1 + M2
        if mode is not None: F1[k] = F0[k] - sign * push(d, b1, b2, M1 - b1, M2 - b2, s1, s2, *mt, A0[foot], mu, t, held, mode)
    I = np.arange(len(b1))
    def acc(r, S):
        if DIRECT:                                                                           # known answers: no table, MGP1's own order of steps
            d = np.sqrt((r * r).sum(1)); M1, M2 = np.maximum(menc(T["M1"], T["Rv1"], d), b1), np.maximum(menc(T["M2"], T["Rv2"], d), b2); p = M1 + M2
            if S: p = p - sign * push(d, b1, b2, M1 - b1, M2 - b2, s1, s2, *mt, A0[foot], mu, t, held, mode)
            return r * (-G * p / (d * d + eps * eps) / d + OL * H0 ** 2)[:, None]
        d2 = np.einsum("ij,ij->i", r, r); x = np.clip((.5 * np.log(d2) - LG[0]) / dl, 0, NT - 1.001); k = x.astype(np.intp); u = x - k; F = F1 if S else F0; p = (1 - u) * F[k, I] + u * F[k + 1, I]
        return r * (-G * p / (d2 + eps * eps) / np.sqrt(d2) + OL * H0 ** 2)[:, None]
    on = lambda i: mode is not None and i * T8 / n >= ton - 1e-9; a = acc(r, on(0))
    for i in range(n): v += .5 * h * a; r += h * v; a = acc(r, on(i + 1)); v += .5 * h * a
    return dict(T, r=r, v=v * (-1 if back else 1))
wd = lambda q: np.array([widths(project(q, seed=5 if k == 0 else 4 + k))[0][0] for k in range(13)])
heavy = lambda T: dict(T, M1=T["M1"] * AL, M2=T["M2"] * AL, Rv1=T["Rv1"] * AL ** (1 / 3), Rv2=T["Rv2"] * AL ** (1 / 3))
ROWS = {"main": {}, "held 3": dict(held=3.), "lag 0.5 Gyr": dict(ton=.5), "back first": {}, "halos times alpha": {}}
def fc(name, f):
    p = OUT + name + ".npy"
    if not os.path.exists(p): t0 = time.time(); x = f(); np.save(p + ".tmp.npy", x); os.replace(p + ".tmp.npy", p); print(name, x[0].round(1), f"{time.time()-t0:.0f} s", flush=True)
    return np.load(p)
if __name__ == "__main__":
    T = truepairs(); st = {"back first": None, "halos times alpha": heavy(T)}
    def start(r):
        if r == "back first" and st[r] is None: st[r] = run(T, None, back=True)
        return st.get(r, T)
    if sys.argv[1] == "known":
        z = np.load(os.path.join(C22, "..", "_external_data", "wgh1", "score.npz")); names = list(ROWS)[:4]; fc("none_alpha", lambda: wd(run(start("halos times alpha"), None)))
        for f, r, i in (("canonical", "main", 5), ("canonical", "main", 6), ("alt", "lag 0.5 Gyr", 6), ("canonical", "back first", 5), ("alt", "held 3", 5)): x = fc(f"known{'_direct' * DIRECT}_{f}_{r}_{i}", lambda: wd(run(start(r), "one", (2, 3.5)[i - 5], None, f, **ROWS[r]))); print(f, r, i, "largest difference from WGH1's stored widths, km/s:", np.abs(x - z["p"][FT.index(f), names.index(r), i]).max())
        for f in FT * (not DIRECT):
            for mu in (6.3, 10, 16): fc(f"one_{f}_{mu}", lambda: wd(run(T, "one", mu, None, f)))
        for f in FT * (not DIRECT): fc(f"inf_{f}", lambda: wd(run(T, "inf", 1000., None, f)))
    elif sys.argv[1] == "sabotage":
        for f in FT:
            for mu in (2, 3.5): fc(f"sab_{f}_0.8_{mu}", lambda: wd(run(T, "soft", mu, .8, f, sign=-1.)))
    else:
        t = float(sys.argv[2])
        for f in FT:
            for mu in MUS:
                for r in ROWS: fc(f"soft_{f}_{t:g}_{mu}_{r}", lambda: wd(run(start(r), "soft", mu, t, f, **ROWS[r])))
                for m in ("none", "full", "held"): fc(f"{m}_{f}_{t:g}_{mu}", lambda: wd(run(T, m, mu, t, f)))
