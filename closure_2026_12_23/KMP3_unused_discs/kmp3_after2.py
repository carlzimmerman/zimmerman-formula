#!/usr/bin/env python3
"""KMP3, AFTER THE FACT, second pass: distances, a leak through the error of the gas share, mass errors that go with crowding. python3 -B -W ignore kmp3_after2.py distance|leak|old   (canonical)
None of this votes. Information only. Adopts nothing; no gate word moves. kappa = 1/2 FITTED; not theory closed."""
from kmp3_lib import *
part = sys.argv[1]; a0 = A0["canonical"]; log = Log(f"kmp3_after2_{part}.out"); big = L.Big(); T = discs(); R = {}; log("AFTER THE FACT, canonical:", part)
def put(tag, r, names=NAMES): R[tag] = r; log(f"{tag:58s} " + line(r, names)); return r
def recmb(d): D = np.maximum((d.cz.values + 369.8 * (unit(d.ra, d.dec) @ unit(np.array([167.942]), np.array([-6.944]))[0])) / 70, 1); d = d.copy(); f = 2 * np.log10(D / d.D.values); d["D"] = D; d["lmhi"] += f; d["lms"] += f; d["mb"], d["x"] = L.mbx(d.lms, d.lmhi); return d[(d.mb >= 9) & (d.mb <= 11.5) & (d.D >= 20) & (d.D <= 120)]
if part == "distance":
    M = [Tab(recmb(T[t]), a0, big) for t in NAMES]; put("cz/70 distances", joint(M))
    for dD in (-25, -15, 15, 25):
        U, Y = [], []
        for p in M: D = p.D + dD; u = (D >= 10) & (D <= 132); N = np.zeros(len(D)); N[u] = big.count(unit(p.d.ra, p.d.dec)[u], D[u], [o for o, k in zip(p.own, u) if k]); U.append(u); Y.append(np.log10(1 + L.overmean(N, p.D, u)[0]))
        put(f"cz/70, crowding read {abs(dD)} Mpc {'nearer' if dD < 0 else 'farther'}", joint(M, U, Y))
    put("cz/70, line shape and size out", joint([Tab(recmb(T[t]).assign(size=lambda d: d["size"]), a0, big, extra=("shape", "size")) for t in NAMES])); put("cz/70, lone discs", joint(M, [flags(big, p.d)[0] for p in M])); put("cz/70, beyond 60 Mpc", joint(M, [p.D >= 60 for p in M]))
    P = [Tab(T[t], a0, big) for t in NAMES]; put("listed distances, crowding counted at cz/70", joint(P, None, [np.log10(1 + L.overmean(big.count(unit(p.d.ra, p.d.dec), recz, p.own), recz, p.use)[0]) for p in P for recz in [np.maximum((p.d.cz.values + 369.8 * (unit(p.d.ra, p.d.dec) @ unit(np.array([167.942]), np.array([-6.944]))[0])) / 70, 5)]]))
    o = [];
    for p in P[:2]: D = (p.d.cz.values + 369.8 * (unit(p.d.ra, p.d.dec) @ unit(np.array([167.942]), np.array([-6.944]))[0])) / 70; v = np.log10(p.D / np.maximum(D, 1)); Z = np.c_[p.y, p.X, dummies(p.g)]; q = np.linalg.lstsq(Z, v, rcond=None)[0]; yr = p.y - Z[:, 1:] @ np.linalg.lstsq(Z[:, 1:], p.y, rcond=None)[0]; o.append(f"{q[0]:+.4f} +- {(v - Z @ q).std() / np.sqrt((yr ** 2).sum()):.4f}")
    log("listed distance over cz/70, dex per unit of y at like mass and distance: T1, T2 " + ", ".join(o))
    dl = .02; S = []
    for p in P: d = p.d.copy(); f = 10 ** (dl * p.y); d["D"] *= f; d["lms"] += 2 * dl * p.y; d["lmhi"] += 2 * dl * p.y; d["mb"], d["x"] = L.mbx(d.lms, d.lmhi); S.append(d[(d.mb >= 9) & (d.mb <= 11.5)])
    g = joint([Tab(d, a0, big) for d in S])[-1]["q"] - joint(P)[-1]["q"]; q = joint(P)[-1]["q"]; log(f"distances stretched by {dl} dex per unit of y move the slope by {g:+.4f}: all of it needs {q / g * dl:.3f} dex, {100 * (10 ** (q / g * dl) - 1):.0f} per cent, or {80 * 70 * (10 ** (q / g * dl) - 1):.0f} km/s at 80 Mpc per unit of y")
elif part == "leak":
    P = [Tab(T[t], a0, big) for t in NAMES]; m = put("main", joint(P)); 
    def nox(p): X = p.X; x = p.d.x.values; z = (x - x.mean()) / x.std(); p.X = X[:, [i for i in range(X.shape[1]) if not (np.allclose(X[:, i], z) or np.allclose(X[:, i], z * z))]]; assert X.shape[1] - p.X.shape[1] == 2; p.clean(p.e); return p
    r = put("gas share not taken out at all", joint([nox(Tab(T[t], a0, big)) for t in NAMES])); v = np.var(np.concatenate([p.d.x - p.d.x.mean() for p in P])); full = r[-1]["q"] - m[-1]["q"]
    for e in (.10, .14, .20): log(f"   scatter of gas share {v ** .5:.3f} dex; if {e:.2f} of it is error, {e * e / v:.2f} of its part ({full:+.4f}) is left in: true slope about {m[-1]['q'] - full * (e * e / v) / (1 - e * e / v):+.4f}")
    def eddy(p):
        c = np.digitize(p.n, np.quantile(p.n, [1 / 3, 2 / 3])); e = np.empty(len(p.d)); 
        for i in range(3): k = c == i; l, p.S[k] = L.forecast(p.d[k], "F", a0); e[k] = p.lv[k] - l
        p.e = e; p.clean(e); return p
    put("mass errors allowed for inside each third of crowding", joint([eddy(Tab(T[t], a0, big)) for t in NAMES]))
    lean = NUM["lean"]
    def nolean(p): p.e = p.lv - lean * p.d.x.values - p.ll; p.clean(p.e); return p
    put("the width rule's lean on gas share left off", joint([nolean(Tab(T[t], a0, big)) for t in NAMES]))
elif part == "old":
    a = B.atlas(); tree = cKDTree(B.unit(a.ra, a.dec)); q = lambda *k: 0; F, A = B.fashi(a, tree, log=q), B.alfalfa(a, tree, log=q); o = []
    for d, tel in ((F, "F"), (A, "A")): d = d[(d.D >= 20) & (d.D <= 120)].reset_index(drop=True); d["tel"], d["own"], d["egas"] = tel, 0., pd.to_numeric(d.egas); o.append(d)
    P = [Tab(d, a0, big) for d in o] + [Tab(T[t], a0, big) for t in NAMES]; nm = ("old FASHI", "old ALFALFA") + NAMES; put("all radio discs in one fit, the same cubes for all", joint(P), nm); fl = [flags(big, p.d)[0] for p in P]; put("   lone", joint(P, fl), nm); put("   cz/70 distances", joint([Tab(recmb(p.d), a0, big) for p in P]), nm)
    P2 = [Tab(p.d.assign(size=np.log10(a.d26.values[p.d.k] * p.d.D), shape=np.clip(np.log10(np.maximum(p.d.W20.astype(float).fillna(0), p.d.W) / p.d.W), 0, .6)), a0, big, extra=("shape", "size")) for p in P]; put("   line shape and size out", joint(P2), nm)
    near = [cKDTree(np.concatenate([p.pos for p in P[:2]])).query(p.pos)[0] for p in P[2:]]; put("new discs more than 5 Mpc from any old one", joint(P[2:], [n > 5 for n in near])); put("new discs within 5 Mpc of an old one", joint(P[2:], [n <= 5 for n in near]))
log.close(); json.dump(R, open(os.path.join(HERE, f"kmp3_after2_{part}.json"), "w"), indent=1, default=float)
