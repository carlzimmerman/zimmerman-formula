#!/usr/bin/env python3
"""KMP3 controls K1 to K3, on shuffled or made-up misses only; the real misses are never set beside crowding here.   python3 -B -W ignore kmp3_check.py canonical|alt"""
from kmp3_lib import *
ft = sys.argv[1]; a0 = A0[ft]; log = Log(f"kmp3_check_{ft}.out"); big = L.Big(); T = discs(); P = [Tab(T[t], a0, big) for t in NAMES]; rng = np.random.default_rng(3001); R = {}
log(f"[{ft}] discs " + ", ".join(f"{t} {len(p.d)} (" + " ".join(f"{a}{int((p.d.tel == a).sum())}" for a in "FAC") + f"; beyond +-3 spreads {100 * np.mean(np.abs(p.u_) > 2.9):.1f} per cent; spread {np.median(p.s):.4f}, S {np.median(p.S):.3f}, y {p.y.std():.3f})" for t, p in zip(NAMES, P)))
for t, p in zip(NAMES, P): lo, co = flags(big, p.d); log(f"   {t}: lone {lo.sum()}, companions {co.sum()}, own 2MRS entries within 300 / 1000 km/s {sum(map(bool, p.own))} / {sum(map(bool, near_own(big, p.d, 1000)))}, line shape known {int(p.d.W20.notna().sum())}, mean level of the miss {np.median(p.e):+.4f}")
SL = [p.slope(boot=False) for p in P]; H = [s.shuf(1000, seed=9 + i) for i, s in enumerate(SL)]; w = np.array([1 / h.std() ** 2 for h in H]); w /= w.sum(); er = float(sum(a * h for a, h in zip(w, H)).std()); log(f"error by shuffles alone {er:.4f}; weights {w.round(2).tolist()}")
def fake(p, q): return p.X @ p.b + p.u_[perm(p.g, rng)] * p.s + q * p.S * p.y
def take(p, e): X = takeout(p.X, p.k, p.g, e); return X[0] * X[1] / p.s
def made(q, n): return np.array([[s.q(take(p, fake(p, q))) for s, p in zip(SL, P)] for _ in range(n)])
z = made(0, 200) @ w / er; R["K1"] = dict(mean=z.mean(), sd=z.std(), n3=int((abs(z) >= 3).sum())); ok1 = abs(z.mean()) * 200 ** .5 / z.std() < 3 and R["K1"]["n3"] <= 3; log(f"K1 200 shuffles: mean z {z.mean():+.3f} (scatter {z.std():.2f}), |z| >= 3 in {R['K1']['n3']}: {'PASS' if ok1 else 'FAIL'}")
ok2 = True
for q in (-.133, .133): m = made(q, 60); b = m.mean(0) / q; j = float((m @ w).mean() / q); ok2 &= .85 <= j <= 1.15; R[f"K2 {q}"] = dict(back=j, each=b.tolist()); log(f"K2 planted {q:+.3f}: comes back at {j:.3f} (tables {b.round(2).tolist()})")
log(f"K2: {'PASS' if ok2 else 'FAIL'}")
def sky(p, move):
    d = p.d.copy(); r = p.u_ * p.s; e = np.empty(len(d))
    for i in np.unique(p.k): k = np.where(p.k == i)[0]; e[k] = rng.choice(r[k], len(k))
    lv = L.loglaw(d.lms.values, d.lmhi.values, a0) + e; dv = rng.normal(size=len(d)) * np.minimum(250 * np.sqrt(1 + p.n), 800) * move; D = np.maximum(p.D + dv / 70., 1.); f = 2 * np.log10(D / p.D); d["D"] = D; d["lms"] += f; d["lmhi"] += f; d["mb"], d["x"] = L.mbx(d.lms, d.lmhi); d["cz"] = d.cz + dv
    c = ((D >= 20) & (D <= 120) & (d.mb >= 9) & (d.mb <= 11.5) & (d.lmhi > 7)).values; q = Tab(d[c], a0, big, lv=lv[c]); return q.slope(boot=False).q()
for lab, mv in (("moved", 1), ("not moved", 0)): m = np.array([[sky(p, mv) for p in P] for _ in range(60)]); j = m @ w; R["K3 " + lab] = [j.mean(), j.std() / 60 ** .5]; log(f"K3 {lab}: made-up slope {j.mean():+.4f} +- {j.std() / 60 ** .5:.4f} (tables {m.mean(0).round(3).tolist()})")
ok3 = R["K3 moved"][0] > -.133 / 3; log(f"K3: {'PASS' if ok3 else 'FAIL'}"); R["pass"] = bool(ok1 and ok2 and ok3); log.close(); json.dump(R, open(os.path.join(HERE, f"kmp3_check_{ft}.json"), "w"), indent=1, default=float)
