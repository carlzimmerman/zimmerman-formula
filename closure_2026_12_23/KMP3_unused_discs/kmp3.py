#!/usr/bin/env python3
"""KMP3, the reading: python3 -B -W ignore kmp3.py main|rows|side|tail canonical|alt
Refuses unless the rules are committed and the controls of that footing passed. Information only. Adopts nothing; no gate word moves. kappa = 1/2 FITTED; not theory closed."""
from kmp3_lib import *; import subprocess
part, ft = sys.argv[1:3]; a0 = A0[ft]; g_ = lambda *a: subprocess.run(["git", "-C", HERE, *a], capture_output=True, text=True).stdout.strip()
assert g_("log", "-1", "--format=%h", "--", "FROZEN_CRITERIA.md") and not g_("status", "--porcelain", "--", "FROZEN_CRITERIA.md"), "rules not committed"
assert json.load(open(os.path.join(HERE, f"kmp3_check_{ft}.json")))["pass"], "controls failed"
log = Log(f"kmp3_{part}_{ft}.out"); big = L.Big(); T = discs(); R = {}
mk = lambda f=lambda d: d, **k: [Tab(f(T[t]), a0, big, **k) for t in NAMES]
def put(tag, r, show=True):
    R[tag] = r
    if show: log(f"[{ft}] {tag:44s} " + line(r)); 
    return r
def many(P, make, seed=5):
    """joined number of any Slope made from each table with the same cubes"""
    n = np.cumsum([0] + [len(p.d) for p in P]); dr = cubes(np.concatenate([p.pos for p in P])); return L.result([make(p, [(c[n[i]:n[i + 1]], C) for c, C in dr]) for i, p in enumerate(P)], seed)
M = mk()
if part == "main":
    r = put("MAIN", joint(M)); q, e = r[-1]["q"], r[-1]["err"]; log(f"[{ft}] WORD: {word(q, e)}   ({(q + .133) / e:+.2f} errors from -0.133; {(q + .063) / e:+.2f} from -0.063)")
    for lab, dD in (("K4 25 Mpc nearer", -25), ("K4 25 Mpc farther", 25)):
        U, Y = [], []
        for p in M: D = p.D + dD; u = (D >= 10) & (D <= 132); N = np.zeros(len(D)); N[u] = big.count(unit(p.d.ra, p.d.dec)[u], D[u], [o for o, k in zip(p.own, u) if k]); U.append(u); Y.append(np.log10(1 + L.overmean(N, p.D, u)[0]))
        put(lab, joint(M, U, Y))
    b = [(-.133, .026), (-.031, .070), (q, e)]; w = np.array([1 / x[1] ** 2 for x in b]); m = float(w @ [x[0] for x in b] / w.sum()); log(f"[{ft}] S5 all radio discs, old, fresh row and these: {m:+.4f} +- {w.sum() ** -.5:.4f}"); R["S5"] = [m, w.sum() ** -.5]
elif part == "rows":
    put("v1 edge-on discs out", many([Tab(T["T1"], a0, big), Tab(T["T3"][~T["T3"].steep], a0, big)], lambda p, dr: p.slope(draws=dr)), False); log(f"[{ft}] {'v1 edge-on discs out':44s} " + line(R["v1 edge-on discs out"], ("T1", "T3")))
    put("v2 signal to noise 15 up", joint(mk(lambda d: d[d.snr >= 15]))); put("v3 SDSS tilt differs by 8 degrees: out", joint(mk(lambda d: d[~((d.i_sdss.astype(float) - d.inc).abs() > 8)]))); put("v4 beyond 60 Mpc", joint(mk(lambda d: d[d.D >= 60])))
    put("v5 most crowded tenth out", joint(M, [p.n <= np.quantile(p.n, .9) for p in M])); put("v6 beyond 3 spreads dropped", joint(mk(how=("drop", 3.)))); put("v7 tilt 60 up", joint(mk(lambda d: d[d.inc >= 60]))); put("v8 dec and its square out", joint(mk(dec2=True))); put("v9 own entry out to 1,000 km/s", joint(mk(own_dv=1000.)))
    F = many([Tab(T[t][T[t].tel == "F"], a0, big) for t in ("T1", "T2")], lambda p, dr: p.slope(draws=dr)); R["FASHI only"] = F; log(f"[{ft}] {'FASHI discs only, to set beside v10':44s} " + line(F, ("T1", "T2")))
elif part == "side":
    put("S1 line shape and size out", joint(mk(extra=("shape", "size")))); put("S1a line shape out", joint(mk(extra=("shape",)))); put("S1b size out", joint(mk(extra=("size",))))
    fl = [flags(big, p.d) for p in M]; r = put("S2 lone discs, slope", joint(M, [a for a, _ in fl])); log(f"[{ft}]    word of the lone slope against -0.135: {word(r[-1]['q'], r[-1]['err'], -.135)}")
    def step(p, dr, fl_=dict(zip(map(id, M), fl))): lo, co = fl_[id(p)]; k = lo | co; return L.Slope(p.u_[k], co[k] / p.S[k], p.S[k], p.s[k], np.c_[p.X, p.S * p.y][k], p.g[k], p.pos[k], draws=[(c[k], C) for c, C in dr])
    r = put("S2 step, companions less lone (log speed)", many(M, step)); log(f"[{ft}]    step {r[-1]['q']:+.4f} +- {r[-1]['err']:.4f} in log speed")
    P1 = mk(extra=("shape", "size")); put("S2 lone discs, line shape and size out", joint(P1, [a for a, _ in fl])); put("S4 signal to noise 30 up", joint(M, [p.d.snr.values >= 30 for p in M])); put("S4 signal to noise below 30 (T3 lists none)", many(M[:2], lambda p, dr: p.slope(p.d.snr.values < 30, draws=dr)), False); log(f"[{ft}] {'S4 signal to noise below 30':44s} " + line(R["S4 signal to noise below 30 (T3 lists none)"], ("T1", "T2")))
elif part == "tail":
    raw = mk(how=("as", 0)); fl = [flags(big, p.d)[0] for p in M]; H = (("as they are", ("as", 0)), ("pulled in at 3", ("in", 3.)), ("dropped at 3", ("drop", 3.)), ("dropped at 2", ("drop", 2.))); rng = np.random.default_rng(3003); n = np.cumsum([0] + [len(p.d) for p in M]); dr = cubes(np.concatenate([p.pos for p in M]))
    for who, use in (("all", [np.ones(len(p.d), bool) for p in M]), ("lone", fl)):
        w = np.array([1 / o["err"] ** 2 for o in joint(M, use)[:-1]]); w /= w.sum(); O = {}
        for lab, h in H:
            P = mk(how=h); S = [p.slope(use[i], draws=[(c[n[i]:n[i + 1]], C) for c, C in dr]) for i, p in enumerate(P)]; q = float(w @ [s.q() for s in S]); b = sum(a * s.bq() for a, s in zip(w, S)); G = []
            for _ in range(20):
                z = 0.
                for i, (p, r) in enumerate(zip(P, raw)):
                    e0 = r.X @ r.b + r.u_[perm(r.g, rng)] * r.s; v = [];
                    for a in (0., -.133): p.clean(e0 + a * p.S * p.y); v.append(p.slope(use[i], boot=False).q())
                    z += w[i] * (v[1] - v[0]) / -.133
                G.append(z)
            g = float(np.mean(G)); O[lab] = (q / g, b / g); R[f"{who}|{lab}"] = dict(q=q, back=g, true=q / g, err=float(np.median(b.std(1)) / g)); log(f"[{ft}] S3 {who:5s} misses {lab:15s} slope {q:+.4f}, a shift of all alike comes back at {g:.2f}: {q / g:+.4f} +- {R[f'{who}|{lab}']['err']:.4f}")
        d = O["pulled in at 3"][0] - O["dropped at 2"][0]; ed = float(np.median((O["pulled in at 3"][1] - O["dropped at 2"][1]).std(1))); a = R[f"{who}|dropped at 2"]; R[f"{who}|diff"] = [d, ed]; log(f"[{ft}] S3 {who:5s} pulled in at 3 less dropped at 2: {d:+.4f} +- {ed:.4f} -> {'TAIL' if d <= -2 * ed else 'ALIKE' if a['true'] <= -3 * a['err'] else 'CANNOT TELL'}")
    for t, p, k in zip(NAMES, raw, fl):
        for lab, v in (("too slow", p.u_ < -2), ("too fast", p.u_ > 2)): Z = np.c_[p.y, p.X, dummies(p.g)][k]; b = np.linalg.lstsq(Z, v[k] * 1., rcond=None)[0][0]; yr = p.y[k] - Z[:, 1:] @ np.linalg.lstsq(Z[:, 1:], p.y[k], rcond=None)[0]; log(f"[{ft}]    {t} lone discs {lab}: share {v[k].mean():.3f}, more per unit of y {b:+.3f} +- {v[k].std() / np.sqrt((yr ** 2).sum()):.3f}")
log.close(); json.dump(R, open(os.path.join(HERE, f"kmp3_{part}_{ft}.json"), "w"), indent=1, default=float)
