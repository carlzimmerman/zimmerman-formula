"""STW1 A1, second program, one more reading after the words, no vote: PLG1's lines 1 to 3 on FASHI's discs that PLG1 did not use.
    nice -n 5 python3 -B -W ignore b_stw1_a1_new.py parta | known | read | join        in that order (STW1_A1_WORK as for b_stw1_a1.py, whose lists it uses)
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import inspect, json, os, sys
import numpy as np, pandas as pd
import b_stw1_a1 as Q
from b_stw1_a1 import L, WORK, HERE, EXT, END, inrange, share, plg1, fn, OUT, say, u10
SI = 1e6 / 3.0856776e19; DR = 200
def wm(x, w): k = np.argsort(x); c = np.cumsum(w[k]); h = c[-1] / 2; i = np.searchsorted(c, h); return .5 * (x[k[i]] + x[k[min(i + 1, len(k) - 1)]]) if c[i] == h else x[k[i]]          # middle, each row counted w times
class Set:
    """discs with speed, ordinary speed squared, ring, weight, DESI's star mass, ordinary mass, gas share; kind 0 radio, 1 DESI"""
    def __init__(s, lv, own, b, w, lmd, mb, x, kind=None): s.lv, s.own, s.b, s.w, s.lmd, s.mb, s.x = (np.asarray(q, float) for q in (lv, own, b, w, lmd, mb, x)); s.kind = np.zeros(len(s.lv), int) if kind is None else kind; s.kinds = np.unique(s.kind); s.g = s.own / s.b; s.cl = np.digitize(s.lmd, EF) - 1
    def fores(s, ab, g): h = g["halo_v2"](ab[0] + ab[1] * (s.lmd - 10.4), s.b); return [.5 * L(s.own + h), .5 * L(s.own + g["squeeze"](h, s.own))]
def lawv(s, la, i): g = s.g[i]; return .5 * L((g + np.sqrt(g * g + 4 * g * 10 ** la / SI)) / 2 * s.b[i])
def level(s, v, w, sel=None):
    k = w > 0; k = k if sel is None else k & sel; I = [np.flatnonzero(k & (s.kind == q)) for q in s.kinds]; I = [i for i in I if len(i)]; lo, hi = -13., -8.
    for _ in range(22):
        m = (lo + hi) / 2; lo, hi = (m, hi) if np.mean([wm(v[i] - lawv(s, m, i), w[i]) for i in I]) > 0 else (lo, m)
    return (lo + hi) / 2
def climb(s, v, w):
    a, m = [], []
    for c in range(6):
        k = (s.cl == c) & (w > 0)
        if k.sum() < 5: continue
        a.append(level(s, v, w, s.cl == c)); m.append(np.mean([wm(s.mb[k & (s.kind == q)], w[k & (s.kind == q)]) for q in s.kinds if (k & (s.kind == q)).any()]))
    return np.polyfit(m, a, 1)[0], a
def gas(s, v, w, la):
    """PLG1's gas slope with weights: Huber's fit of speed less the law's on steps of 0.25 dex in ordinary mass, mass inside a step, gas share"""
    k = (s.kind == 0) & (s.mb >= 9) & (s.mb < 11.5) & (w > 0); i = np.flatnonzero(k); y = v[i] - lawv(s, la, i); j = np.floor((s.mb[i] - 9) / .25).astype(int); A = np.column_stack([(j == q) * 1. for q in np.unique(j)] + [s.mb[i] - (9.125 + .25 * j), s.x[i]]); f = np.ones(len(i)); W = w[i]
    for _ in range(60):
        t = np.sqrt(f * W); p = np.linalg.lstsq(A * t[:, None], y * t, rcond=None)[0]; r = y - A @ p; c = 1.4826 * wm(np.abs(r - wm(r, W)), W) + 1e-12; n = np.minimum(1, 1.345 * c / np.maximum(np.abs(r), 1e-15))
        if np.abs(n - f).max() < 1e-5: break
        f = n
    return p[-1]
def again(s, rng): m = np.zeros(len(s.lv)); [np.add.at(m, rng.choice(i, len(i)), 1) for i in (np.flatnonzero(s.kind == q) for q in s.kinds)]; return m * s.w
EF = np.load(os.path.join(Q.PLG, "plg1_light.npz"))["EF"]
def radio_set(R, corrected, weight, line):
    ms, lv, x = (R.msk, R.lvk, R.xk) if corrected else (R.lms, R.lv0, R.x0); ms, hi = ms.values, R.lmhi.values; b = Q.ring(hi); return Set(lv, Q.simple(ms, hi, b), b, R.wt.values if weight else np.ones(len(R)), np.polyval(line, ms - 10.4), L(10 ** ms + 1.33 * 10 ** hi), x)

def parta():
    o = {}
    for lt in ("frozen", "both"):
        g = plg1(fn("corrected"), lt); q, _ = g["partA"](); D = g["D"]; o[lt] = dict(line=q["line"], e1=q["e"]["L1"], e2=q["e"]["L2"], d=q["d"], dc=q["dclimb"], cs=q["climb_spin"], cl=q["climb_light"], a=q["a0_spin"]); own, mb = g["own_v2"](), g["mb_of"](); r = g["RAD_"]
        u = D.assign(own=own, mb_=mb, b=g["BR"], v=g["VOBS"], kd=np.where(r, 0, 1)); w = u.groupby("k").size(); u = u.drop_duplicates("k"); s = Set(u.v, u.own, u.b, w.reindex(u.k).values, u.lmd, u.mb_, u.x.fillna(0), u.kd.values)
        F = s.fores(q["line"], g); c0 = climb(s, s.lv, s.w)[0]; h = np.mean([climb(s, f, s.w)[0] for f in F]); a0_ = level(s, s.lv, s.w); say(f"   light {lt}: this program's weighted reading of the corrected list against PLG1's program: a0 {u10(a0_):.4f} and {q['a0_spin'] * 1e10:.4f}, climb of speeds {c0:+.4f} and {q['climb_spin']:+.4f}, of halos {h:+.4f} and {q['climb_light']:+.4f}; line {q['line'][0]:.3f}, {q['line'][1]:.3f}"); assert abs(c0 - q["climb_spin"]) < .01 and abs(h - q["climb_light"]) < .01
        rng = np.random.default_rng(21); e = []
        for _ in range(DR): m = again(s, rng); a = climb(s, s.lv, m)[0]; e.append((a, np.mean([climb(s, f, m)[0] for f in F]) - a, level(s, s.lv, m)))
        e = np.std(e, 0, ddof=1); t, t2 = np.hypot(o[lt]["e2"], e[0]), np.hypot(o[lt]["e2"], e[1]); o[lt].update(redraw=e[0], redraw_diff=e[1]); say(f"      {len(s.lv)} discs drawn again {DR} times, each with its weight: climb of speeds +- {e[0]:.3f}, halos less speeds +- {e[1]:.3f}, a0 +- {e[2]:.3f}; L2 {q['dclimb']:+.3f} +- {q['e']['L2']:.3f} = {abs(q['dclimb']) / q['e']['L2']:.2f} errors; with the redraws of the climb {t:.3f} = {abs(q['dclimb']) / t:.2f}; with those of the difference {t2:.3f} = {abs(q['dclimb']) / t2:.2f}")
    json.dump(o, open(os.path.join(WORK, "parta.json"), "w"))
def known():
    R = pd.read_pickle(os.path.join(WORK, "radio.pkl")); src = inspect.getsource(Q.sky); a = "rng.normal(0, scat, m); q[\"W\"]"; assert src.count(a) == 1; good = True
    for plant in (0., -.05):
        sp = dict(Q.__dict__); exec(src.replace(a, f"rng.normal(0, scat, m) + ({plant}) * share(ms, q.lmhi.values); q[\"W\"]"), sp); o = []
        for i in range(6):
            M = inrange(sp["sky"](R, -10.15, np.random.default_rng(300 + i), scat=.05)); r = []
            for c, w, X in ((False, False, M), (True, True, M[M.snb >= 8])): s = radio_set(X, c, w, (1., 10.4)); r.append(gas(s, s.lv, s.w, level(s, s.lv, s.w)))
            o.append(r)
        o = np.array(o); m, e = o.mean(0), o.std(0, ddof=1); ok = abs(m[1] - plant) < .01; good &= ok; say(f"   {'PASS' if ok else 'FAIL'} gas slope planted {plant:+.3f}, six made-up surveys: as found {m[0]:+.4f} ({e[0]:.4f}), after the recipe {m[1]:+.4f} ({e[1]:.4f})")
    json.dump(bool(good), open(os.path.join(WORK, "known.json"), "w"))
def read():
    assert json.load(open(os.path.join(WORK, "known.json"))), "the known answer failed: no reading"
    P = json.load(open(os.path.join(WORK, "parta.json"))); g = plg1(fn("unchanged"), "frozen"); R = pd.read_pickle(os.path.join(WORK, "radio.pkl")); old = pd.read_pickle(os.path.join(EXT, "lsp1", "spinners.pkl")); old = old[old.kind == "radio"].set_index("k"); own = R.k.isin(old.index); R["lmdesi"] = R.k.map(old.lmd); O = R[own]; O8 = O[O.snb >= 8]; U = inrange(R[~own & (R.tel == "F")]); fit = np.polyfit(O8.msk - 10.4, O8.lmdesi, 1); fit0 = np.polyfit(O.lms - 10.4, O.lmdesi, 1)
    say(f"   DESI's star mass = {fit[1]:.3f} + {fit[0]:.3f} (own corrected log star mass - 10.4), from {len(O8)} of PLG1's radio discs, scatter {np.std(O8.lmdesi - np.polyval(fit, O8.msk - 10.4)):.3f}; for the uncorrected masses {fit0[1]:.3f} + {fit0[0]:.3f}")
    I = inrange(O); V = [("new discs, recipe", U[U.snb >= 8], 1, fit), ("new discs, cut at 12", U[U.snb >= 12], 1, fit), ("new discs, cut at 20", U[U.snb >= 20], 1, fit), ("new discs as found", U, 0, fit0), ("PLG1's own radio discs, recipe", I[I.snb >= 8], 1, fit)]
    for t, X, c, l in V:
        s = radio_set(X, c, c, l); F = {k: s.fores(P[k]["line"], g) for k in P}; one = lambda m: (level(s, s.lv, m), climb(s, s.lv, m)[0]); a, (b, ac) = level(s, s.lv, s.w), climb(s, s.lv, s.w); G = gas(s, s.lv, s.w, a); H = {}
        for k in P: la = [level(s, f, s.w) for f in F[k]]; cl = [climb(s, f, s.w) for f in F[k]]; H[k] = np.mean(la), np.mean([q[0] for q in cl]), np.mean([gas(s, f, s.w, np.mean(la)) for f in F[k]]), np.mean([q[1] for q in cl], 0)
        rng = np.random.default_rng(8); e = []
        for _ in range(DR): m = again(s, rng); x = level(s, s.lv, m); e.append((x, climb(s, s.lv, m)[0], gas(s, s.lv, m, x)))
        e = np.std(e, 0, ddof=1); say(f"   {t}, {len(X)} discs; in the six classes {[int((s.cl == q).sum()) for q in range(6)]}"); say(f"      speeds: a0 {u10(a):.3f} ({e[0]:.3f} dex); climb {b:+.3f} +- {e[1]:.3f}; gas slope {G:+.4f} +- {e[2]:.4f}; a0 by class " + " ".join(f"{u10(q):.3f}" for q in ac))
        for k in P: h = H[k]; e1, e2 = P[k]["e1"], P[k]["e2"]; t2 = np.hypot(e2, e[1]); say(f"      halos, light {k:6s}: 1 level a0 {u10(h[0]):.3f}, less speeds {h[0] - a:+.3f} +- {e1:.3f} = {abs(h[0] - a) / e1:.2f} errors | 2 climb {h[1]:+.3f}, less speeds {h[1] - b:+.3f} +- {e2:.3f} = {abs(h[1] - b) / e2:.2f} errors ({abs(h[1] - b) / t2:.2f} with the redraws) | 3 gas {h[2]:+.4f}, less speeds {h[2] - G:+.4f} | by class " + " ".join(f"{u10(q):.3f}" for q in h[3]))
def join():
    o = ["PLG1's lines 1 to 3 on FASHI's discs PLG1 did not use; after the reading, no vote"] + [t + "\n" + open(os.path.join(WORK, f"new_{n}.txt")).read() for n, t in (("parta", "PART A ON THE CORRECTED LIST, and its climb with the discs drawn again"), ("known", "KNOWN ANSWER for the gas slope"), ("read", "READING; a0 in 1e-10, steps in dex"))]; open(os.path.join(HERE, "b_stw1_a1_new.out"), "w").write("\n".join(o) + "\n" + END + "\n")
if __name__ == "__main__":
    n = sys.argv[1]; globals()[n]()
    if n != "join": open(os.path.join(WORK, f"new_{n}.txt"), "w").write("\n".join(OUT) + "\n")
