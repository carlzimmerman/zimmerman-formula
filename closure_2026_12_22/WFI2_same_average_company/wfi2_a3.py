"""WFI2 addendum A3 (post hoc): how much of what fell in do red galaxies hold? kappa = 1/2, 5.41 and L* are FITTED; footings never pooled."""
import json, os, time, multiprocessing as mp
import wfi2_lib as L
NS = (1.15, 2., 3., 4., 6., 8.); L.WORLDS = [("IN", "canonical", 0.)] + [("LAW", f, N) for f in L.FT for N in NS]
import numpy as np, wfi2 as M, wfi2_a2 as A2
from scipy.spatial import cKDTree
SM, NR = L.SM, L.NR; L.WORLDS = [("IN", "canonical", 0.)] + [("LAW", f, N) for f in L.FT for N in NS]
def curve(PS, bl, w): 
    """red classes in world w: company, speed, pairs, all with weight one"""
    nb = PS[0]["nb"]; H = np.zeros((NR, nb)); K, n = np.zeros(NR), np.zeros(NR)
    for P, b in zip(PS, bl): r = ~b; K += np.bincount(P["ir"][r], P["net"][r], NR); n += np.bincount(P["ir"][r], minlength=NR); k = np.flatnonzero(r[P["I"]]); H += np.bincount(P["ir"][P["I"][k]] * (nb + 1) + P["b"][w][k], minlength=NR * (nb + 1)).reshape(NR, nb + 1)[:, :nb]
    return K / n, np.array([L.fith(h, 1500.)[0] for h in H]), H.sum(1)
def job(z):
    s, a = z; PS = M.SIM[s]; Rq = np.array(json.load(open(os.path.join(L.HERE, "wfi2.json")))["q"][SM.index(s)]); best = None
    for m in np.arange(0, np.sqrt(1 - a * a) - .01, .1):
        bl = [A2.colours(P, m, a, 40 + k, M.SH[s]) for k, P in enumerate(PS)]; q = L.table(PS, bl, M.ones(PS), [0])["q"]; d = ((q - Rq) ** 2).sum()
        if best is None or d < best[0]: best = (d, m, bl)
    return best[1], [curve(PS, best[2], w) for w in range(len(L.WORLDS))]
def missed():
    """share of the excess of targets round the hosts that has a redshift"""
    ra, de, z, lm, q, fl, gr, ap = L.cat(); ms = (fl == 0) | (fl == -1); u = np.c_[np.cos(np.radians(de)) * np.cos(np.radians(ra)), np.cos(np.radians(de)) * np.sin(np.radians(ra)), np.sin(np.radians(de))]; DA = L.dist(z) / (1 + z); T = L.cached("data", L.data); H = np.flatnonzero(ms & (z > .02) & (z < .20) & (lm >= 10.15) & (lm < 11.85)); assert np.array_equal(lm[H], T["lm"]); tr = cKDTree(u); out = {}
    for s in SM:
        P = M.SKY[s]; idx = SKYH[s]
        for c in (False, True):
            h = H[idx[P["blue"] == c]]; h = h[np.random.default_rng(3).permutation(len(h))[:12000]]; n = []
            for lo, hi in ((30, 300), (300, 500), (700, 1000)):
                a = tr.query_ball_point(u[h], hi / 1e3 / DA[h], workers=4); b = tr.query_ball_point(u[h], lo / 1e3 / DA[h], workers=4); x = np.concatenate([np.array(v, int) for v in a]); y = np.concatenate([np.array(v, int) for v in b]); n.append([len(x) - len(y), ms[x].sum() - ms[y].sum()])
            n = np.array(n, float); A = np.array([300 ** 2 - 900, 500 ** 2 - 300 ** 2, 1000 ** 2 - 700 ** 2], float); e = n[:2] - n[2] * (A[:2] / A[2])[:, None]; out[(s, c)] = (e[:, 1] / e[:, 0], e.sum(0)[1] / e.sum(0)[0], n[2][1] / n[2][0], np.sqrt(e.sum(0)[1] * (1 - .8)) / e.sum(0)[0])
    return out
if __name__ == "__main__":
    t0 = time.time(); os.chdir(L.HERE); out = []; say = lambda t: (print(t, flush=True), out.append(t)); M.init("real"); T = L.cached("data", L.data); SKYH = {}
    for s in SM:       # the hosts kept by prep, in its order
        lm = T["lm"]; near = np.zeros(len(lm), bool); near[T["I"][T["lmj"] - lm[T["I"]] > -.15]] = True; SKYH[s] = np.flatnonzero(~near & T["ok"] & (T["z"] > L.ZR[s][0]) & (T["z"] < L.ZR[s][1]) & (lm >= L.RED[0]) & (lm < L.RED[-1])); assert np.array_equal(lm[SKYH[s]], M.SKY[s]["lm"])
    J = [(s, a) for s in SM for a in (0., .3, .6)]
    with mp.get_context("spawn").Pool(5, A2.init) as p: X = dict(zip(J, p.map(job, J, 1)))
    ms = missed(); F = {}; G = {}
    for s in SM: say(f"{s}: share of the neighbours' excess with a redshift, red hosts {ms[(s, False)][1]:.3f} +- {ms[(s, False)][3]:.3f} (30-300 kpc {ms[(s, False)][0][0]:.3f}, 300-500 {ms[(s, False)][0][1]:.3f}), blue {ms[(s, True)][1]:.3f} +- {ms[(s, True)][3]:.3f} ({ms[(s, True)][0][0]:.3f}, {ms[(s, True)][0][1]:.3f}); ring {ms[(s, False)][2]:.3f}")
    for back in (False, True):
        tot = {}
        for s in SM:
            P = M.SKY[s]; keep = M.KP[s]; k0 = np.log(L.MEAS / ms[(s, False)][1]) if back else 0.; r = L.table([P], [P["blue"]], M.ones([P]), [0], 0., keep); lk = np.log(np.maximum(r["Kr"], 1e-3)) + k0; w = np.where(keep, r["pr"], 0.)
            bt = [L.table([P], [P["blue"]], [np.random.default_rng([8, i]).poisson(1., P["N"]).astype(float)], [0], 0., keep) for i in range(100 if back else 300)] if back is False else BT[s]
            if not back: globals().setdefault("BT", {})[s] = bt
            for wd in range(len(L.WORLDS)):
                v = []
                for a in (0., .3, .6): K, S, n = X[(s, a)][1][wd]; g = (K > .02) & np.isfinite(S); p = np.polyfit(np.log(K[g]), np.log(S[g]), 2, w=np.sqrt(n[g])); f = lambda kk, ss: np.nansum(w * (np.log(ss) - np.polyval(p, kk))) / w.sum(); v.append((f(lk, r["sr"]), np.std([f(np.log(np.maximum(b["Kr"], 1e-3)) + k0, b["sr"]) for b in bt])))
                    
                m = np.array([z[0] for z in v]); tot.setdefault(wd, []).append((m.mean(), np.hypot(v[0][1], np.ptp(m) / 2)))
                if wd == 0: say(f"{'neighbours put back' if back else 'as observed'} {s}: speed against the simulated red curve " + " ".join(f"{z:+.3f}" for z in m) + f" for late-halo link 0, .3, .6 (halo-mass strength {', '.join(f'{X[(s, a)][0]:.1f}' for a in (0., .3, .6))}); mass f {np.exp(2 * m.mean()):.2f} +- {2 * np.exp(2 * m.mean()) * tot[0][-1][1]:.2f}")
        for wd in range(len(L.WORLDS)): t = np.array(tot[wd]); wt = 1 / t[:, 1] ** 2; mu = (t[:, 0] * wt).sum() / wt.sum(); f = np.exp(2 * mu); e = np.hypot(2 * f * wt.sum() ** -.5, .05 * f); F[(back, wd)] = (f, e); nm = L.WORLDS[wd]; say(f"   {'put back' if back else 'as observed'}, all samples: {'what fell in' if wd == 0 else f'law, {nm[1]}, fed by {nm[2]} star masses'}: f {f:.2f} +- {e:.2f}, chi-square between samples {((t[:, 0] - mu) ** 2 * wt).sum():.1f} for 2")
    f, e = F[(True, 0)]; word = "CANNOT TELL" if e > .15 else "RED GALAXIES HOLD LESS" if f < 1 - 2 * e else "RED GALAXIES HOLD MORE" if f > 1 + 2 * e else "RED GALAXIES HOLD WHAT FELL IN"; say(f"word: {word}")
    say("blue offsets with missed neighbours put back: " + " ".join(f"{np.log(r['sb'][0, i]) - np.polyval(r['p'], np.log(r['Kb'][i]) + np.log(ms[(s, False)][1] / ms[(s, True)][1])):+.3f}" for s in SM for r in [L.table([M.SKY[s]], [M.SKY[s]["blue"]], M.ones([M.SKY[s]]), [0])] for i in range(3)))
    json.dump(dict(word=word, f={f"{'back' if b else 'raw'} {L.WORLDS[w]}": v for (b, w), v in F.items()}), open("wfi2_a3.json", "w"), indent=0); say(f"{time.time() - t0:.0f} s"); open("wfi2_a3.out", "w").write("\n".join(out) + "\n")
