#!/usr/bin/env python3
"""NCM1 known answers on simulated discs (KA2, KA3, M1): test particles in form B canonical's field. python3 -B ncm1_sim.py   (NCM1_MUTATE=M1 flips the azimuth sign)"""
import importlib.util, json, math, os, sys, time
from multiprocessing import get_context
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, "..", "..")); sys.path.insert(0, HERE); from ncm1_core import *
s_ = importlib.util.spec_from_file_location("mwb1_score", os.path.join(ROOT, "closure_2026_11_24/MWB1_milky_way_dr4_scorer/mwb1_score.py")); MW = importlib.util.module_from_spec(s_); s_.loader.exec_module(MW); S = MW.Sealed(MW.load_sealed())
MUT = os.environ.get("NCM1_MUTATE", ""); FBC = S.curve_at_s("RMv", "canonical"); vB = lambda R: np.interp(R, S.Rc, FBC[2]); dVds = lambda R: (np.interp(R, S.Rc, FBC[3]) - np.interp(R, S.Rc, FBC[1])) / .105
RG = np.linspace(.5, 80, 15901); N, DT, HD, SIG = 300_000, 1.5e-3, 5.0, (10., 33.); LOG, BAD = [], []
def say(s=""): print(s, flush=True); LOG.append(s)
def check(n, ok): say(f"  check {n}: {'PASS' if ok else 'FAIL'}"); BAD.extend([] if ok else [n])


def start(vc, rng):
    X = []
    for sg in SIG:
        g = np.linspace(5, 28, 4001); c = np.cumsum(g * np.exp(-g / HD)); R = np.interp(rng.random(N), c / c[-1], g); th = 2 * np.pi * rng.random(N); om, ka, *_ = background(vc); k = ka(R) / (2 * om(R))
        v = np.sqrt(np.maximum(vc(R) ** 2 + sg ** 2 * (1 - R / HD) - (sg * k) ** 2, 1)) + sg * k * rng.standard_normal(N); u = sg * rng.standard_normal(N); X.append(np.array([R * np.cos(th), R * np.sin(th), u * np.cos(th) - v * np.sin(th), u * np.sin(th) + v * np.cos(th)]))
    return np.concatenate(X, 1)


def run(X, vc, t0, t1, eps=0., op=0., grow=1., snaps=()):
    """leapfrog; potential = that of vc minus eps V0^2 cos 2(theta - op t), so speeds read high at theta = 0; grown over `grow` Gyr. Returns the state and (time, state) at the snapshots."""
    tab = (vc(RG) / RG) ** 2; h = RG[1] - RG[0]; V0 = 215.; x, y, a, b = X; n = int(round((t1 - t0) * GYR / DT)); out = []; sn = {int(round((s - t0) * GYR / DT)): s for s in snaps}
    def acc(t):
        r2 = x * x + y * y; q = (np.sqrt(r2) - RG[0]) / h; i = np.clip(q.astype(np.int64), 0, len(RG) - 2); f = q - i; w = -(tab[i] * (1 - f) + tab[i + 1] * f); ax, ay = w * x, w * y
        if eps:
            e = eps * min(1, max(0, t / (grow * GYR))); e = e * e * (3 - 2 * e / eps) / eps if e < eps else eps; c, s = math.cos(2 * op * t), math.sin(2 * op * t); s2 = (2 * x * y * c - (x * x - y * y) * s) / r2; at = -2 * e * V0 * V0 * s2 / r2; ax -= at * y; ay += at * x
        return ax, ay
    t = t0 * GYR; ax, ay = acc(t)
    for j in range(1, n + 1):
        a = a + .5 * DT * ax; b = b + .5 * DT * ay; x = x + DT * a; y = y + DT * b; t += DT; ax, ay = acc(t); a = a + .5 * DT * ax; b = b + .5 * DT * ay
        if j in sn: out.append((t, np.array([x, y, a, b])))
    return np.array([x, y, a, b]), out


def polar(X, turn=0.):
    x, y, a, b = X; R = np.hypot(x, y); th = np.angle(np.exp(1j * (np.arctan2(y, x) - turn))); return R, th, (x * a + y * b) / R, (x * b - y * a) / R


def drift(R, u, v, um, vm):          # sigma_theta^2 - sigma_R^2 (1 + dln(nu sigma_R^2)/dlnR) as a smooth function of R, from the particles
    e = np.arange(7, 19.01, .5); m = .5 * (e[1:] + e[:-1]); i = np.digitize(R, e) - 1; k = (i >= 0) & (i < len(m)); n = np.bincount(i[k], minlength=len(m)); sr = np.bincount(i[k], (u[k] - um[k]) ** 2, len(m)) / n; sp = np.bincount(i[k], (v[k] - vm[k]) ** 2, len(m)) / n
    c = np.polyfit(np.log(m), np.log(n / m * sr), 3); return lambda r: np.interp(r, m, sp) - np.interp(r, m, sr) * (1 + np.polyval(np.polyder(c), np.log(r)))


def bins(P, hw=30.):                 # the T1 quantities in a sector about theta = 0 and its opposite
    R, th, u, v = P; th = np.angle(np.exp(2j * th)) / 2; k = (np.abs(th) < math.radians(hw)) & (R >= 7) & (R < 19); R, th, u, v = R[k], th[k], u[k], v[k]; th_ = -th if MUT == "M1" else th; um, vm = np.zeros(len(R)), np.zeros(len(R)); o = {q: [] for q in ("R", "V", "u", "g", "c", "old2")}
    for a in np.arange(7, 19, .5): i = np.where((R >= a) & (R < a + .5))[0]; um[i] = mean_slope(th[i], u[i])[2]; vm[i] = mean_slope(th[i], v[i])[2]
    d = drift(R, u, v, um, vm)
    for a, b in EDG:
        i = np.where((R >= a) & (R < b))[0]; r = R[i].mean(); ub, g, _ = mean_slope(th_[i], u[i]); c = mean_slope(th_[i], (u[i] - um[i]) * (v[i] - vm[i]))[1]; [o[q].append(x) for q, x in zip(o, (r, v[i].mean(), ub, g, c, np.mean(vm[i] ** 2) + d(r)))]
    o = {q: np.array(x) for q, x in o.items()}; o["raw2"] = o["old2"]; return o


def cells(P, dr):                    # the T4 cells within 60 degrees of theta = 0
    R, th, u, v = P; o = []
    for a, b in [(r, r + 1) for r in (8, 9, 10, 12, 13, 14, 15, 16, 17)]:
        for t in range(-60, 60, 10):
            i = np.where((R >= a) & (R < b) & (th >= math.radians(t)) & (th < math.radians(t + 10)))[0]; r = R[i].mean(); o.append((r, th[i].mean(), u[i].mean(), math.sqrt(v[i].mean() ** 2 + dr(r)) - vB(r), u[i].var() / len(i), v[i].var() / len(i), u[i].std()))
    return np.array(o)


def job(nm):
    rng = np.random.default_rng(dict(static=1, fast=2, kick=3, offset=4)[nm]); up = lambda R: vB(R) + 15 * np.clip(R - 11, 0, 1); vc = up if nm == "offset" else vB; X = start(vc, rng); half = [slice(0, N), slice(N, 2 * N)]
    if nm in ("static", "fast"):
        op = 0. if nm == "static" else 35.; _, sn = run(X, vc, 0., 1.36, .04, op, 1.0, [1.21 + .03 * j for j in range(6)]); return nm, op, [bins([np.concatenate(q) for q in zip(*[polar(s[:, h], op * t) for t, s in sn])]) for h in half]
    X, _ = run(X, vc, 0., .6)
    if nm == "kick":                 # radial and forward pushes with m = 0 and 2, 150 Myr before the snapshot
        R, th, u, v = polar(X); f = R / 15; u = u + 8 * f + 14 * f * np.cos(2 * th - 1.2); v = v + 10 * f ** 3 - 14 * f * np.sin(2 * th - 1.2); X = np.array([R * np.cos(th), R * np.sin(th), u * np.cos(th) - v * np.sin(th), u * np.sin(th) + v * np.cos(th)])
    X, _ = run(X, vc, 0., .15); out = []
    for h in half:
        P = polar(X[:, h]); R, th, u, v = P; w = (R >= 7) & (R < 19); ir = ((R - 7) / .5).astype(int); it = ((th + np.pi) / math.radians(10)).astype(int); key = np.where(w, ir * 40 + it, 0); n = np.maximum(np.bincount(key), 1); um, vm = np.bincount(key, u)[key] / n[key], np.bincount(key, v)[key] / n[key]; out.append(cells(P, drift(R[w], u[w], v[w], um[w], vm[w])))
    return nm, None, out


if __name__ == "__main__":
    t0 = time.time(); say("NCM1 known answers on simulated discs" + (f"  MUTATE={MUT}" if MUT else "") + ". kappa = 1/2, 5.41, L* FITTED."); names = ["static", "fast"] + ([] if MUT else ["kick", "offset"])
    with get_context("fork").Pool(4) as p: Z = {r[0]: r[1:] for r in p.imap_unordered(job, names)}
    OUT = {}
    say("\n== KA2 a distorted disc in form B's own field: does the method see through the streaming? (60-degree sector, 12-18 kpc) ==")
    for nm in ("static", "fast"):
        op, B = Z[nm]
        for lab, b in zip(("cold", "warm"), B):
            e0, e1 = corrected(b) - vB(b["R"]), corrected(b, ("P", op)) - vB(b["R"]); OUT[f"{nm} {lab}"] = dict(R=b["R"].tolist(), raw=e0.tolist(), corr=e1.tolist(), u=b["u"].tolist(), g=b["g"].tolist())
            say(f"  {nm} pattern ({op:.0f} km/s/kpc), {lab}: wrong by {e0[4:].mean():+.1f} without the terms, {e1[4:].mean():+.2f} with them; inside {e0[:3].mean():+.1f} -> {e1[:3].mean():+.2f}; bins " + " ".join(f"{x:+.1f}" for x in e1))
            if MUT: check(f"M1 azimuth sign flipped, {nm} {lab}: misses by >= 8", abs(e1[4:].mean()) >= 8) if nm == "static" else None
            else:
                check(f"KA2 {nm} {lab}: corrected within 1.5", abs(e1[4:].mean()) < 1.5)
                if nm == "static": check(f"KA2 {nm} {lab}: uncorrected wrong by >= 8", abs(e0[4:].mean()) >= 8)
    if not MUT:
        say("\n== KA3 the kick fit =="); bg = background(vB); ages = np.arange(.01, 1.001, .01)
        for nm in ("kick", "offset"):
            q = np.concatenate(Z[nm][1]); om, ka, *_ = bg; c = dict(R=q[:, 0], th=q[:, 1], u=q[:, 2], E=q[:, 3], C=np.stack([np.diag(x) for x in q[:, 4:6]]), a=q[:, 6] / ka(q[:, 0])); z = np.zeros(len(q)); ex = [(np.sin(c["th"]), np.cos(c["th"])), (-np.cos(c["th"]), np.sin(c["th"])), (z, dVds(c["R"]))]; sc = scan_ages(c, bg, ex, [5., 2., .06], ages, 15.); OUT[nm] = sc; no = kick_fit(c, None, bg, ex, [5., 2., .06], kick=False)
            say(f"  {nm}: without a kick the offset reads {no['off']:+.1f}, chi2 {no['chi2']:.0f} for {no['n']} numbers; rms u beyond 12 kpc {np.sqrt(np.mean(c['u'][c['R'] >= 12] ** 2)):.1f} km/s"); W, hid = kick_word(sc)
            for x in sc:
                if round(x["T"] * 100) in (1, 3, 5, 8, 10, 12, 15, 20, 30, 40, 60, 80, 100): say(f"    age {x['T'] * 1000:4.0f} Myr: offset {x['off']:+6.1f} +- {x['jk']:.1f} (sectors), {x['formal']:.1f} (formal), chi2 {x['chi2']:.0f}, without offset {x['chi2_no_offset']:.0f}: {x['word']}")
            best = min(sc, key=lambda x: x["chi2"]); say(f"    best age {best['T'] * 1000:.0f} Myr; word {W}; ages that hide it: {', '.join(f'{1000 * t:.0f}' for t in hid) or 'none'}")
            if nm == "kick": x = [x for x in sc if abs(x["T"] - .15) < 1e-6][0]; check(f"KA3 kicked disc, true age: offset {x['off']:+.2f} within 3 of zero", abs(x["off"]) < 3)
            else: d = [x["off"] for x in sc if x["T"] > .1 + 1e-9]; check(f"KA3 raised curve: offset between {min(d):+.1f} and {max(d):+.1f} for ages above 100 Myr (15 +- 4)", min(d) >= 11 and max(d) <= 19)
    tag = "ncm1_sim" + (f"_MUTATE_{MUT}" if MUT else ""); say(f"\nchecks failed: {len(BAD)}; {time.time() - t0:.0f} s"); json.dump(OUT, open(os.path.join(HERE, tag + ".json"), "w"), indent=1, default=float); open(os.path.join(HERE, tag + ".out"), "w").write("\n".join(LOG) + "\n"); sys.exit(1 if BAD else 0)
