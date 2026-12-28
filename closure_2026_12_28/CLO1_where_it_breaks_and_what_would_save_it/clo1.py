#!/usr/bin/env python3
"""CLO1: where does the calm-charge form break, could the data be at fault instead, and is any set of our own rules still standing? (FROZEN_CRITERIA.md)
  python3 -B clo1.py            everything -> clo1.out (about a minute, three processes)
  python3 -B clo1.py count      only the count of rule sets, from clo1_words.csv: change a word there when a lane lands, and see what is left -> screen
Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled."""
import csv, itertools, math, os, re, subprocess, sys, tempfile
import numpy as np
from multiprocessing import Pool
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
G, CM, TU, ACC = 4.30091e-6, 2.0891e-10, .977792, 3.0856776e13                      # kpc, km/s, Msun; time unit in Gyr; m/s^2 in (km/s)^2/kpc
FT = ("canonical", "alt"); A0 = dict(canonical=9.3603e-11 * ACC, alt=1.1312e-10 * ACC); D0, EPS = .0741, .003; K, Q = 500., .15
P = lambda *p: os.path.join(REPO, *p); LOG, OK, QUIET = [], [], False
def say(s=""): LOG.append(s); QUIET or print(s, flush=True)
def check(n, ok, t=""): OK.append((n, bool(ok))); say("  %s  %s%s" % ("PASS" if ok else "FAIL", n, ": " + t if t else "")); return bool(ok)


# ---------- the action's push, and the law it gives (units of a0) ----------
def push(D):
    """E(D): no push below D0, else max(D0, E/(1+E)) + eps E = D"""
    D = np.asarray(D, float); b = 1 + EPS - D; hi = (-b + np.sqrt(b * b + 4 * EPS * np.maximum(D, 0))) / (2 * EPS); lo = (D - D0) / EPS
    return np.where(D < D0, 0., np.where(lo <= D0 / (1 - D0), lo, hi))
def law(y): return ((EPS + y) + np.sqrt((EPS + y) ** 2 + 4 * (1 - EPS) * y)) / (2 * (1 - EPS))
def root(f, lo, hi, n=200):
    for _ in range(n): m = .5 * (lo + hi); s = f(m) > 0; lo, hi = np.where(s, lo, m), np.where(s, m, hi)
    return .5 * (lo + hi)


def discs():
    q = {}
    for l in open(P("real_research/data/SPARC_Lelli2016c.mrt")):
        t = l.split()
        if len(t) >= 18 and os.path.exists(P("real_research/data/sparc_data", t[0] + "_rotmod.dat")): q[t[0]] = (float(t[5]), int(t[17]))
    X, n = [], 0
    for k, (inc, Qf) in q.items():
        if inc < 30 or Qf > 2: continue
        n += 1; d = np.loadtxt(P("real_research/data/sparc_data", k + "_rotmod.dat"), comments="#", ndmin=2); R, V, e, g, s, b = d[:, :6].T; a = (abs(g) * g + .5 * abs(s) * s + .7 * abs(b) * b) / R; m = (V > 0) & (e / np.maximum(V, 1e-9) < .1) & (a > 0); X.append(np.c_[a[m], V[m] ** 2 / R[m]])
    return n, np.vstack(X)


# ---------- satellites ----------
sys.path.insert(0, P("closure_2026_12_24/SDR1_satellites_under_the_drag"))
def pull(H, x, what="g"): r = np.sqrt((x * x).sum(-1)); return -(np.interp(r, H.r, H.g if what == "g" else H.gc) / r)[..., None] * x
def recorded():
    """HPS1B's tables: time inside (Gyr), half the charge gone, first broken (Myr)"""
    T, f = {k: {} for k in FT}, None
    for l in open(P("closure_2026_12_24/HPS1B_blind_host_push/RESULT_BLIND.md")):
        m = re.match(r"### Body H, (canonical|alt)", l); f = m.group(1) if m else (None if l.startswith("## ") else f); c = [x.strip() for x in l.split("|")]
        if f and len(c) > 8 and re.match(r"[a-z]+(_[a-z]+)*_\d$", c[1]): T[f][c[1]] = [float(re.match(r"[\d.]+", x).group(0)) if re.match(r"[\d.]+", x) else np.inf for x in c[2:5]]
    return T
def slide(H, Z, alpha=1., stars=0., dt=.25e-3 / TU, T=1.2):
    """time (Myr) until charge and stars, together when they came in, are a half-light radius apart. alpha: share of the host's push the charge feels; stars: the same for the stars"""
    x = np.array([z["X"] for z in Z]); v = np.array([z["V"] for z in Z]); n = len(Z); h = 1e-3 / TU; out = np.zeros(n, bool); x0, v0 = x.copy(), v.copy(); a = pull(H, x); ins = np.sqrt((x * x).sum(1)) < H.edge
    for i in range(int(10. / TU / h)):                                                # back to the last entry, or ten billion years
        v1 = v - .5 * h * a; x = x - h * v1; a = pull(H, x); v = v1 - .5 * h * a; r = np.sqrt((x * x).sum(1)); new = ins & ~out & (r >= H.edge); out |= new; k = ~out | new; x0[k], v0[k] = x[k], v[k]
        if out[ins].all(): break
    x0 *= np.where(out, .9999, 1.)[:, None]; xs, vs, xc, vc = x0.copy(), v0.copy(), x0.copy(), v0.copy(); t = np.full(n, np.inf); Rh = np.array([z["Rh"] for z in Z])
    F = lambda y, s: pull(H, y) - s * pull(H, y, "c"); fa, fb = F(xs, stars), F(xc, alpha)
    for i in range(int(T / TU / dt)):
        vs += .5 * dt * fa; vc += .5 * dt * fb; xs += dt * vs; xc += dt * vc; fa, fb = F(xs, stars), F(xc, alpha); vs += .5 * dt * fa; vc += .5 * dt * fb
        s = np.sqrt(((xs - xc) ** 2).sum(1)); t = np.where((s > Rh) & np.isinf(t), (i + 1) * dt * TU * 1e3, t)
    return t, ins
def newcomers(o, H, names, need, n=200, seed=7):
    """share of drawn skies in which a satellite came in within need (Myr)"""
    rng = np.random.default_rng(seed); D = {x["key"]: x for x in csv.DictReader(open(o.DATA))}; X, V = [], []
    def e(d, k): return .5 * (abs(o.f(d, k + "_em")) + abs(o.f(d, k + "_ep")))
    for k in names:
        d = D[k]; z = lambda c: o.f(d, c) + np.nan_to_num(e(d, c)) * rng.normal(size=n); dm, pa, pd, rv = z("distance_modulus"), z("pmra"), z("pmdec"), z("vlos_systemic"); s = o.f(d, "distance") * 10 ** ((dm - o.f(d, "distance_modulus")) / 5)
        for j in range(n): a, b = o.sixd(o.f(d, "ra"), o.f(d, "dec"), s[j], pa[j], pd[j], rv[j]); X.append(a); V.append(b)
    x, v = np.array(X), np.array(V); r = np.sqrt((x * x).sum(1)); t = np.where(r >= H.edge, 0., np.inf); h = .5e-3 / TU; a = pull(H, x)
    for i in range(int(.35 / TU / h)): v -= .5 * h * a; x = x - h * v; a = pull(H, x); v -= .5 * h * a; r = np.sqrt((x * x).sum(1)); t = np.where((r >= H.edge) & np.isinf(t), (i + 1) * h * TU * 1e3, t)
    return (t.reshape(len(names), n) < np.array(need)[:, None]).mean(1)


def satellites(f):
    global QUIET
    import sdr1_orbits as o
    QUIET = True; LOG.clear(); OK.clear(); REC = recorded(); Z = [z for z in o.satellites() if z["name"] in REC[f]]; H = o.Host(f); t, _ = slide(H, Z); half = np.array([REC[f][z["name"]][1] for z in Z]); u = np.isfinite(half) & np.isfinite(t); q = half[u] / t[u]
    check("3 [%s] time to part against the recorded time for half the charge to leave" % f, .5 < np.median(q) < 2, "middle of %d: %.0f million years here, %.0f recorded, ratio %.2f (%.2f to %.2f)" % (u.sum(), np.median(t[u]), np.median(half[u]), np.median(q), *np.percentile(q, [16, 84])))
    check("   with none of the push, and with stars that feel it too, nothing comes apart", np.isinf(slide(H, Z, 0., T=.6)[0]).all() and np.isinf(slide(H, Z, 1., 1., T=.6)[0]).all()); t2, _ = slide(H, Z, dt=.125e-3 / TU, T=.6); d = np.nanmax(abs(t2[u] / t[u] - 1)); check("   half the steps", d < .05, "%.3f" % d)
    nm = [z["name"] for z in Z]; need = [REC[f][k][2] if np.isfinite(REC[f][k][2]) else REC[f][k][1] for k in nm]; L = []
    for M in (6.6e10, 5.0e10, 8.0e10): p = newcomers(o, o.Host(f, M), nm, need); L.append((p, float(np.log10(np.minimum(1, (p * 200 + 3) / 200)).sum())))
    ms = np.array([math.sqrt(G * z["Ms"] / (8 * z["Rh"])) for z in Z]); sg = np.array([z["sig"] for z in Z]); es = np.array([z["esig"] for z in Z])
    say("  [%s] came in too recently to have lost its charge: %d of %d in more than half the drawn skies, likeliest %.2f; all of them at once: chance below 1e%d (Galaxy lighter / heavier: 1e%d / 1e%d)" % (f, (L[0][0] > .5).sum(), len(nm), L[0][0].max(), math.ceil(L[0][1]), math.ceil(L[1][1]), math.ceil(L[2][1])))
    say("      if stars alone held them: measured speeds would be %.1f times too high in the middle case (%.1f to %.1f), more than 3 errors in %d of %d" % (np.median(sg / ms), *np.percentile(sg / ms, [16, 84]), ((sg - ms) / es > 3).sum(), len(nm)))
    return list(LOG), list(OK), max(x[1] for x in L) > math.log10(.0027)


# ---------- a galaxy inside a cluster: shells of calm charge that are hit, freed and fall ----------
def cluster_rate(r=500., s=800., c=5., H0=.0674): r200 = math.sqrt(3) * s / (10 * H0); M = 100 * H0 ** 2 * r200 ** 3 / G; rs = r200 / c; x = r / rs; rho = M / (4 * math.pi * rs ** 3 * (math.log(1 + c) - c / (1 + c))) / (x * (1 + x) ** 2); return K * CM * 200 * rho * 5.41 / 6.41      # hits per time unit
def shells(job):
    """log10 of the mass inside the half-light radius, mean of the last half billion years of five; gamma: share of the hits that break. clo1_shells.c does the falling (DEPARTURES.md, D2)"""
    exe, foot, gamma, rate, N, dt, sw = job; a0 = A0[foot]; Ms, Re, rc = 1e11, 5., .3; b = Re / 1.8153; Mb = lambda r: Ms * r * r / (r + b) ** 2; ed = np.geomspace(.1, 400, 40001); y = G * Mb(ed) / ed ** 2 / a0; D = law(y) - y; R = ed[np.argmax((D < D0) & (ed > 10))]
    if gamma == "DHC1":                                                               # the same body through DHC1's own program
        rM = math.sqrt(G * Ms / a0); tu = math.sqrt(rM / a0); o = subprocess.run([exe[1]] + ["%g" % z for z in (Re / rM, R / rM, sw, rate * tu, 5. / TU / tu, 4, 3000, .02, 3, Q * K * CM * 200 * Ms / rM ** 3 * tu)], capture_output=True, text=True).stdout
        d = np.array([l.split()[:4] for l in o.splitlines() if re.match(r"\s*[\d.]", l)][:80], float); return float(np.log10(np.interp(Re / rM, d[:, 0], d[:, 1] + d[:, 3]) / np.interp(Re / rM, d[:, 0], d[:, 1] + d[:, 2])))
    c = np.geomspace(rc, R, N + 1); Mc = np.interp(c, ed, D * a0 * ed ** 2 / G); m = np.diff(Mc); tf = np.random.default_rng(3).exponential(1 / max(gamma * rate, 1e-12), N); fd, p = tempfile.mkstemp(dir=os.path.dirname(exe[0])); os.close(fd)
    np.savetxt(p, np.c_[np.sqrt(c[1:] * c[:-1]), m, Q * K * CM * 200 * m / (4 / 3 * np.pi * np.diff(c ** 3)), tf], header="%d %.12g %.12g %g %g %.12g %g %.12g %.12g %g" % (N, dt * 1e-3 / TU, 5 / TU, Re, rc, a0, Ms, b, Mc[0], sw), comments=""); return math.log10(float(subprocess.run([exe[0], p], capture_output=True, text=True).stdout))


# ---------- the Milky Way: MWF1's own fit ----------
def milky():
    from scipy.stats import chi2 as C2
    p = P("closure_2026_12_24/MWF1_milky_way_with_free_ordinary_matter/mwf1.py"); g = {"__name__": "mwf1", "__file__": p}; exec(compile(open(p).read(), p, "exec"), g); fit = g["fit"]; O = dict(halo=fit("halo"))
    for f in FT:
        O[f] = dict(beta={round(b, 2): fit("exact" if b == 1 else float(b), f) for b in np.arange(0, 1.01, .1)}, round=fit("round", f)); best = None
        for a in np.linspace(-1, 4, 21):
            o = fit("exact", f, dK=(g["K"] * (1 - .05 * a) if False else g["K"] * (1 + .05 * a), g["EK"] * (1 + .05 * a))); x = o["chi2"] + a * a; w = max(max(map(abs, o["dV"])), max(map(abs, o["t"][:4])), abs(a)); pv = C2.sf(x, o["dof"]); W = "ONE MILKY WAY DOES IT" if pv >= .01 and w <= 2 else "STRAINED" if pv >= .0027 and w <= 3 else "FAILS"
            if best is None or x < best[0]: best = (float(x), float(a), W, float(w))
        O[f]["shared"] = best
    return O


# ---------- the count of rule sets ----------
PU, SH, BR = ("one", "own"), ("fluid", "remembers", "slowpass"), ("any", "settled", "calm"); TESTS = ("galaxies alone", "small satellites", "Milky Way", "galaxies inside clusters", "round clusters and groups", "clusters grown from lumps", "two galaxies become one")
RANK = dict(PASS=0, FRAGILE=1, HALF=2, FAIL=3)
def words(rows, foot, look=False, fragile=False):
    """for every set of rules the word of each test (the lower where several fit); None: not run"""
    W = {}
    for s in itertools.product(PU, SH, BR):
        W[s] = {}
        for t in TESTS:
            c = []
            for x in rows:
                if x["test"] != t or x["footing"] != foot or not all(p in ("*", q) for p, q in zip((x["push"], x["shape"], x["breaking"]), s)): continue
                w = x["word"]
                if w.startswith("LOOK"):
                    if not look: continue
                    w = "FRAGILE" if w[-1] == "+" else "FAIL"
                if fragile and w == "FRAGILE": w = "HALF"
                c.append((RANK[w], w, x["shape"] == s[1] and x["push"] == s[0] and x["breaking"] == s[2]))
            W[s][t] = max(c)[1:] if c else None
    return W
def verdict(W):
    out = [s for s in W if any(w and w[0] == "FAIL" for w in W[s].values())]; op = [s for s in W if s not in out]; th = [s for s in op if all(w and w[0] in ("PASS", "FRAGILE") and w[1] for w in W[s].values())]; clean = [s for s in op if not any(w and w[0] == "HALF" for w in W[s].values())]
    return ("A WHOLE SET PASSES" if th else "A WAY IS LEFT, NEVER RUN AS ONE" if clean else "HANGS ON HALF WORDS" if op else "NO WAY LEFT ON RECORD"), op, clean, th
def nice(s): return "%s; %s; %s" % (dict(one="one push for all", own="each halo its own push")[s[0]], dict(fluid="a fluid", remembers="remembers its shape", slowpass="slow parts pass")[s[1]], dict(any="any fast hit breaks", settled="settled charge does not break", calm="only calm breaks calm")[s[2]])
HAND = dict(base=["a0 (kappa)", "5.41", "threshold D0", "0.003", "K", "q", "w_b"], own=["line of rest 1/6", "wall b"], calm_own=["healing below half of w_b"], remembers=["stiffness", "speed at which the shape is set"], slowpass=["speed limit"])
def numbers(s): return HAND["base"] + (HAND["own"] if s[0] == "own" else []) + (HAND["calm_own"] if s[0] == "own" and s[2] == "calm" else []) + HAND.get(s[1], []) + (["line of rest 1/6"] if s[2] == "settled" and s[0] == "one" else [])
def count(rows, talk=say):
    V = {}
    for f in FT:
        W = words(rows, f); v, op, clean, th = verdict(W); V[f] = v; talk("\n[%s] %d of 18 sets are OUT, %d are left, %d of them without a half word, %d run as one.  **%s**" % (f, 18 - len(op), len(op), len(clean), len(th), v))
        kill = {t: [s for s in W if W[s][t] and W[s][t][0] == "FAIL"] for t in TESTS}; talk("  how many sets each test puts out: " + ", ".join("%s %d" % (t, len(k)) for t, k in kill.items()))
        rec = ("one", "fluid", "any"); talk("  as on record: " + ", ".join("%s %s" % (t, W[rec][t][0] if W[rec][t] else "NOT RUN") for t in TESTS))
        near = {s: sum(a != b for a, b in zip(s, rec)) for s in op}
        for s in sorted(op, key=lambda s: (s not in clean, near[s])): talk("  LEFT%s (%d rules changed, %d numbers by hand or fitted): %s" % ("" if s in clean else ", with half words", near[s], len(numbers(s)), nice(s))); talk("       " + ", ".join("%s: %s" % (t, W[s][t][0] + ("" if W[s][t][1] else "*") if W[s][t] else "NOT RUN") for t in TESTS))
        for t in TESTS:
            if not op: break
            for sel, nm in [(None, "")] + ([(x, " for " + nice(("one", x, "any")).split("; ")[1]) for x in SH[1:]] if t == "Milky Way" else []):
                U = {s: {**W[s], t: (("FAIL", False) if s in op and (sel is None or s[1] == sel) and not (W[s][t] and W[s][t][0] == "PASS") else W[s][t])} for s in W}; v2, o2, c2, _ = verdict(U)
                if len(o2) < len(op): talk("  if %s%s comes out against us: %d sets left, %d without a half word: %s" % (t, nm, len(o2), len(c2), v2))
        hair = [dict(x, word="HALF") if x["word"] == "FAIL" and "by a hair" in x["note"] else x for x in rows]
        for nm, w in (("(a) misses by a hair forgiven", verdict(words(hair, f))[0]), ("(b) every fragile pass counts as half", verdict(words(rows, f, fragile=True))[0]), ("(c) looks count for what they showed", verdict(words(rows, f, look=True))[0]), ("(d) galaxies inside clusters by the letter of CLS1's test C, DOES NOT, for 'only calm breaks calm' too", verdict(words([dict(x, word="FAIL") if "asked again" in x["note"] else x for x in rows], f))[0]), ("(e) the same by its third asking, HOLDS on alt and STRAINED on canonical", verdict(words([dict(x, word="FRAGILE" if f == "alt" else "HALF") if "asked again" in x["note"] else x for x in rows], f))[0])): talk("  row %s: %s%s" % (nm, w, "" if w == v else "   <- another word: FRAGILE"))
    talk("  * : carried over from runs with other rules beside it; no set was ever run as one")
    return V


def table(): return list(csv.DictReader(open(os.path.join(HERE, "clo1_words.csv"))))
def main():
    rows = table(); say("CLO1. kappa = 1/2, 5.41 and L* FITTED; footings never pooled; cold dark energy, never a particle. Information only; adopts nothing.")
    say("\n== 1.1 The law, from the push of the action =="); y = np.geomspace(.02, 100, 60); Dn = root(lambda D: push(D) - D - y, np.full(60, D0), np.full(60, 3.)); g = y + Dn; check("1 balance solved with numbers gives g_N = g^2/(a0+g) - 0.003 g", np.max(abs((g * g / (1 + g) - EPS * g) / y - 1)) < 1e-6, "worst %.1e" % np.max(abs((g * g / (1 + g) - EPS * g) / y - 1)))
    n, X = discs(); r = lambda z: (np.log10(X[:, 1] / z).mean(), np.log10(X[:, 1] / z).std()); s0 = r(X[:, 0] / (1 - np.exp(-np.sqrt(X[:, 0] / (1.2e-10 * ACC))))); check("2 SPARC: 153 galaxies, 2,693 points, the published curve scatters by 0.13 dex", n == 153 and abs(len(X) - 2693) <= 5 and abs(s0[1] - .13) < .01, "%d, %d, %+.3f +- %.3f" % (n, len(X), *s0))
    for f in FT: say("  [%s] SPARC against our law, nothing fitted: off by %+.3f dex, scatter %.3f; ordinary matter alone %+.3f" % (f, *r(A0[f] * law(X[:, 0] / A0[f])), r(X[:, 0])[0]))
    with tempfile.TemporaryDirectory() as tmp, Pool(3) as pool:
        exe = (os.path.join(tmp, "shells"), os.path.join(tmp, "dhc1")); [subprocess.run(["cc", "-O3", "-ffast-math", "-o", a, b, "-lm"], check=True) for a, b in zip(exe, (os.path.join(HERE, "clo1_shells.c"), P("closure_2026_12_24/DHC1_denser_halos_in_clusters/dhc1_halo.c")))]
        rate = cluster_rate(); GA = (1., .3, .1, .05, .03, .02, .01); jobs = [(exe, f, gm, rate, 1500, .1, .35) for f in FT for gm in (0.,) + GA + ("DHC1",)] + [(exe, f, gm, rate, N, dt, .35) for f in FT for N, dt in ((1500, .05), (3000, .1)) for gm in (1., .03)]
        sa, mw, sh = pool.map_async(satellites, FT, chunksize=1), pool.apply_async(milky), pool.map_async(shells, jobs, chunksize=1)
        say("\n== 1.2 Small satellites =="); exc = {}
        for f, z in zip(FT, sa.get()): exc[f] = {"small satellites": z[2]}; OK.extend(z[1]); [say(l) for l in z[0]]
        say("\n== 1.3 The Milky Way =="); O = mw.get(); want = dict(canonical=(67.4, 43.8), alt=(65.5, 41.4)); check("4 the stored chi-squares come back", abs(O["halo"]["chi2"] - 39.4) < .2 and all(abs(O[f]["beta"][1.]["chi2"] - want[f][0]) < .2 and abs(O[f]["round"]["chi2"] - want[f][1]) < .2 for f in FT), "; ".join("%s fluid %.1f, round %.1f" % (f, O[f]["beta"][1.]["chi2"], O[f]["round"]["chi2"]) for f in FT) + "; ordinary halo %.1f" % O["halo"]["chi2"])
        bl = {}
        for f, V, dr in (("canonical", 207., .056), ("alt", 213., .064)):
            x = V * V / 8.178 / A0[f]; mu = x / (1 + x) - EPS; rc = ((1 - mu) * .10 + x / (1 + x) ** 2 * V * V / (4 * math.pi * G * 8.178 ** 2) * 1e-9) / mu; say("  [%s] by one line of the law: cold density in the plane at the Sun %.3f Msun/pc^3 (the full field had %.3f; about 0.01 is measured for a round one)" % (f, rc, dr))
            B = O[f]["beta"]; ok = [b for b in B if B[b]["word"] != "FAILS"]; mn = min(B[b]["chi2"] for b in B); nr = [b for b in B if B[b]["chi2"] < mn + 4]; bl[f] = (max(ok), max(nr)); c, a, w, wo = O[f]["shared"]; exc[f]["Milky Way"] = w != "FAILS"
            say("  [%s] fluid: %s, worst speed %.1f errors off. Share of the disc-hugging shape: not FAILS up to %.1f, within 4 of the best up to %.1f. One error common to the 43 pulls: %.1f with all pulls %.0f per cent higher (%.1f of its errors): %s" % (f, B[1.]["word"], max(map(abs, B[1.]["dV"])), max(ok), max(nr), c, 5 * a, a, w))
        say("\n== 1.4 Galaxies inside clusters =="); R = dict(zip(jobs, sh.get())); say("  fast hits at 500 kpc in a cluster of 800 km/s: %.1f per billion years (DHC1: about 3)" % (rate / TU)); gl = {}; F = dict(canonical=(.374, .176, 7.5, 7.3), alt=(.414, .201, 8.7, 8.3)); top = .011 + 3 * math.hypot(.009, .02)
        for f in FT:
            z = lambda gm, N=1500, dt=.1: R[exe, f, gm, rate, N, dt, .35]; d = [z(gm) - z(0.) for gm in GA]; check("5 [%s] by the letter: every hit breaks, the mass inside the half-light radius rises as DHC1 forecast for its sample" % f, abs(d[0] - F[f][0]) < .15, "%+.3f dex, forecast %+.3f: this calculation has NO VOTE" % (d[0], F[f][0]))
            check("5b [%s] like for like (D2): the same galaxy through DHC1's own program" % f, abs(d[0] - z("DHC1")) < .15, "%+.3f here, %+.3f there" % (d[0], z("DHC1"))); ch = [z(gm, N, dt) - z(gm) for gm in (1., .03) for N, dt in ((1500, .05), (3000, .1))]; check("   half the steps, twice the shells, at 1 and at 0.03", max(map(abs, ch)) < .05, ", ".join("%+.3f" % x for x in ch))
            say("      share of hits that break -> rise: " + ", ".join("%g %+.3f" % x for x in zip(GA, d))); gl[f] = math.exp(np.interp(top, d[::-1], np.log(GA[::-1]))) if d[-1] < top else None; say("  [%s] measured %+.3f +- 0.009 (0.02 for the stars): at most one hit in %s may break (DHC1, for its sample: one in %d)" % (f, .011, "%.0f" % (1 / gl[f]) if gl[f] else "100 or more", dict(canonical=43, alt=50)[f])); exc[f]["galaxies inside clusters"] = min(F[f][2:]) <= 3
    say("\n== 2. How much of each rule the tests allow =="); al = {}
    for f, st in (("canonical", {.1: (0, 9), .2: (3, 9), .5: (8, 9)}), ("alt", {.1: (0, 8), .2: (5, 8), .5: (8, 8)})): al[f] = min(a for a in st if st[a][0])
    A = np.linspace(0, 1, 201); two = lambda w: np.array([np.log10(np.array([yn + float(root(lambda D: push(w * D) + a * (push(D) - push(w * D)) - D - yn, np.array(D0), np.array(6.))) for a in A]) / law(yn)) for yn in (.3, .1, .03)])
    ex = two(.5); need = lambda e: A[np.argmax((e <= .10).all(0))]; lo = need(ex); say("  a lesser halo of 0.15 of the whole joins a greater one: the greater one's charge needs %.2f or more" % need(two(.85))); say("  two equal halves, each on its own push only: too heavy by %s dex at 0.3, 0.1, 0.03 a0 (OWH10's control without joining: 0.48 and 0.52)" % ", ".join("%.2f" % e for e in ex[:, 0]))
    for f in FT: say("  [%s] alpha, the share of another halo's push: satellites break at %.1f; merged halves need %.2f or more.  %s" % (f, al[f], lo, "NO SHARE WORKS" if lo > al[f] else "a share works")); say("  [%s] beta, the share of the disc-hugging shape: at most %.1f by the word, %.1f within 4 of the best; the fluid has 1" % (f, *bl[f])); say("  [%s] gamma, the share of fast hits that break settled charge: at most %s; the rule on record has 1" % (f, "%.3f" % gl[f] if gl[f] else "less than 0.010"))
    say("\n== 3. Could the data be at fault? ==")
    for f in FT: bad = [k for k, v in exc[f].items() if not v]; say("  [%s] %s.  Theory as on record: **%s**%s" % (f, ", ".join("%s: %s" % (k, "EXCUSED" if v else "NOT") for k, v in exc[f].items()), "BREAKS" if bad else "RIGHT AS IT STANDS", " (by %s)" % " and ".join(bad) if bad else ""))
    say("\n== 4. Every set of our own rules =="); miss = [x["test"] + " " + x["footing"] for x in rows if x["quote"] not in open(P(x["source"])).read()]; check("each of the %d stored words stands in its source" % len(rows), not miss, ", ".join(miss)); count(rows)
    c = [x.strip() for x in next(l for l in open(P("closure_2026_12_25/WHAT_EXPLAINS_WHAT_2026-12-25.md")) if l.startswith("| calm charge |")).split("|")[2:8]]
    say("\n  All 26 kinds of fact on record, the calm-charge form as it stands: " + "; ".join("%s: %s" % z for z in zip(("fits", "fits with a limit", "strained, half or open", "fails", "by hand", "not tested"), c)))
    say("\n  Two more tests fail for every picture, ours and the usual one alike: AGC 114905 and its like, and all of KiDS's lone lenses. No set above mends them.\n  The usual picture (ordinary gravity, a cold field, no push) on the same seven tests, as recorded: fits with a limit; hold (tides not counted); fits with a halo of its own; fits; fits with a limit; come out; not a question.")
    say("\n== 5. Attempts to break the count =="); fake = [dict(test=t, footing=f, push="own", shape="remembers", breaking="calm", word="PASS", note="") for t in TESTS for f in FT]; check("a made-up record with one set that passes everything", all(verdict(words(fake, f))[0] == "A WHOLE SET PASSES" for f in FT))
    fake = [dict(test=t, footing=f, push=a, shape=b, breaking=c, word="FAIL", note="") for f in FT for t, a, b, c in (("small satellites", "one", "*", "*"), ("Milky Way", "*", "*", "any"), ("Milky Way", "*", "*", "settled"), ("two galaxies become one", "own", "*", "calm"))]; check("a made-up record in which every set fails somewhere", all(verdict(words(fake, f))[0] == "NO WAY LEFT ON RECORD" for f in FT)); fake = [dict(x, word="PASS") for x in rows]; check("all stored words turned to PASS: nothing is out, and still no set was run as one", all(verdict(words(fake, f))[0] == "A WAY IS LEFT, NEVER RUN AS ONE" for f in FT))
    say("\n%d of %d checks pass." % (sum(k for _, k in OK), len(OK))); open(os.path.join(HERE, "clo1.out"), "w").write("\n".join(LOG) + "\n")
if __name__ == "__main__": count(table(), print) if sys.argv[1:] == ["count"] else main()
