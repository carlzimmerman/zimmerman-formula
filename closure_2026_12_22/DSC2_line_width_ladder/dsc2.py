#!/usr/bin/env python3
"""DSC2: 3,700 discs by line width: straight as the law says, or bent as halos say? Rules: FROZEN_CRITERIA.md
  python3 -B dsc2.py check                      made-up samples only
  python3 -B dsc2.py run                        the frozen run (refuses unless the rules are committed)
  python3 -B dsc2.py variants 1-5|6-9|10-13
Information only. Adopts nothing; no gate word moves. kappa = 1/2 FITTED; not theory closed."""
import sys, os, json, math; sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.dirname(os.path.dirname(HERE)); [sys.path.insert(0, os.path.join(HERE, "..", d)) for d in ("APF1_apertif_fresh_outer_speeds", "DSC1_disc_ladder_fair_halos")]
import dsc2_build as B, dsc1 as D, apf1 as P, numpy as np
T0 = {k: np.array(v) for k, v in json.load(open(B.OUT)).items()}; W0 = json.load(open(os.path.join(HERE, "dsc2_width.json"))); FAIR = D.FAIR; EMS = 0.12; EDGE = np.arange(8.5, 11.76, 0.25); GH = np.polynomial.hermite_e.hermegauss(5); FLOOR = 0.008
SW = {"SPARC": (-0.045, 0.904, 0.014, 0.051), "Apertif": (-0.047, 0.883, 0.006, 0.039)}       # dsc2_width.out
def table(mass="msS", which="sdss", lo=45, hi=80, dist=1.0, mmin=0, mmax=99, blue=False, width=None):
    T = T0; i1, i2 = B.tilt(T["ba"]), B.tilt(T["sba"]); inc = i1 if which == "sdss" else i2; used = set(json.load(open(os.path.join(HERE, "used_in_width.json")))); k = (T["code"] == 1) & (T["snr"] * np.sqrt(T["W"] / 200) >= 12) & (T["D"] > 15) & (inc >= lo) & (inc <= hi) & (abs(i1 - i2) < 8) & (T["eW"] < 0.2 * T["W"]) & np.isfinite(T["msS"]) & np.isfinite(T[mass]) & (T["mhi"] > 7) & np.array([n not in used for n in T["n"]])
    if blue: k &= T["gi"] < 1.1
    p0, p1 = (W0["p0"], W0["p1"]) if width is None else SW[width][:2]; ms, mg = T[mass][k] + 2 * math.log10(dist), T["mhi"][k] + math.log10(1.33) + 2 * math.log10(dist); x = np.log10(T["W"][k] / 2 / np.sin(np.radians(inc[k])) / 150); t = dict(ms=ms, mg=mg, x=x, v=np.log10(150) + p0 + p1 * x, r=1.10 * 10 ** (0.506 * (mg - math.log10(1.33)) - 3.293) / 2, inc=inc[k]); mb = np.log10(10 ** ms + 10 ** mg); q = (mb >= mmin) & (mb < mmax); return {a: b[q] for a, b in t.items()}
def crowd(ms):
    """d ln N / d log mass of the sample itself, smooth: where true star masses lie, given measured ones"""
    h, e = np.histogram(ms, np.arange(6.5, 12.3, 0.2)); c = 0.5 * (e[1:] + e[:-1]); k = h > 3; q = np.polyfit(c[k], np.log(h[k]), 5, w=np.sqrt(h[k])); g = np.polyval(np.polyder(q), np.clip(ms, c[k][0], c[k][-1])); return np.clip(g, -8, 8)
def fore(t, model, a0, s=0.0, sm=0.0, g=0.0, D_=0.0, dm=0.0, dc=0.0, rr=1.0, shift=None):
    """forecast averaged over the true star masses behind a measured one; V^2 of stars 1.12, of gas 1.28 times a point's at the ring"""
    shift = EMS ** 2 * crowd(t["ms"]) if shift is None else shift; o = 0.0
    for x, w in zip(*GH):
        ms = 10 ** (t["ms"] + shift + EMS * x + s + sm * (t["ms"] - 10.5) + 2 * D_); mg = 10 ** (t["mg"] + g + 2 * D_); r = t["r"] * rr * 10 ** D_; T = dict(r=r, Ms=ms, Mg=mg, st=1.12 * P.G * ms / r, gs=1.28 * P.G * mg / r); o = o + w / GH[1].sum() * D.fore(T, model, a0, dm=dm, dc=dc)
    return o
def steps(t): mb = np.log10(10 ** t["ms"] + 10 ** t["mg"]); j = np.digitize(mb, EDGE) - 1; return [np.where(j == i)[0] for i in range(len(EDGE) - 1) if (j == i).sum() >= 20], mb
class Fit:
    """everything that does not depend on the speeds, worked out once per model"""
    def __init__(s, t, model, a0, drift=0.03, width=None, rr=1.0):
        s.t, s.model = t, model; s.idx, mb = steps(t); s.mb = np.array([np.median(mb[j]) for j in s.idx]); sh = EMS ** 2 * crowd(t["ms"]); f = lambda **k: fore(t, model, a0, rr=rr, shift=sh, **k); s.f = f(); h = 0.02; pri = dict(s=0.10, sm=drift, g=0.04, D_=0.02); pri.update({} if model == "law" else dict(dm=0.10, dc=0.05)); s.keys = list(pri); d = [(f(**{k: h}) - f(**{k: -h})) / (2 * h) * v for k, v in pri.items()]
        C = np.array(W0["cov"]) if width is None else np.diag([SW[width][2] ** 2, SW[width][3] ** 2]); Lc = np.linalg.cholesky(C); d += [-(Lc[0, i] + Lc[1, i] * t["x"]) for i in (0, 1)]; s.keys += ["w0", "w1"]; s.gal = np.stack(d, 1); s.Z = np.stack([[np.median(q[j]) for j in s.idx] for q in d], 1)
    def __call__(s, v):
        y = v - s.f; m = np.array([np.median(y[j]) for j in s.idx]); sd = np.array([1.4826 * np.median(abs(y[j] - b)) for j, b in zip(s.idx, m)]); e2 = (1.2533 * sd) ** 2 / np.array([len(j) for j in s.idx]) + FLOOR ** 2; A = (s.Z.T / e2) @ s.Z + np.eye(s.Z.shape[1]); q = np.linalg.solve(A, (s.Z.T / e2) @ m); r = m - s.Z @ q; return dict(c2=float((r * r / e2).sum() + q @ q), m=m, r=r, e=np.sqrt(e2), sd=sd, pulls=dict(zip(s.keys, q.round(2).tolist())))
    def fake(s, rng, sd):
        """speeds of these galaxies with this model true: common errors and scatter drawn"""
        own = np.interp(np.log10(10 ** s.t["ms"] + 10 ** s.t["mg"]), s.mb, sd); return s.f + s.gal @ rng.normal(size=s.gal.shape[1]) + rng.normal(size=len(s.f)) * own + np.interp(np.log10(10 ** s.t["ms"] + 10 ** s.t["mg"]), s.mb, rng.normal(size=len(s.mb)) * FLOOR)
def grade(t, ft, rng, v=None, M=40, say=print, truth=None, **kw):
    F = {m: Fit(t, m, P.A0[ft], **kw) for m in ("law",) + FAIR}; v = t["v"] if v is None else v; R = {m: f(v) for m, f in F.items()}; o = dict(n=len(v), mb=F["law"].mb, count=[len(j) for j in F["law"].idx])
    law = [F["law"].fake(rng, R["law"]["sd"]) for _ in range(M)]; lc = [F["law"](x)["c2"] for x in law]; hi = float(np.percentile(lc, 97.5))
    say(f"  [{ft}] {len(v)} discs; log ordinary mass " + " ".join(f"{a:6.2f}" for a in F["law"].mb)); say(f"  [{ft}] {'number':9s}" + " " * 14 + " ".join(f"{a:6d}" for a in o["count"]))
    for m, r in R.items(): o[m] = dict(r); say(f"  [{ft}] {m:9s} median miss    " + " ".join(f"{a:+.3f}" for a in r["m"]) + f" | after common errors " + " ".join(f"{a:+.3f}" for a in r["r"]) + f" | chi2 {r['c2']:.1f}; " + " ".join(f"{k} {b:+.1f}" for k, b in r["pulls"].items()))
    o["law"].update(limit=hi, fits="FITS" if R["law"]["c2"] <= hi else "DOES NOT FIT"); say(f"  [{ft}] errors of the steps  " + " " * 3 + " ".join(f"{a:6.3f}" for a in R["law"]["e"])); say(f"  [{ft}] the law alone: chi2 {R['law']['c2']:.1f}, made-up samples below {hi:.1f}: {o['law']['fits']}")
    for m in FAIR:
        G = R[m]["c2"] - R["law"]["c2"]; gl = np.percentile([F[m](x)["c2"] - c for x, c in zip(law, lc)], [2.5, 97.5]); gh = np.percentile([F[m](x)["c2"] - F["law"](x)["c2"] for x in (F[m].fake(rng, R[m]["sd"]) for _ in range(M))], [2.5, 97.5]); w = "LAW NEARER" if G > 10 and G > gh[1] else "HALO NEARER" if G < -10 and G < gl[0] else "CANNOT TELL"; o[m].update(G=G, if_law=gl.tolist(), if_halo=gh.tolist(), word=w); say(f"  [{ft}] law ahead of {m:9s} by {G:+7.1f} (law true {gl[0]:+.0f} to {gl[1]:+.0f}, these halos true {gh[0]:+.0f} to {gh[1]:+.0f}): {w}")
    ws = [o[m]["word"] for m in FAIR]; o["word"] = "STRAIGHT, LAW LEADS" if all(w == "LAW NEARER" for w in ws) else "BENDS, HALOS LEAD" if "HALO NEARER" in ws else "CANNOT TELL"; say(f"  LANE WORD [{ft}]: {o['word']}"); return o
V = {1: ("SDSS star masses (McGaugh)", dict(mass="msM"), {}), 2: ("SDSS star masses (Taylor)", dict(mass="msT"), {}), 3: ("tilt from the atlas", dict(which="atlas"), {}), 4: ("tilt 60 to 80", dict(lo=60), {}), 5: ("ring at 0.7 of the radius", {}, dict(rr=0.7)), 6: ("ring at 1.4 of the radius", {}, dict(rr=1.4)), 7: ("distances for H0 = 67.4", dict(dist=70 / 67.4), {}), 8: ("above 10^9.5 only", dict(mmin=9.5), {}), 9: ("below 10^11 only", dict(mmax=11.0), {}), 10: ("star scale drift 0.09", {}, dict(drift=0.09)), 11: ("width rule from SPARC", dict(width="SPARC"), dict(width="SPARC")), 12: ("width rule from Apertif", dict(width="Apertif"), dict(width="Apertif")), 13: ("blue galaxies only", dict(blue=True), {})}
D.HERE_ = HERE
def ok(): import subprocess; q = lambda *a: subprocess.run(["git", "-C", HERE, *a], capture_output=True, text=True).stdout.strip(); return bool(q("log", "-1", "--format=%h", "--", "FROZEN_CRITERIA.md")) and not q("status", "--porcelain", "--", "FROZEN_CRITERIA.md")
def save(R, say, name): json.dump(R, open(os.path.join(HERE, name + ".json"), "w"), indent=1, default=lambda v: v.tolist() if hasattr(v, "tolist") else str(v)); open(os.path.join(HERE, name + ".out"), "w").write("\n".join(say.L) + "\nAdopts nothing. kappa = 1/2 FITTED; not theory closed.\n")
if __name__ == "__main__":
    say = P.Out(); c = sys.argv[1]; R = {}
    if c == "check":
        t = table(); rng = np.random.default_rng(3); say(f"DSC2 checks on made-up speeds for the {len(t['ms'])} real discs' masses; no real width is compared with a forecast"); sd = np.full(len(steps(t)[0]), 0.08)
        for tr in ("law",) + FAIR:
            F = Fit(t, tr, P.A0["canonical"]); l = []; n = []
            for _ in range(6): q = grade(t, "canonical", rng, F.fake(rng, sd), 24, l.append); n.append(q["word"] + " / " + " ".join(f"{m} {q[m]['G']:+.0f}" for m in FAIR))
            say(f"  truth {tr}: " + "; ".join(n)); R[tr] = n
        save(R, say, "dsc2_check")
    elif not ok(): print("the rules are not committed: nothing is run")
    elif c == "run":
        t = table()
        for ft in P.A0: R[ft] = grade(t, ft, np.random.default_rng(2201), say=say)
        save(R, say, "dsc2")
    elif c == "variants":
        lo, hi = map(int, sys.argv[2].split("-"))
        for j in range(lo, hi + 1):
            lab, kt, kf = V[j]; t = table(**kt)
            for ft in P.A0: l = []; o = R[f"v{j}|{ft}"] = grade(t, ft, np.random.default_rng(2300 + j), say=l.append, **kf); say(f"  [{ft:9s}] v{j:<3d}{lab:30s} {o['n']:5d}: {o['word']:20s} " + "; ".join(f"{m} {o[m]['G']:+.0f} {o[m]['word'][:4]}" for m in FAIR) + f" | law {o['law']['fits']} ({o['law']['c2']:.0f}/{o['law']['limit']:.0f})")
        save(R, say, "dsc2_variants_" + sys.argv[2])
