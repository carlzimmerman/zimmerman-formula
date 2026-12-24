#!/usr/bin/env python3
"""LWT1: do line widths or tilts, by the way they are read, make gas-rich discs only look slower? Rules: FROZEN_CRITERIA.md
  python3 -B lwt1.py check WORLD SEED N     made-up skies: law, lean, halo, tilt
  python3 -B lwt1.py run GROUP MODEL        GROUP: E edge-on, L tilt 30 to 45 (both fresh), O GSH1's own discs, S discs ALFALFA lists too; MODEL: canonical, alt, count, moster, behroozi, lensing (fresh groups refuse unless the rules are committed)
  python3 -B lwt1.py rows MODEL 1-7         variants on E
Information only. Adopts nothing; no gate word moves. kappa = 1/2 FITTED; not theory closed."""
import sys; sys.dont_write_bytecode = True
import lwt1_lib as L, numpy as np, json, math, os, subprocess
from lwt1_lib import L10
GROUPS = dict(E=("edge-on, 80 to 90, fresh", 80, 90.01, None), L=("tilt 30 to 45, fresh", 30, 45, None), O=("GSH1's own discs, 45 to 80", 45, 80, False), S=("45 to 80, also in ALFALFA", 45, 80, True))
E_CURVES, E_SIZES, E_DONORS = .005, .008, .0011                          # lwt1_curves, lwt1_sizes, lwt1_shape
E_TILT = dict(E=.003, L=.020, O=.009, S=.009)                             # tilt lean .009 at 45 to 80 (lwt1_curves), grows as cot(tilt)
E_LEVEL = dict(E=.005, L=.005, O=.002, S=.002)                            # noise of putting all tilts on one level, from made-up skies
PAR = lambda m: L.A0[m] if m in L.A0 else (m, 0., 0.)


def group(t, g, near=False):
    lab, lo, hi, seen = GROUPS[g]
    return L.cut(t, (t["inc"] >= lo) & (t["inc"] <= hi) & ((t["comp"] == 0) | near) & (True if seen is None else t["seen"] == seen))


def old_way(e, slp, a0, lean=True):
    """GSH1's reading: its rule from width to edge speed, with its lean, against the forecast at one ring"""
    import gsh1 as A1
    halo = isinstance(a0, tuple)
    t = dict(ms=e["ms"], mg=e["mg"], eg=e["eg"], x=e["x"], r=1.10 * L.RH(e["mg"] - L.HE), sl=slp(e["ms"], e["mg"]))
    f = A1.fore(t, a0[0] if halo else "law", None if halo else a0)
    w = L10(e["W"] / 2 / np.sin(np.radians(e["inc"])) / 150)
    return L.beta(math.log10(150) + L.J["p0"] + L.J["p1"] * w + (L.J["lean"] * e["x"] if lean else 0) - f, e["x"], e["mb"])


def boot(y, e, rng, n=200):
    N = len(y)
    return float(np.std([L.beta(y, e["x"], e["mb"], np.bincount(rng.integers(0, N, N), minlength=N).astype(float)) for _ in range(n)]))


def grade(e, slp, model, g, errs=True, lights=None):
    a0 = PAR(model); d = L.donors("SPARC"); p = L.pick(d, e["mb"], e["x"], K=3); lw = L10(e["W"]); sin = L10(2 * np.sin(np.radians(e["inc"])))
    f = lambda a=a0, **k: L.beta(lw - L.logw(e, a, slp, d, p, **k), e["x"], e["mb"])
    y = lw - L.logw(e, a0, slp, d, p); b = L.beta(y, e["x"], e["mb"])
    R = dict(n=len(y), beta=b, middle=float(np.median(y)), old=old_way(e, slp, a0), old_nolean=old_way(e, slp, a0, False), seen=L.beta(lw - sin, e["x"], e["mb"]), asked=L.beta(lw - y - sin, e["x"], e["mb"]))
    if not errs: return R, y
    rd = dict(chance=boot(y, e, np.random.default_rng(4101)), curves=E_CURVES, sizes=E_SIZES, donors=E_DONORS, tilt=E_TILT[g], level=E_LEVEL[g], motion=.5 * (f(sig=12.) - f(sig=6.)), radius=f(rh=.05) - b, radius_lean=f(rlean=.03) - b, lopsided=f(lop=.13) - b)
    fu = dict(stars=f(s=.10) - b, stars_mass=f(sm=.03) - b, gas=f(g=.06) - b, star_error=.5 * (f(e=.16) - f(e=.08)))
    if isinstance(a0, tuple): fu.update(halo_mass=f((model, .10, 0.)) - b, halo_conc=f((model, 0., .05)) - b)
    if lights is not None:
        v = [grade(q[0], q[1], model, g, errs=False)[0]["beta"] for q in lights] + [b]
        fu["light"] = .5 * (max(v) - min(v)); R["by_light"] = v
    q = lambda *D: float(np.sqrt(sum(v * v for D_ in D for v in D_.values())))
    R.update(parts={k: float(v) for k, v in {**rd, **fu}.items()}, e_read=q(rd), e_full=q(rd, fu))
    return R, y


def word(R):
    """what is left of the record's slope in these very discs once the lines are built"""
    b, e, a = R["beta"], R["e_read"], R["old"]
    if a - b <= -3 * e: return "NOTHING SURE LEFT" if abs(b) <= 2 * e else "PART LEFT" if b < 0 else "TURNS ROUND"
    return "ALL LEFT" if abs(a - b) <= 2 * e and b <= -3 * e else "CANNOT TELL"


def law_word(R):
    z = abs(R["beta"] / R["e_full"])
    return "HOLDS" if z <= 2 else "STRAINED" if z <= 3 else "BREAKS"


def ok():
    q = lambda *a: subprocess.run(["git", "-C", L.HERE, *a], capture_output=True, text=True).stdout.strip()
    return all(q("log", "-1", "--format=%h", "--", f) and not q("status", "--porcelain", "--", f) for f in ("FROZEN_CRITERIA.md", "lwt1.py", "lwt1_lib.py"))


def show(R, g, m):
    s = f"  [{m:9s}] {g} {GROUPS[g][0]:28s} n {R['n']:5d}: the record's way {R['old']:+.3f} (without its lean {R['old_nolean']:+.3f}); lines built {R['beta']:+.4f}"
    if "e_read" in R: s += f" +- {R['e_read']:.4f} (reading), {R['e_full']:.4f} (all): {word(R)}; {'the law' if m in L.A0 else 'these halos'} {law_word(R)} ({R['beta'] / R['e_full']:+.1f})"
    return s + f" | at one mass widths go with gas share by {R['seen']:+.4f}, asked for {R['asked']:+.4f} | middle {R['middle']:+.3f}"


def tables(lights=("ms",), **k):
    T = L.table(); o = [L.level(T, q, **k) for q in lights]
    return [(t, L.density(L.cut(t, t["comp"] == 0))) for t in o]


V = {1: "not in ALFALFA's list", 2: "in ALFALFA's list", 3: "thinnest: b/a below 0.2", 4: "tilt 75 to 90", 5: "signal to noise 30 up", 6: "W20 for W50", 7: "own motion 6 km/s", 8: "own motion 12 km/s", 9: "gas layouts of Apertif", 10: "no bulges", 11: "star discs 0.05 dex longer", 12: "star masses from z light", 13: "star masses from W1 light", 14: "masses and sizes not levelled by tilt", 15: "star-mass error 0.08", 16: "star-mass error 0.16", 17: "below 10^10.25", 18: "above 10^10.25", 19: "beyond 60 Mpc", 20: "neighbours kept", 21: "one side 1.3 times the other"}


def row(j, m):
    t, slp = tables(("mz" if j == 12 else "mw" if j == 13 else "ms",), on=j != 14)[0]
    e = group(t, "E", near=j == 20)
    if j == 4: e = L.cut(t, (t["inc"] >= 75) & (t["comp"] == 0))
    c = {1: ~e["seen"], 2: e["seen"], 3: e["ba"] < .2, 5: e["snr"] >= 30, 6: e["W20"] > 0, 17: e["mb"] < 10.25, 18: e["mb"] >= 10.25, 19: e["D"] > 60}.get(j)
    if c is not None: e = L.cut(e, c)
    kw = {6: dict(lev=.2), 7: dict(sig=6.), 8: dict(sig=12.), 10: dict(bulge=False), 11: dict(size=.05), 15: dict(e=.08), 16: dict(e=.16), 21: dict(lop=.13)}.get(j, {})
    d = L.donors("Apertif" if j == 9 else "SPARC")
    y = L10(e["W20"] if j == 6 else e["W"]) - L.logw(e, PAR(m), slp, d, L.pick(d, e["mb"], e["x"], K=3), **kw)
    return dict(n=len(y), beta=L.beta(y, e["x"], e["mb"]), chance=boot(y, e, np.random.default_rng(4200 + j), 100), old=old_way(e, slp, PAR(m)))


def fake(world, seed):
    """every disc with a made-up width: true masses = the listed ones; true tilts; then errors; tilts and masses are read anew and the whole reading is run on the edge-on ones and on a share of the 45 to 80 ones"""
    rng = np.random.default_rng(seed); T = L.table(); T = L.cut(T, T["comp"] == 0); t0 = L.level(T); eW = dict(zip(T["n"], T["eW"] / T["W"])); n = len(t0["n"]); N = lambda s: rng.normal(size=n) * s
    d = L.donors("SPARC"); m = "moster" if world == "halo" else "canonical"
    ci = np.where(t0["ba"] > .22, np.cos(np.radians(t0["inc"])), rng.random(n) * .12); sin = np.sqrt(1 - ci ** 2); q0 = np.clip(.2 + N(.04), .08, .35)
    pk = L.pick(d, t0["mb"], t0["x"], K=6)[np.arange(n), rng.integers(0, 6, n)][:, None]
    lw = L.logw(t0, PAR(m), None, d, pk, e=0., shrink=False, sin=sin) + N(.05) + N(1.) * np.array([eW[a] for a in t0["n"]]) / math.log(10)
    if world == "lean": lw = lw - .036 * t0["x"]
    ba = np.clip(np.sqrt(ci ** 2 * (1 - q0 ** 2) + q0 ** 2) + N(.02), .05, 1.)
    if world == "tilt": ba = np.sqrt(np.clip(1 - .96 * (1 - ba ** 2) / .96 * 10 ** (2 * .036 * t0["x"] * np.minimum(ci / .5, 2.5)), .01, 1))      # gas-rich discs look too edge-on, dying away towards edge-on
    t = dict(t0, W=10 ** lw, ba=ba, inc=L.B2.tilt(ba), ms=t0["ms"] + N(.12), mg=t0["mg"] + N(1.) * t0["eg"], Rd=t0["Rd"] * 10 ** N(.05))
    t["m0"] = t["ms"]; t["mb"], t["x"] = L.xof(t["ms"], t["mg"]); t = L.level(L.cut(t, t["inc"] >= 30)); slp = L.density(t); R = {}
    for g in ("E", "O"):
        k = (t["inc"] >= GROUPS[g][1]) & (t["inc"] <= GROUPS[g][2])
        if g == "O": k &= rng.random(len(k)) < .3
        R[g] = grade(L.cut(t, k), slp, "canonical", g, errs=False)[0]
    return R


def put(n, R, S):
    json.dump(R, open(os.path.join(L.HERE, n + ".json"), "w"), indent=1, default=float); open(os.path.join(L.HERE, n + ".out"), "w").write("\n".join(S) + "\n" + L.END + "\n"); print("\n".join(S))


if __name__ == "__main__":
    c = sys.argv[1]
    if c == "check":
        w, s, n = sys.argv[2], int(sys.argv[3]), int(sys.argv[4]); R = [fake(w, 100 * s + k) for k in range(n)]
        put(f"lwt1_check_{w}_{s}", R, [f"  made-up sky, {w:5s}: " + "; ".join(f"{g}: record's way {r[g]['old']:+.3f}, lines built {r[g]['beta']:+.4f}, seen {r[g]['seen']:+.3f}, asked {r[g]['asked']:+.3f}, n {r[g]['n']}" for g in ("E", "O")) for r in R])
    elif c == "run":
        g, m = sys.argv[2:4]; assert g in "OS" or ok(), "the rules are not committed: nothing is run"
        T = tables(("ms", "mz", "mw")); R, _ = grade(group(T[0][0], g), T[0][1], m, g, lights=[(group(t, g), s) for t, s in T[1:]]); R["word"], R["model_word"] = word(R), law_word(R)
        put(f"lwt1_run_{g}_{m}", R, [show(R, g, m), "      parts: " + ", ".join(f"{k} {v:+.4f}" for k, v in R["parts"].items()) + "; by light r, z, W1: " + ", ".join(f"{v:+.4f}" for v in R["by_light"][-1:] + R["by_light"][:-1])])
    elif c == "rows":
        assert ok(), "the rules are not committed: nothing is run"
        m = sys.argv[2]; a, b = map(int, sys.argv[3].split("-")); B = json.load(open(os.path.join(L.HERE, f"lwt1_run_E_{m}.json"))); O, S = {}, []
        for j in range(a, b + 1):
            r = row(j, m); D = r["chance"] ** 2 - B["parts"]["chance"] ** 2; r["e_read"] = math.sqrt(B["e_read"] ** 2 + D); r["e_full"] = math.sqrt(B["e_full"] ** 2 + D); r["word"], r["model_word"] = word(r), law_word(r); O[j] = r
            S.append(f"  [{m:9s}] v{j:<2d} {V[j]:38s} n {r['n']:5d}: the record's way {r['old']:+.3f}, lines built {r['beta']:+.4f} +- {r['e_read']:.4f} (chance {r['chance']:.4f}): {r['word']}; law {r['model_word']}")
        put(f"lwt1_rows_{m}_{a}-{b}", O, S)
