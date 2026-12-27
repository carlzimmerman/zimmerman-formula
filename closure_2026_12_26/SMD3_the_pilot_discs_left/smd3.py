"""SMD3: do gas-rich discs turn slower at their edge than the law says, in the heavy WALLABY pilot discs no gas-share lane has read? SMD1's line, made-up skies and words and SMD2's distances, unchanged.
nice python3 -W ignore -B smd3.py check | power N|K | alarm <truth> <seed> <skies>      made-up speeds only
nice python3 -W ignore -B smd3.py run canonical|alt N|K|A      the reading; stops unless the rules, tables and program are committed and unchanged
N: these discs alone (fresh for gas share). K: with SMD2's Q2 discs. A: with every disc read before. K and A are never fresh.
Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, csv, json, subprocess; sys.dont_write_bytecode = True; ARG = sys.argv[1:]; sys.argv = sys.argv[:1]
H = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(H, "..", "SMD2_wallaby_distances_mended")); import smd2 as Z; S, np, L10 = Z.S, Z.np, Z.L10
T = {r["name"]: r for r in csv.DictReader(open(os.path.join(H, "smd3_distances.csv")))}; S.GROUP["N"] = 0; DARK = ("log_m log_ms e_ms log_mg D eD inc ei Rd r_last rings beam v2_stars v2_gas shape_canonical shape_alt image_ba gr").split()
def new(V=True):
    R = list(csv.DictReader(open(os.path.join(H, "smd3_discs.csv")))); D = {k: np.array([float(r[k]) for r in R]) for k in DARK}; D["name"] = np.array([r["name"] for r in R]); D["set"] = np.array(["N"] * len(R)); D["x"] = D["log_mg"] - D["log_ms"]
    if V: Q = {r["name"]: r for r in csv.DictReader(open(os.path.join(S.REPO, "_external_data", "smd3", "speeds.csv")))}; D["V"], D["eV"] = (np.array([float(Q[n][k]) for n in D["name"]]) for k in ("V", "eV"))
    else: D["eV"] = np.maximum(.05 * 10 ** S.base(D, "canonical"), 4.); D["V"] = D["eV"] * 0
    return D
def other(D, way):
    """other distances; a measured one is kept but in the way that asks for speed alone"""
    d = np.array([float(T[n]["D_measured"] or T[n]["D_" + way]) if way != "lg" else float(T[n]["D_lg"]) for n in D["name"]]); return Z.move(D, d, np.where(np.array([float(T[n]["v_sun"]) for n in D["name"]]) < 2000, .28, .14))
def first(V=True):
    D = Z.fresh(V)
    if not V: D["eV"] = np.maximum(.05 * 10 ** S.base(D, "canonical"), 4.); D["V"] = D["eV"] * 0
    g = {r["name"]: r["gr"] for r in csv.DictReader(open(os.path.join(H, "..", "SMD1_the_lag_in_small_discs", "smd1_light.csv")))}; D["gr"] = np.array([float(g.get(n) or "nan") for n in D["name"]]); return D
def sample(w, N, D, way="used"):
    E = N if way == "used" else other(N, way); E = S.cut(E, S.pick(E, hi=12.))
    if w == "N": return E
    M = Z.mend(D, way); M = S.join(E, S.cut(M, S.pick(M, hi=12.)))
    if w == "K": return M
    B = S.before(); B["gr"] = np.full(len(B["x"]), np.nan); G = Z.mend(B, way); return S.join(M, S.cut(G, S.pick(G, hi=12., reach=2.)))
def colour(D, steep):
    """star mass by another slope with colour, the same at g - r = 0.6; only where the colour is on record"""
    d = np.where(np.isfinite(D["gr"]), (steep - Z.S.P_SLOPE) * (np.clip(D["gr"], 0, 1.1) - .6), 0.); return dict(D, v2_stars=D["v2_stars"] * 10 ** d, x=D["x"] - d, log_m=L10(10 ** (D["log_ms"] + d) + 10 ** D["log_mg"]), log_ms=D["log_ms"] + d)
S.P_SLOPE = json.load(open(os.path.join(S.REPO, "closure_2026_12_22", "APF1_apertif_fresh_outer_speeds", "apf1_light.json")))["fr"]["c1"]
def ways(w, N, D):
    E = sample(w, N, D); n = np.isin(E["set"], ["N", "W"]); full = np.ones(len(n), bool); R = {t: v for t, v in S.rows(E).items() if t not in ("without WALLABY", "last ring from 3 beams (WALLABY)", "image and gas tilt within 15 degrees (WALLABY)", "one level for all surveys")}
    im = np.degrees(np.arccos(np.sqrt(np.clip((E["image_ba"] ** 2 - .04) / .96, 0, 1)))); R["last ring from 3 beams (WALLABY)"] = (E, ~n | (E["r_last"] >= 3 * E["beam"]), {}); R["image and gas tilt within 15 degrees (WALLABY)"] = (E, ~n | (abs(im - E["inc"]) <= 15), {}); R["stars weighed by a steeper colour line (1.10)"] = (colour(E, 1.10), full, {}); R["stars weighed by a flatter colour line (0.40)"] = (colour(E, .40), full, {})
    if w != "N": R["one level for all surveys"] = (E, full, dict(onelevel=1)); R["without WALLABY's older discs"] = (E, ~np.isin(E["set"], ["W", "oldWal"]), {}); R["without the new discs of this page"] = (E, E["set"] != "N", {})
    if w == "A": R["without SPARC"] = (E, E["set"] != "SPARC", {}); R["without the older Apertif discs"] = (E, E["set"] != "oldAp", {})
    W = {t: (S.cut(e, k), o) for t, (e, k, o) in R.items() if k.sum() >= 15 and (k.sum() < len(k) or o or e is not E)}
    for t, q in (("distances by Mould's infall", "infall"), ("distances by the 2M++ streams", "map150"), ("speed over H alone, no measured distance", "lg")): W[t] = (sample(w, N, D, q), {})
    return E, W
def run():
    f, w = ARG[1:3]; q = lambda *a: subprocess.run(["git", "-C", H, *a], capture_output=True, text=True).stdout.strip(); need = ["FROZEN_CRITERIA.md", "smd3.py", "smd3_discs.csv", "smd3_distances.csv", "smd3_light.csv"]; assert all(q("log", "-1", "--format=%h", "--", n) for n in need) and not q("status", "--porcelain", "--", *need), "rules, tables or program not committed: nothing is read"
    out = os.environ["SMD3_OUT"]; E, W = ways(w, new(), first()); o = {}; rng = np.random.default_rng(20261228 + len(E["x"])); print("[%s %s]" % (w, f)); m = Z.name(S.read(E, f, rng, M=1000 if w != "A" else 400))
    say = lambda t, r: print("  %-48s n %3d  slope %+.3f +- %.3f  from the law %+.1f, from the lag %+.1f  %-20s own scatter %.2f, level %+.3f, with mass %+.3f" % (t, r["n"], r["slope"], r["err"], r["law"], r["lag"], r["word"], r["own"], r["level"], r["mass"]), flush=True); say("MAIN", m)
    y = L10(np.maximum(E["V"], 1.)) - S.base(E, f); b = [(lambda i: S.fit(S.cut(E, i), y[i], np.maximum(E["V"][i], 5.), f)[0])(rng.integers(0, len(y), len(y))) for _ in range(300)]; m["redrawn"] = float(np.std(b)); print("  discs drawn anew: slope scatters by %.3f (information)" % m["redrawn"])
    for t, (e, k) in W.items(): o[t] = Z.name(S.read(e, f, rng, k, M=300 if w != "A" else 150)); say(t, o[t])
    bad = [t for t in o if not Z.same(o[t]["word"], m["word"])]; print("  WORD %s %s: %s%s" % (w, f, m["word"], ", FRAGILE, %d of %d ways (%s)" % (len(bad), len(o), "; ".join(bad)) if bad else ", not fragile")); json.dump(dict(main=m, ways=o, fragile=bad), open(os.path.join(out, "smd3_%s_%s.json" % (w, f)), "w"), indent=1, default=float)
def power():
    w = ARG[1]; E = sample(w, new(False), first(False)); rng = np.random.default_rng(9); r = E["x"] - np.polyval(np.polyfit(E["log_m"], E["x"], 1), E["log_m"]); print("%s: %d discs %s; log mass 5/50/95 %s; gas share 5/50/95 %s, spread %.2f, at like mass %.2f" % (w, len(E["x"]), {s: int((E["set"] == s).sum()) for s in np.unique(E["set"])}, np.round(np.percentile(E["log_m"], (5, 50, 95)), 2), np.round(np.percentile(E["x"], (5, 50, 95)), 2), E["x"].std(), r.std()))
    for f in S.FOOT: c = S.calib(E, f, rng, M=400); q = [[S.word(b, c)[0] for b in z] for z in c]; print("   %s: law true %+.3f +- %.3f, lag true %+.3f +- %.3f; words if law true %s; if lag true %s" % (f, c[0].mean(), c[0].std() * S.PAD, c[1].mean(), c[1].std() * S.PAD, *[{a: round(z.count(a) / len(z), 2) for a in sorted(set(z))} for z in q]))
def check():
    """made-up speeds only: a lag put in is found, none is found where none is, shuffled gas shares lose it; distances put in anew scale as they should; a lag comes out of wrong star masses"""
    E = sample("N", new(False), first(False)); rng = np.random.default_rng(5); o = {}
    for t in (0., -.15): b = [S.fit(*S.sky(E, "canonical", t, rng), "canonical")[0] for _ in range(300)]; o[t] = np.mean(b); print("lag %+.2f put in: reads %+.3f, scatter %.3f" % (t, np.mean(b), np.std(b)))
    b = []
    for _ in range(300): O, y, V = S.sky(E, "canonical", -.15, rng); O["x"] = rng.permutation(O["x"]); b.append(S.fit(O, y, V, "canonical")[0])
    print("lag -0.15 put in, gas shares shuffled: %+.3f" % np.mean(b)); assert abs(o[0.]) < .03 and o[-.15] < -.09 and abs(np.mean(b)) < .02
    same = other(new(False), "lg"); k = np.array([T[n]["D_measured"] == "" for n in same["name"]]); D = new(False); assert np.allclose(same["log_m"][k], D["log_m"][k], atol=2e-4) and np.allclose(same["v2_gas"][k], D["v2_gas"][k], rtol=1e-3)
    for t, d in (("0.15 dex too light", -.15), ("0.15 dex too heavy", .15)): F = S.rows(E)["stars 0.15 dex %s" % ("lighter" if d < 0 else "heavier")][0]; y = S.base(E, "canonical") - S.base(F, "canonical"); print("law true, stars of all discs %s: false slope %+.3f" % (t, S.fit(F, y, 10 ** S.base(E, "canonical"), "canonical")[0]))
    for a in (1.10, .40): F = colour(E, a); y = S.base(E, "canonical") - S.base(F, "canonical"); print("law true, stars weighed by a colour line of %.2f: false slope %+.3f" % (a, S.fit(F, y, 10 ** S.base(E, "canonical"), "canonical")[0]))
    print("CHECKS PASS")
def alarm():
    t, sd, N = float(ARG[1]), int(ARG[2]), int(ARG[3]); D = sample("N", new(False), first(False)); rng = np.random.default_rng(sd); W, z = [], []
    for _ in range(N): O, y, V = S.sky(D, "canonical", t, rng); O["V"] = V; r = S.read(O, "canonical", rng, M=80); W.append(r["word"]); z.append((r["slope"], r["err"]))
    z = np.array(z); print("whole readings of made-up skies, truth %+.3f: %s; slopes %+.3f +- %.3f, errors quoted %.3f" % (t, {w: W.count(w) for w in sorted(set(W))}, z[:, 0].mean(), z[:, 0].std(), z[:, 1].mean()))
if __name__ == "__main__": dict(run=run, power=power, check=check, alarm=alarm)[ARG[0]]()
