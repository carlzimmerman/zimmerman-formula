"""BRK1 blind: the sky. Main fit, the rows of the criteria, and the words. Run only after bb_known1.py and bb_known2.py.  Usage: bb_main.py [row name ...]; results gathered in bb_main.json; 'words' prints everything."""
import json, time
from bb_known2 import *
J = os.path.join(HERE, "bb_main.json")
cb = lambda f: f
ROWS = {"main": {}, "constant / 1.5": dict(A=A0 / 1.5), "constant x 1.5": dict(A=A0 * 1.5), "tides half": dict(var="tide_half"), "tides 1.5": dict(var="tide_more"), "lost at 0.006": dict(var="lost_006"), "lost at 0.05": dict(var="lost_05"),
        "area 2600": dict(area=2600.), "area 3000": dict(area=3000.), "hosts not weighted": dict(hw=False), "from 60 kpc": dict(cut=lambda s, c, b, r: r >= 1), "from 100 kpc": dict(cut=lambda s, c, b, r: r >= 2), "no companions above 10.9": dict(cut=lambda s, c, b, r: b <= 3), "common errors 15%": dict(common=.15), "Simba": dict(sim="simba")}
FREE = {"main, four times the orbits": dict(var="big"), "constant / 1.5, four times the orbits": dict(var="big", A=A0 / 1.5), "constant x 1.5, four times the orbits": dict(var="big", A=A0 * 1.5), "smoothed in f": dict(var="smooth"), "published merging times": dict(var="times"), "red hosts": dict(red=True), "blue hosts": dict(red=False), "near only": dict(cut=lambda s, c, b, r: s == 0), "far only": dict(cut=lambda s, c, b, r: s == 1), "deep only": dict(cut=lambda s, c, b, r: s == 2),
        "hosts 10.6-10.9": dict(cut=lambda s, c, b, r: c == 0), "hosts 10.9-11.2": dict(cut=lambda s, c, b, r: c == 1), "hosts 11.2-11.7": dict(cut=lambda s, c, b, r: c == 2)}


def skydata(hw=True, red=None):
    X = np.stack([skycounts(s, hw, red) for s in SM], 1); d = X[0].ravel(); C = np.zeros((225, 225)); Z = X[1:].reshape(NB, 45, 5)
    for j in range(45): C[5 * j:5 * j + 5, 5 * j:5 * j + 5] = np.cov(Z[:, j].T)
    return d, C, X


def simba():
    import h5py
    S = L.simba(); h = h5py.File(os.path.join(L.EXT, "simba_m100n1024_s50_caesar", "m100n1024_140.hdf5"), "r"); p = h["galaxy_data"]["parent_halo_index"][:]; n = len(S["lm"]); c = S["cen"]; lm = S["lm"]
    S["id"] = p.copy(); S["up"] = np.where(c, -1, p); b = np.arange(9, 12.3, .15); x, y = [], []                                 # companions' own halo from the centrals' mean relation (Simba keeps no peak mass)
    for a, z in zip(b[:-1], b[1:]): k = c & (lm >= a) & (lm < z); (x.append((a + z) / 2), y.append(np.median(np.log10(S["Mv"][k])))) if k.sum() > 10 else None
    S["Mc"] = 10 ** np.interp(lm, x, np.maximum.accumulate(y)); S["Mv"] = np.where(c, S["Mv"], S["Mc"]) * 1.16; S["Rv"] = S["Rv"] * 1.28; return S      # M200c to virial mass and radius, concentration about 7


def model(o):
    hw, red, area, A, var, sim = o.get("hw", True), o.get("red"), o.get("area", 2720.), o.get("A", A0), o.get("var", "main"), o.get("sim", "um"); key = "coll_main" if sim == "um" and area == 2720. else f"coll_{sim}_{area:.0f}"
    def make():
        S = L.cached("um_small", None) if sim == "um" else L.cached("simba_b", simba); R = L.cached(key, lambda: collect(S, area, hw)); T, D, info = table(R, lnw(var, A), hw, red); return T.astype("f4"), D
    return L.cached(f"T_{key}_{var}_{A:.3f}" + ("" if hw else "_nohw") + ("" if red is None else "_red" if red else "_blue"), make)


def row(o):
    d, C, X = skydata(o.get("hw", True), o.get("red")); T, D = model(o); Y, B = finish(T, D); F = Fit(d, C, Y, B, o.get("cut", lambda s, c, b, r: np.ones(len(s), bool)), o.get("common", .07)); return F.run(), F, X, Y


def refine(r):
    """best f between the grid points: parabola through the lowest point of the stored curve and its neighbours (pchip can only put a minimum on a grid point)"""
    c = np.array(r["curve"]); i = int(np.argmin(c[:, 1]))
    if i in (0, 1, len(c) - 1): return float(c[i, 0])
    a = np.polyfit(np.log(c[i - 1:i + 2, 0]), c[i - 1:i + 2, 1], 2); return float(np.exp(-a[1] / (2 * a[0])))


def words(R):
    R = {k: {**v, "f": refine(v)} for k, v in R.items()}
    m = R["main"]; rows = {k: v for k, v in R.items() if k in ROWS and k != "main"}; W = []
    if not all(v["ok"] for v in (m,)): return ["CANNOT TELL"] * 3
    lo = min(m["worse"].values()); w1 = "BRAKING SEEN" if lo >= 25 else "NO BRAKING SEEN" if lo < 4 else "CANNOT TELL"; fr = [k for k, v in rows.items() if min(v["worse"].values()) < 25]
    W.append(w1 + (f" [FRAGILE: {', '.join(fr)}]" if w1 == "BRAKING SEEN" and fr else ""))
    f = m["f"]; a = "LIKE AN ORDINARY HALO" if .67 <= f <= 1.5 else "WEAKER" if m["r3"][1] < .7 else "HARDER" if m["r3"][0] > 1.4 else "CANNOT TELL"
    b = dict(zip(("LIKE AN ORDINARY HALO", "WEAKER", "HARDER"), (lambda x: .5 <= x <= 2, lambda x: x < .7, lambda x: x > 1.4))); bad = [k for k, v in rows.items() if a in b and not b[a](v["f"])]; W.append((a if not bad else "CANNOT TELL") + f" (main fit alone: {a}" + (f"; rows against it: {', '.join(bad)}" if bad else "") + ")")
    W.append(("IT CAN" if m["light"] < 9 else "IT CANNOT" if m["light"] >= 25 else "CANNOT TELL") + f" (light's halos worse by {m['light']:.1f}, asks for f {m['light_f']:.2f}; at f 1 worse by {m['light_f1']:.1f})")
    return W


if __name__ == "__main__":
    R = json.load(open(J)) if os.path.exists(J) else {}; al = {**ROWS, **FREE}
    for k in [x for x in sys.argv[1:] if x != "words"]:
        t = time.time(); r, F, X, Y = row(al[k]); R = json.load(open(J)) if os.path.exists(J) else {}; R[k] = r; json.dump(R, open(J, "w"), indent=0); print(f"{k}: {text(r)} [{time.time() - t:.0f} s]", flush=True)
        if k == "main": np.savez(os.path.join(BIG, "main_fit.npz"), d=F.d, k=F.k, X=X, Y=Y, Cs=F.Cs)
    if "words" in sys.argv:
        for v in R.values(): v["f"] = refine(v)
        o = [f"{k}: {text(R[k])}" for k in al if k in R]; w = words(R); o += ["== words"] + [f"{i + 1}. {x}" for i, x in enumerate(w)] + ["information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"]
        print("\n".join(o)); open(os.path.join(HERE, "bb_main.out"), "w").write("\n".join(o) + "\n")
