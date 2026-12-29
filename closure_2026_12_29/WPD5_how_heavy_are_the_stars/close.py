"""WPD5 A: a ceiling on the masses from close pairs with hidden stars left free (Newton). argv: count GROUP | try GROUP | tab GROUP ROW | cal GROUP PART | line GROUP | read GROUP
Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, json, time; os.environ["WBM21_ANG"] = "4"; from pathlib import Path
sys.dont_write_bytecode = True; HERE = Path(__file__).resolve().parent; REPO = HERE.parents[1]; sys.path.insert(0, str(REPO / "closure_2026_12_25" / "WBM21_hidden_share_by_sign"))
from wbm21_lib import np, sample, R18, W, P, HD
EX = REPO / "_external_data" / "wpd5"; EX.mkdir(exist_ok=True)
MS = np.round(np.r_[np.arange(.80, 1.2001, .02), 1.3, 1.45, 1.65, 1.9, 2.3, 3.], 3); AL = (0., .4, 1., 1.6, 3.); KK = (0, .05, .12, .2, .3, .45, .65, .9, 1.3, 1.8, 2.5, 3.2)
EDGE = np.r_[np.arange(0, 1.61, .1), 1.8, 2.1, 2.5, 3.2]; NA = 3; NU = len(EDGE) - 1; NC = NU * NA; COPY = 400000; GS = MS[MS <= 1.2001]
ROWS = {"main": {}, "flat": dict(x=1.2), "steep": dict(x=1.8), "k100": dict(k2=1.), "k134": dict(k2=1.34), "scatter": dict(sc=.10), "arc8": dict(ang=8.), "near": dict(half=0), "far": dict(half=1)}
KIND = [(h, a) for h in ("none", "some", "many") for a in (.4, 1.)]


def pick(o, names): return {k: v for k, v in o.items() if k in names}


def pairs(group, ang=4., half=None):
    out = []
    for nm in ("old", "new"):
        D = sample(nm); r = R18.ruwes(nm, D); MG = HD.RC1.MG_of_mass(np.stack([D["M1"], D["M2"]], 1)); lo, hi = (3.5, 7.) if group == "bright" else (7., 11.1); L = D["L"]
        q = (D["gN"] / W.A0["can"] > 20) & (r < 1.10) & (D["s"] * 1000 >= ang * D["d"]) & (MG.min(1) >= lo) & (MG.max(1) <= hi)
        out.append(dict({k: D[k][q] for k in ("s", "d", "M", "vc", "eps", "u", "uo", "kd", "pers", "fin", "ca", "cd")}, l0=L[0][q], l1=L[1][q], l2=L[2][q], v=R18.motions(nm)[q]))
    D = {k: np.concatenate([o[k] for o in out]) for k in out[0]}; q = np.isfinite(D["v"]).all(1)
    if half is not None: q &= (D["d"] < np.median(D["d"])) == (half == 0)
    return {k: x[q] for k, x in D.items()}


def geometry(al, x, n, rng):
    """n orbits seen at a given separation s: speeds squared along and across the line between the stars, in GM/s; sizes a^-x, eccentricities (1+al) e^al"""
    m = 4 * n; e = np.minimum(rng.random(m) ** (1 / (1 + al)), .995); Ma = rng.uniform(0, 2 * np.pi, m); E = Ma + e * np.sin(Ma)
    for _ in range(60): E = E - np.clip((E - e * np.sin(E) - Ma) / (1 - e * np.cos(E)), -.5, .5)
    b = np.sqrt(1 - e * e); r = 1 - e * np.cos(E); X = np.stack([np.cos(E) - e, b * np.sin(E)]); Y = np.stack([-np.sin(E), b * np.cos(E)]) / r; ci = rng.uniform(-1, 1, m); w = rng.uniform(0, 2 * np.pi, m); c, s = np.cos(w), np.sin(w)
    f = lambda Q: np.stack([c * Q[0] - s * Q[1], (s * Q[0] + c * Q[1]) * ci]); p, v = f(X), f(Y); g = np.hypot(*p); wt = g ** (x - 1); k = np.searchsorted(np.cumsum(wt) / wt.sum(), rng.random(n)); k = np.minimum(k, m - 1); p, v, g = p[:, k], v[:, k], g[k]
    return ((p * v).sum(0) / g) ** 2 * g, ((p[0] * v[1] - p[1] * v[0]) / g) ** 2 * g


def noisy(D, i, v, rng, k2):
    z1, z2 = rng.standard_normal((2, len(i))); kd = D["kd"][i]; v = v + np.sqrt(k2) * kd[:, None] * np.stack([D["l0"][i] * z1, D["l1"][i] * z1 + D["l2"][i] * z2], 1); mu = (v + D["pers"][i]) / kd[:, None]; dm = np.hypot(*mu.T); sg = np.sqrt(D["ca"][i] * mu[:, 0] ** 2 + D["cd"][i] * mu[:, 1] ** 2) / dm; return v, dm < D["fin"][i] + 2 * sg


def cell(D, i, v):
    a, b = np.abs(np.sum(v * D["u"][i], 1)), np.abs(np.sum(v * D["uo"][i], 1)); u = np.hypot(a, b) / D["vc"][i]; w = np.minimum((np.degrees(np.arctan2(b, a)) / 90 * NA).astype(int), NA - 1); return np.where(u < EDGE[-1], (np.digitize(u, EDGE) - 1) * NA + w, -1)


def made(D, i, m, kick, geo, rng, k2, sc):
    n = len(i); vc = D["vc"][i] * np.sqrt(np.maximum(1 + sc * rng.standard_normal(n), .3) * m / (1 + D["eps"][i] * rng.standard_normal(n))); s = rng.choice((-1, 1), (2, n)); v = (np.sqrt(geo[0]) * vc * s[0])[:, None] * D["u"][i] + (np.sqrt(geo[1]) * vc * s[1])[:, None] * D["uo"][i]; ph = rng.uniform(0, 2 * np.pi, n)
    return noisy(D, i, v + (kick * D["vc"][i])[:, None] * np.stack([np.cos(ph), np.sin(ph)], 1), rng, k2)


def table(group, row):
    f = EX / ("tab_%s_%s.npz" % (group, row))
    if not f.exists():
        o = dict(x=1.48, k2=1.17, sc=.05); o.update(pick(ROWS[row], o)); D = pairs(group, **pick(ROWS[row], ("ang", "half"))); i = np.resize(np.arange(len(D["s"])), COPY); T, Q = [], []
        for a in AL:
            geo = geometry(a, o["x"], COPY, np.random.default_rng([5, int(10 * a)]))
            for k in (KK if a in (.4, 1.6) else (0,)):
                for m in MS: v, ok = made(D, i, m, np.full(COPY, float(k)), geo, np.random.default_rng([6, int(10 * a), int(100 * k)]), o["k2"], o["sc"]); c = cell(D, i, v); c = c[ok & (c >= 0)]; T.append(np.bincount(c, minlength=NC) / len(c)); Q.append((m, a, k))
        rng = np.random.default_rng(8); lim = D["fin"][i] * D["kd"][i]; r, ph = lim * np.sqrt(rng.random(COPY)), rng.uniform(0, 2 * np.pi, COPY); c = cell(D, i, np.stack([r * np.cos(ph), r * np.sin(ph)], 1)); c = c[c >= 0]; np.savez(f, T=np.array(T), Q=np.array(Q), S=np.bincount(c, minlength=NC) / len(c))
    Z = dict(np.load(f)); ok = np.isfinite(Z["T"]).all(1); Z["T"], Z["Q"] = Z["T"][ok], Z["Q"][ok]; return Z      # departure 1: kinds of motion of which the finder keeps none are left out (0 / 0 before)


def lnl(n, H, it=600):
    H = np.maximum(H, 1e-7); w = np.full(len(H), 1 / len(H)); q = n > 0; Hq, nq, tot, old = H[:, q], n[q], n.sum(), -9e9
    for j in range(it):
        w = w * (Hq @ (nq / (w @ Hq))) / tot
        if j % 40 == 39:
            L = float((nq * np.log(w @ Hq)).sum())
            if L - old < 2e-3: break
            old = L
    return float((nq * np.log(w @ Hq)).sum())


def profile(n, T): L = np.minimum.accumulate([lnl(n, np.r_[T["T"][T["Q"][:, 0] >= g - 1e-6], T["S"][None]]) for g in GS]); return 2 * (L[0] - L)


def ceil(d, cut): return float(np.interp(cut, d + 1e-7 * np.arange(len(d)), GS)) if d[-1] > cut else 9.


def sky(D, hid, al, seed):
    rng = np.random.default_rng([55, seed]); N = len(D["s"]); sh = dict(none=0., some=.14, many=.33)[hid]; todo = np.arange(N); C = np.zeros(NC)
    for _ in range(80):
        if not len(todo): break
        k = len(todo); h = rng.random(k) < sh; m = np.where(h, rng.uniform(1.05, 1.6, k), 1.); kick = np.where(h, np.exp(rng.uniform(np.log(.05), np.log(3), k)), 0.); v, ok = made(D, todo, m, kick, geometry(al, 1.48, k, rng), rng, 1.17, .05); c = cell(D, todo, v); ok &= c >= 0; C += np.bincount(c[ok], minlength=NC); todo = todo[~ok]
    return C


def cal(group, part):
    """part 0 to 11, 40 skies each: 0 to 5 set the line, 6 to 11 check it"""
    D = pairs(group); T = table(group, "main"); h, a = KIND[part % 6]; np.save(EX / ("cal_%s_%d.npy" % (group, part)), np.array([profile(sky(D, h, a, 1000 * part + j), T) for j in range(40)]))


def line(group):
    A = [np.load(EX / ("cal_%s_%d.npy" % (group, p))) for p in range(12)]; at = int(np.argmin(abs(GS - 1))); x = np.concatenate(A[:6])[:, at]; cut = float(np.ceil(10 * max(2.71, np.quantile(x, .975))) / 10); y = np.concatenate(A[6:])[:, at]; print("%s: line %.1f from 240 skies; on 240 fresh ones the true mass is under the ceiling in %.3f" % (group, cut, (y <= cut).mean()))
    for p in range(6, 12): c = np.array([ceil(d, cut) for d in A[p]]); print("   hidden %-5s stretch %.1f: ceiling 10/50/90 per cent" % KIND[p % 6], np.round(np.quantile(c, [.1, .5, .9]), 3))
    (EX / ("line_%s.json" % group)).write_text(json.dumps([cut, float((y <= cut).mean())]))


def read(group):
    cut, ok = json.loads((EX / ("line_%s.json" % group)).read_text()); print("%s, line %.1f, fresh skies right %.3f" % (group, cut, ok))
    for row, o in ROWS.items():
        D = pairs(group, **pick(o, ("ang", "half"))); c = cell(D, np.arange(len(D["s"])), D["v"]); n = np.bincount(c[c >= 0], minlength=NC).astype(float); d = profile(n, table(group, row)); print("%-8s pairs %5d | ceiling on the true mass over the formula's %.3f | 2dlnL at 0.90, 0.94, 0.96, 0.98, 1.00, 1.04:" % (row, n.sum(), ceil(d, cut)), np.round(np.interp([.9, .94, .96, .98, 1., 1.04], GS, d), 1), flush=True)


if __name__ == "__main__":
    a = sys.argv[1:]
    if a[0] == "count": print(a[1], len(pairs(a[1])["s"]))
    if a[0] == "try":
        for al in (0., 1.): r, t = geometry(al, 1.48, 200000, np.random.default_rng(1)); print("stretch", al, "mean along %.3f across %.3f, share over 2: %.6f" % (r.mean(), t.mean(), ((r + t) > 2.000001).mean()))
        D = pairs(a[1]); i = np.resize(np.arange(len(D["s"])), COPY); geo = geometry(1., 1.48, COPY, np.random.default_rng(1)); t0 = time.time(); v, ok = made(D, i, 1., np.zeros(COPY), geo, np.random.default_rng(2), 1.17, .05); print("one template %.2f s, kept %.3f" % (time.time() - t0, ok.mean()))
    if a[0] == "tab": table(*a[1:])
    if a[0] == "cal": cal(a[1], int(a[2]))
    if a[0] == "line": line(a[1])
    if a[0] == "read": read(a[1])
