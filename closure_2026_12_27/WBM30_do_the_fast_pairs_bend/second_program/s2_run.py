"""WBM30, second program (blind): made-up skies (C1), then the reading.
argv: known PHI K0 K1     made-up skies K0 to K1-1 with phi planted in the slow pairs, and psi 0, 0.5, 1 in the fast and in the middle ones. Companions drawn from another library than the one that reads. The locked file is not touched.
      c1                  sums them up
      row NAME            one row of the reading (opens the locked file)
      extra               C2, C4, the count without a model
      sum                 table and words
Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
from s2_model import *
PSI = (0., .5, 1.)
ROW = {"main": {}, "zones": dict(cfg="zone"), "heavy": dict(cfg="heavy"), "few": dict(cfg="few"), "many": dict(cfg="many"), "ruwe less": dict(KR=1.), "ruwe more": dict(KR=2.5), "no ruwe weight": dict(ruwe="cut"), "two bells": dict(wings="b"), "one by one": dict(two=1),
       "near": dict(use=lambda S, c: S["grp"] == 0), "far": dict(use=lambda S, c: S["grp"] == 1), "fast from 1.9": dict(fast=1.9), "fast from 1.5": dict(fast=1.5), "RUWE under 1.05": dict(use=lambda S, c: S["ruwe"].max(1) < 1.05), "over 10 arcsec": dict(use=lambda S, c: S["th"] > 10), "none over 5 errors": dict(use=lambda S, c: c < 5),
       "within 10 au": dict(size=(0, 10)), "10 to 40 au": dict(size=(10, 40)), "over 40 au": dict(size=(40, 1e9)), "mine: RUWE lowers the number": dict(norm=False)}
STAR = ("zones", "heavy", "few", "many", "ruwe less", "ruwe more", "no ruwe weight", "two bells", "one by one")
TRUE = np.r_[.05, .1, .15, .1, .05, .05, .05, np.log(7.)]           # noise of the made-up skies: my guess, set before any real change was seen


def chi(D, C): return np.sqrt(np.einsum("ni,ni->n", D, np.linalg.solve(C, D[..., None])[..., 0]))


def plant(S, i, L, W, share, t, g):
    """made-up changes: noise t, and in a share of the pairs (a number, or pair by pair) the bend of a companion drawn by its weight, turned at random"""
    n = len(i); D = noise(S, i).draw(t, S["C"][i], g); hid = np.flatnonzero(g.random(n) < share); c = np.cumsum(W[hid], 1); k = np.minimum((c < (g.random(len(hid)) * c[:, -1])[:, None]).sum(1), W.shape[1] - 1); a = g.uniform(0, 2 * np.pi, len(hid)); x, y = L["bx"][hid, k], L["by"][hid, k]; D[hid] += np.stack([x * np.cos(a) - y * np.sin(a), x * np.sin(a) + y * np.cos(a)], 1); return D


def known(phi, k0, k1):
    S = table(); t0 = time.time(); R = {}
    for nm in ("slow", "quick"): i, L = load(nm, 1); j, M = load(nm, 2); R[nm] = (i, L, weights(S, i, L), M, weights(S, i, M))
    print("weights %.0f s" % (time.time() - t0), flush=True)
    for k in range(k0, k1):
        g = np.random.default_rng([30, 5, k, int(phi * 10)]); i, L, W, M, V = R["slow"]; D = plant(S, i, M, V["W"], phi * V["odds"] / (1 + phi * V["odds"]), TRUE, g); s = fitslow(Pair(noise(S, i), *bends(D, S["C"][i], L, W["W"])), W["odds"]); out = dict(phi0=phi, sky=k, phi=s["phi"], phie=s["e"], o0=s["over0"], o1=s["over1"]); i, L, W, M, V = R["quick"]; c = S["set"][i]; F = {1: [], 2: []}
        for psi in PSI:
            Q = Pair(noise(S, i), *bends(plant(S, i, M, V["W"], psi, TRUE, g), S["C"][i], L, W["W"]))
            for z in (1, 2): r = fitshare(Q.pick(c == z), s["t"]); F[z].append((r["psi"], r["e"], r["over0"], r["over1"]))
        out.update(mid=F[1], fast=F[2]); print("phi %.1f sky %d: phi %.2f +- %.2f | noise %s | fast %s | middle %s | %.0f s" % (phi, k, s["phi"], s["e"], s["t"].round(2), [round(x[0], 2) for x in F[2]], [round(x[0], 2) for x in F[1]], time.time() - t0), flush=True); json.dump(out, open(EXT / ("known_%d_%d.json" % (phi * 10, k)), "w"))


def c1():
    Z = [json.load(open(f)) for f in sorted(EXT.glob("known_*.json"))]; good = True
    for p in (0, .5, 1): v = np.array([[z["phi"], z["phie"], z["o0"], z["o1"]] for z in Z if z["phi0"] == p]); ok = abs(v[:, 0].mean() - p) < .2; good &= ok; print("phi %.1f planted, %d skies: back as %.3f +- %.3f, scatter %.3f, stated %.3f | ln L over 0: %.1f, over 1: %.1f | %s (line 0.20)" % (p, len(v), v[:, 0].mean(), v[:, 0].std(ddof=1) / len(v) ** .5, v[:, 0].std(ddof=1), *v[:, 1:].mean(0), "met" if ok else "NOT MET"))
    for nm in ("fast", "mid"):
        for j, p in enumerate(PSI):
            for some, q in (("8 skies (phi = psi)", [z for z in Z if z["phi0"] == p]), ("all 24", Z)): v = np.array([z[nm][j] for z in q]); ok = abs(v[:, 0].mean() - p) < .15; good &= ok or nm == "mid"; print("psi %-4s %.1f planted, %-20s back as %.3f +- %.3f, scatter %.3f, stated %.3f | ln L over 0: %.1f, over 1: %.1f | %s (line 0.15)" % (nm, p, some, v[:, 0].mean(), v[:, 0].std(ddof=1) / len(v) ** .5, v[:, 0].std(ddof=1), *v[:, 1:].mean(0), "met" if ok else "NOT MET"))
    print("C1", "MET" if good else "NOT MET")


def real(): z = np.load(IN / "locked_change.npz"); return z["D"], z["D1"], z["D2"]


def model(S, i, L, W, D, wings="t", two=0):
    if not two: return Pair(noise(S, i, wings), *bends(D[0][i], S["C"][i], L, W))
    K = W.shape[1] // 2; o = []
    for n, C, Di in ((0, S["C1"], D[1]), (1, S["C2"], D[2])):
        q = slice(n * K, (n + 1) * K); w = W[:, q]; sh = w.sum(1); r, B = bends(Di[i], C[i], {k: L[k][:, q] for k in ("bx", "by")}, w + 1e-300 + (sh < 1e-4)[:, None] * 1e-3); o += [Noise(S["G"][i][:, n], S["grp"][i], S["ruwe"][i][:, n], wings), r, B * sh[:, None]]
    return Two(*o)


def row(nm, D=None, S=None, tag=None):
    o = dict(ROW[nm]); S = S or table(); D = D or real(); wk = {k: o[k] for k in ("cfg", "KR", "ruwe", "norm") if k in o}; mk = {k: o[k] for k in ("wings", "two") if k in o}; use = o["use"](S, chi(D[0], S["C"])) if "use" in o else np.ones(len(S["d"]), bool); fast = o.get("fast", 1.7)
    i, L = load("slow", 1); L = {k: v[use[i]] for k, v in L.items()}; i = i[use[i]]; W = weights(S, i, L, **wk); Q = model(S, i, L, W["W"], D, **mk); s = fitslow(Q, W["odds"]); del L
    i, L = load("quick", 1); L = {k: v[use[i]] for k, v in L.items()}; i = i[use[i]]; W = weights(S, i, L, **wk); w = W["W"]
    if "size" in o: w = w * ((L["a"] >= o["size"][0]) & (L["a"] < o["size"][1])) + 1e-12; w = w / w.sum(1)[:, None]
    Q = model(S, i, L, w, D, **mk); x = S["x"][i]; f = fitshare(Q.pick(x >= fast), s["t"]); m = fitshare(Q.pick(x < min(1.7, fast)), s["t"]); sh = W["odds"] / (1 + W["odds"]); out = dict(slow={k: (v.tolist() if hasattr(v, "tolist") else v) for k, v in s.items()}, fast=f, mid=m, n=[int(use[S["set"] == 0].sum()), int((x < min(1.7, fast)).sum()), int((x >= fast).sum())], a1mid=float(sh[x < min(1.7, fast)].mean())); json.dump(out, open(EXT / ("row_%s.json" % (tag or nm).replace(" ", "_").replace(":", "")), "w"))
    say = lambda r, k: "%.2f +- %.2f (over 0 %.1f, over 1 %.1f)" % (r[k], r["e"], r["over0"], r["over1"]); print("%-29s pairs %5d %3d %3d | phi %s share %.3f of A1's %.3f | psi fast %s | psi middle %s, A1 asks %.2f | noise %s" % (nm, *out["n"], say(s, "phi"), s["share"], s["a1share"], say(f, "psi"), say(m, "psi"), out["a1mid"], np.round(s["t"], 2)), flush=True); return s


def twins(S, fast, slow, k=40):
    """for each pair of the first list the k slow pairs most alike in both magnitudes, distance and RUWE (worse and better star)"""
    X = np.c_[S["G"].max(1) / 1.0, S["G"].min(1) / 1.5, np.log(S["d"]) / .25, S["ruwe"].max(1) / .02, S["ruwe"].min(1) / .03, S["grp"] * 5]; return np.array([slow[np.argpartition(((X[slow] - X[p]) ** 2).sum(1), k)[:k]] for p in fast])


def extra():
    S = table(); D = real(); r = json.load(open(EXT / "row_main.json")); t, ph = np.array(r["slow"]["t"]), r["slow"]["phi"]; g = np.random.default_rng(77); every = np.arange(len(S["d"])); s = np.exp(noise(S, every).X @ t[:7]); u = chi(D[0], S["C"]) / s
    i, L = load("slow", 1); W = weights(S, i, L); sh = ph * W["odds"] / (1 + ph * W["odds"]); lines = (2, 3, 4); count = lambda v: np.r_[[(v > z).sum() for z in lines], np.quantile(v, .68)]; sky = np.array([count(chi(plant(S, i, L, W["W"], sh, t, g), S["C"][i]) / s[i]) for _ in range(20)]); o = count(u[i]); m = sky.mean(0); dev = (o[:3] - m[:3]) / np.sqrt(m[:3]); w = o[3] / m[3] - 1
    print("C2 slow pairs, changes over 2, 3, 4 scaled errors: seen %s, made-up %s, counting errors apart %s | middle 68 per cent: %.3f seen, %.3f made-up, %+.1f per cent | %s" % (o[:3].astype(int), m[:3].round(1), dev.round(1), o[3], m[3], 100 * w, "MET" if (abs(dev) < 3).all() and abs(w) < .03 else "NOT MET"))
    for nm, q in (("near", S["grp"][i] == 0), ("far", S["grp"][i] == 1)): print("   %-4s over 2, 3, 4: %s of %d" % (nm, count(u[i[q]])[:3].astype(int), q.sum()))
    j, M = load("quick", 1); V = weights(S, j, M); c = S["set"][j]; F = j[c == 2]; T = twins(S, F, i); TM = twins(S, j[c == 1], i); Lc = np.linalg.cholesky(S["C"]); white = np.linalg.solve(Lc, D[0][..., None])[..., 0]; pos = {p: k for k, p in enumerate(i)}; tshare = sh[[pos[p] for p in T.ravel()]].mean(); res = []
    ML = {k: M[k][c == 2] for k in ("bx", "by")}
    for _ in range(20): p = T[np.arange(len(F)), g.integers(0, T.shape[1], len(F))]; X = np.einsum("nij,nj->ni", Lc[F], white[p]); q = fitshare(Pair(noise(S, F), *bends(X, S["C"][F], ML, V["W"][c == 2])), t); res.append((q["psi"], q["e"], q["over0"], q["over1"]))
    res = np.array(res); e = res[:, 1].mean(); print("C4 twins, 20 draws: psi %.3f (scatter %.3f, error of one draw %.3f, ln L over 0 %.1f, over 1 %.1f) | share phi gives these slow pairs %.3f | %.1f errors apart | %s" % (res[:, 0].mean(), res[:, 0].std(ddof=1), e, *res[:, 2:].mean(0), tshare, (res[:, 0].mean() - tshare) / e, "MET" if abs(res[:, 0].mean() - tshare) < 2.5 * e else "NOT MET"))
    print("COUNT WITHOUT A MODEL OF HIDDEN STARS: share of pairs whose change is over 2 and over 3 scaled errors (counting error)")
    def say(nm, v, n=None):
        z = [(v > y).mean() for y in (2, 3)]; n = n or len(v); print("  %-34s %6d pairs | over 2: %5.1f +- %.1f per cent (%d) | over 3: %5.1f +- %.1f per cent (%d)" % (nm, len(v), 100 * z[0], 100 * np.sqrt(max(z[0], 1 / n) / n), (v > 2).sum(), 100 * z[1], 100 * np.sqrt(max(z[1], 1 / n) / n), (v > 3).sum()))
    say("fast", u[F]); say("slow twins of the fast", u[T].ravel(), len(np.unique(T))); say("middle", u[j[c == 1]]); say("slow twins of the middle", u[TM].ravel(), len(np.unique(TM))); say("slow, all", u[i])
    for gr, nm in ((0, "near"), (1, "far")): q = S["grp"][F] == gr; say("fast, " + nm, u[F[q]]); say("  slow twins", u[T[q]].ravel(), len(np.unique(T[q]))); q = S["grp"][j[c == 1]] == gr; say("middle, " + nm, u[j[c == 1][q]]); say("  slow twins", u[TM[q]].ravel(), len(np.unique(TM[q])))
    print("What the model asks for, 40 made-up skies each")
    for nm, k in (("fast", 2), ("middle", 1)):
        q = c == k; Mq = {a: M[a][q] for a in ("bx", "by")}
        for psi in (0, .5, 1): v = np.concatenate([chi(plant(S, j[q], Mq, V["W"][q], psi, t, g), S["C"][j[q]]) / s[j[q]] for _ in range(40)]); print("  %-6s psi %.1f: over 2 %.1f, over 3 %.1f per cent" % (nm, psi, 100 * (v > 2).mean(), 100 * (v > 3).mean()))


def word(b, o0, o1, slow=False):
    if slow and b > 1 and o1 >= 4.5: return "MORE"
    if o0 >= 4.5 and o1 < 2: return "THEY BEND AS A1 ASKS"
    if o0 >= 4.5 and o1 >= 4.5: return "SOME BEND, FEWER THAN A1 ASKS"
    if o1 >= 4.5 and o0 < 2: return "THEY DO NOT BEND"
    return "CANNOT TELL"


def total():
    R = {k: json.load(open(EXT / ("row_%s.json" % k.replace(" ", "_").replace(":", "")))) for k in ROW}; print("%-29s %17s | %-34s | %-34s | %-34s" % ("row (* counts in the error)", "slow mid fast", "phi (ln L over 0, over 1)", "psi fast", "psi middle; A1 asks")); W = {}
    for k, r in R.items():
        s, f, m = r["slow"], r["fast"], r["mid"]; W[k] = (word(f["psi"], f["over0"], f["over1"]), word(s["phi"], s["over0"], s["over1"], True)); g = lambda b, z: "%.2f +- %.2f (%5.1f, %5.1f)" % (b, z["e"], z["over0"], z["over1"]); print("%s %-27s %6d %4d %4d | %s | %s | %s %.2f | fast: %s; slow: %s" % ("*" if k in STAR else " ", k, *r["n"], g(s["phi"], s), g(f["psi"], f), g(m["psi"], m), r["a1mid"], *W[k]))
    for nm, get, w in (("phi slow", lambda r: (r["slow"]["phi"], r["slow"]["e"]), 1), ("psi fast", lambda r: (r["fast"]["psi"], r["fast"]["e"]), 0), ("psi middle", lambda r: (r["mid"]["psi"], r["mid"]["e"]), None)):
        v = [get(R[k])[0] for k in ("main",) + STAR]; b, e = get(R["main"]); h = (max(v) - min(v)) / 2; print("%-10s %.3f +- %.3f (fit) +- %.3f (rows) = +- %.3f" % (nm, b, e, h, np.hypot(e, h)) + ("" if w is None else " | WORD %s%s" % (W["main"][w], "".join([", FRAGILE (" + ", ".join(k for k in STAR if W[k][w] != W["main"][w]) + ")"] if any(W[k][w] != W["main"][w] for k in STAR) else []))))
        a, b = get(R["near"]), get(R["far"]); z = abs(a[0] - b[0]) / np.hypot(a[1], b[1]); print("   C3 near %.2f +- %.2f, far %.2f +- %.2f: %.1f errors apart, %s" % (*a, *b, z, "MET" if z < 2.5 else "NOT MET"))


if __name__ == "__main__":
    a = sys.argv[1:]
    if a[0] == "known": known(float(a[1]), int(a[2]), int(a[3]))
    if a[0] == "c1": c1()
    if a[0] == "row": row(a[1])
    if a[0] == "extra": extra()
    if a[0] == "sum": total()
