"""WBM30: the reading. argv: row NAME (one row on the real changes -> _external_data/wbm30/row_NAME.json) | dry NAME PHI PSI SEED (the same on a made-up sky) | checks (C2, C4, counts without a model) | word (all rows, checks, words -> wbm30_read.json)
Refuses unless the rules are committed and unchanged and C1 has been run (known.out).
Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import sys; A_ = sys.argv[1:]; sys.argv[1:] = []
from wbm30 import *
import subprocess
from scipy.spatial import cKDTree
ROWS = dict(main={}, zones=dict(law="zones"), heavy=dict(law="heavy"), few=dict(law="few"), many=dict(law="many"), ru1=dict(how="ru1"), ru25=dict(how="ru25"), cut=dict(how="cut"), two=dict(two=True), stars=dict(stars=True), near=dict(sel="near"), far=dict(sel="far"), ruwe105=dict(sel="ruwe105"), th10=dict(sel="th10"), no5=dict(sel="no5"))
STAR = ("zones", "heavy", "few", "many", "ru1", "ru25", "cut", "two", "stars"); LQ = {2: 6.18, 3: 11.83, 4: 19.33}


def ready():
    g = lambda *a: subprocess.run(["git", "-C", str(H30), *a, "--", "FROZEN_CRITERIA.md"], capture_output=True, text=True).stdout.strip(); return bool(g("log", "--oneline", "-1")) and not g("status", "--porcelain") and (H30 / "known.out").exists()


def real(K): assert ready(), "rules not committed or C1 not run"; Z = np.load(O30 / "locked_change.npz"); assert np.array_equal(Z["id1"], K["id1"]) and np.array_equal(Z["id2"], K["id2"]); return Z["D"], np.stack([Z["D1"], Z["D2"]], 1)


def sides(K, law="old", how="ru", two=False, stars=False, sel=None, zone=None, keep=False):
    r = K["ruwe"].max(1); u = {None: None, "near": K["grp"] == 0, "far": K["grp"] == 1, "ruwe105": r < 1.05, "th10": K["th"] >= 10}.get(sel); C = Stars if stars else Side; kw = dict(use=u, how=how, two=two, keep=keep); return C(law, "slow", K, **kw), C(law, "fast", K, zone=zone, **kw)


def run(name, D, D2, K):
    o = ROWS[name]; A, B = sides(K, **o); X = D2 if o.get("stars") else D
    if o.get("sel") == "no5":                                               # pairs changed by more than 5 errors out, and companions that would do so
        for S in (A, B): S.set(D[S.i]); lim = np.sqrt(28.74 * 1.69); near = np.exp(UR) < lim; S.O = S.O * (S.W * near).sum((1, 2)); S.W = (S.W * near / np.maximum((S.W * near).sum((1, 2), keepdims=True), 1e-9)).astype(np.float32); q = S.len[:, 0] < lim; [setattr(S, a, getattr(S, a)[q]) for a in ("i", "O", "OB", "W", "T", "b", "far", "r")]
    A.set(X[A.i]); B.set(X[B.i]); r, p = analyse(A, B, K); r["n"] = [len(A.i), int((K["x"][B.i] < FAST).sum()), int((K["x"][B.i] >= FAST).sum())]
    if name == "main":
        x = K["x"][B.i]; r["from 1.5"] = answer(share_fast(B, p, x >= 1.5), PS); r["from 1.9"] = answer(share_fast(B, p, x >= 1.9), PS); r["orbits"] = {}
        for nm, z in (("under 10 au", (0, 10)), ("10 to 40 au", (10, 40)), ("over 40 au", (40, 1e9))): Q = sides(K, zone=z)[1]; Q.set(D[Q.i]); r["orbits"][nm] = {k: answer(share_fast(Q, p, u), PS) for k, u in (("fast", x >= FAST), ("middle", x < FAST))}
        a, b = B.dens(p); r["each fast"] = sorted(np.log(b / a)[x >= FAST].round(1).tolist()); np.savez(O30 / "noise_main.npz", p=p, phi=r["phi"][0])
    return r


def checks(D, K, tag=""):
    A, B = sides(K); z = np.load(O30 / ("noise_main%s.npz" % tag)); p, phi = z["p"], float(z["phi"]); g = np.random.default_rng([30, 4]); A.set(D[A.i]); q = (A.len[:, 0] * np.exp(-A.lk(p)[:, 0])) ** 2; F = []; O = phi * A.O; out = {}; G = Side("truth", "slow", K, keep=True)
    for _ in range(12): D_ = G.draw(g.random(len(O)) < O / (1 + O), g, p); F.append((np.einsum("nij,nj->ni", G.T[:, 0], D_) ** 2).sum(1) * np.exp(-2 * G.lk(p)[:, 0]))
    for s in LQ: n = int((q > LQ[s]).sum()); m = np.mean([(f > LQ[s]).sum() for f in F]); out["slow pairs over %d errors" % s] = (n, round(float(m), 1), round(float((n - m) / np.sqrt(m * (1 + 1 / 12))), 2))
    out["middle 68 per cent, real over made-up"] = round(float(np.sqrt(np.quantile(q, .68) / np.mean([np.quantile(f, .68) for f in F]))), 4); out["C2"] = bool(all(abs(out["slow pairs over %d errors" % s][2]) <= 3 for s in LQ) and abs(out["middle 68 per cent, real over made-up"] - 1) <= .03)
    # C4 twins; and the counts without a model
    B.set(D[B.i]); x = K["x"][B.i]; X = lambda i: np.c_[K["G"][i].max(1) / .5, K["G"][i].min(1) / 1., np.log(K["d"][i]) / .15, K["ruwe"][i].max(1) / .02, K["grp"][i] * 5]; T = cKDTree(X(A.i)).query(X(B.i), 20)[1]; qB = (B.len[:, 0] * np.exp(-B.lk(p)[:, 0])) ** 2; fs = x >= FAST; e = (phi * A.O / (1 + phi * A.O)); P = []
    for j in range(20): B.size(A.len[T[:, j]] * np.exp(B.lk(p) - A.lk(p)[T[:, j]])); P.append([answer(share_fast(B, p, u), PS)[0] for u in (fs, ~fs)])
    P = np.array(P); out["C4 twins: psi of the fast, middle; scatter; share that phi gives the twins"] = [P.mean(0).round(3).tolist(), P.std(0, ddof=1).round(3).tolist(), [round(float(e[T[u]].mean()), 3) for u in (fs, ~fs)]]; out["C4"] = bool(all(abs(P[:, k].mean() - e[T[u]].mean()) <= 2.5 * max(P[:, k].std(ddof=1), .05) for k, u in enumerate((fs, ~fs))))
    for nm, u in (("fast", fs), ("middle", ~fs)): t = q[T[u]].ravel(); out["changed by over 2, 3 errors, %s | their slow twins" % nm] = [[round(float((qB[u] > LQ[s]).mean()), 3), round(float(np.sqrt(max((qB[u] > LQ[s]).sum(), 1)) / u.sum()), 3), round(float((t > LQ[s]).mean()), 4)] for s in (2, 3)]
    return out


def word(v, more=False):
    m, e, o0, o1 = v
    if more and m > 1 and o1 >= 4.5: return "MORE THAN A1 ASKS"
    return "BEND AS A1 ASKS" if o0 >= 4.5 and o1 < 2 else "SOME BEND, FEWER THAN A1 ASKS" if o0 >= 4.5 and o1 >= 4.5 else "DO NOT BEND" if o1 >= 4.5 and o0 < 2 else "CANNOT TELL"


if __name__ == "__main__":
    t0 = time.time(); K = table(); c = A_[0]
    if c == "row": D, D2 = real(K); r = run(A_[1], D, D2, K); (O30 / ("row_%s.json" % A_[1])).write_text(json.dumps(r, indent=1)); print(A_[1], "%.0f s" % (time.time() - t0))
    if c == "dry":
        nm, ph, ps, sd = A_[1], float(A_[2]), float(A_[3]), int(A_[4]); o = {k: v for k, v in ROWS[nm].items() if k == "stars"}; A, B = sides(K, law="truth", keep=True, **o); g = np.random.default_rng([30, 8, sd]); n = len(K["d"]); X = np.zeros((n, 2, 2) if o else (n, 2)); O = ph * A.O; X[A.i] = A.draw(g.random(len(O)) < O / (1 + O), g, N0); X[B.i] = B.draw(g.random(len(B.i)) < ps, g, N0); r = run(nm, X, X, K); print("dry", *A_[1:], {k: (np.round(v, 2).tolist() if isinstance(v, (tuple, list)) else v) for k, v in r.items()}, "%.0f s" % (time.time() - t0))
        if nm == "main": print(json.dumps(checks(X, K)))
    if c == "checks": (O30 / "checks.json").write_text(json.dumps(checks(real(K)[0], K), indent=1)); print("checks %.0f s" % (time.time() - t0))
    if c == "word":
        R = {k: json.loads((O30 / ("row_%s.json" % k)).read_text()) for k in ROWS if (O30 / ("row_%s.json" % k)).exists()}; C = json.loads((O30 / "checks.json").read_text()); M = R["main"]; F = lambda v: "%.2f +- %.2f (over 0 %.1f, over 1 %.1f)" % tuple(v)
        for k, r in R.items(): print("%-8s n %s | slow phi %s | fast %s | middle %s (A1 %.2f) | %s | %s" % (k, r["n"], F(r["phi"]), F(r["fast"]), F(r["middle"]), r["middle_A1"], word(r["phi"], True), word(r["fast"])))
        out = dict(rows=R, checks=C)
        for q, more in (("phi", True), ("fast", False), ("middle", False)):
            v = [R[k][q][0] for k in ("main",) + STAR if k in R]; e = float(np.hypot(M[q][1], (max(v) - min(v)) / 2)); w = word(M[q], more); fr = [k for k in STAR if k in R and word(R[k][q], more) != w]; c3 = abs(R["near"][q][0] - R["far"][q][0]) / np.hypot(max(R["near"][q][1], .03), max(R["far"][q][1], .03)); out[q] = dict(value=M[q][0], error=e, word=w, fragile_by=fr, C3=float(c3)); print("%-6s %.2f +- %.2f with the rows | %s%s | near against far %.1f errors" % (q, M[q][0], e, "" if q == "middle" else w, "" if q == "middle" or not fr else ", FRAGILE by " + ", ".join(fr), c3))
        for k in ("from 1.5", "from 1.9"): print("fast", k, F(M[k]))
        for k, v in M["orbits"].items(): print("only companions", k, "| fast", F(v["fast"]), "| middle", F(v["middle"]))
        print("ln likelihood ratio of each fast pair, hidden star over none:", M["each fast"]); [print(k, "|", v) for k, v in C.items()]; (H30 / "wbm30_read.json").write_text(json.dumps(out, indent=1))
