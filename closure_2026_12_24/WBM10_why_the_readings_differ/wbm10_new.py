#!/usr/bin/env python3
"""WBM10: the never-used pairs of WBM7, weighed as a fourth and fifth pool for the frozen test: too few alike, never read for that (DEPARTURES 4). The class New is used by wbm10_predict.py.
  python3 -B wbm10_new.py power     photometry and made-up skies only            -> wbm10_new_power.out (by redirect)
  (a step "read" was planned and never made)"""
from wbm10_read import *
EX = os.path.join(L9.ROOT, "real_research/data/widebinaries/dr4cs1_shell/side/real_research/data/widebinaries/dr4_extract")


class New(Data):
    def __init__(self):
        super().__init__(); self.N = np.load(os.path.join(L9.EXT, "wbm7", "pairs7.npz")); W.EXT["N"] = EX; self.S7 = {}
        for l in ("N", "cN"):
            p = M5.props(self.N, l); p["xb"], p["xf"] = (p[a] - np.interp(p[b], *self.track) for a, b in (("colb", "MGb"), ("colf", "MGf"))); self.S7[l] = p
        X = np.concatenate([self.base(self.P[l]) for l in L9.SAM]); y = np.concatenate([self.m[l] for l in L9.SAM]); tr = np.arange(len(y)) % 2 == 0
        self.co = np.linalg.lstsq(X[tr], y[tr], rcond=None)[0]; r = y[~tr] - X[~tr] @ self.co; self.fitq = (float(y.std()), float(r.std()), float(r.mean()))

    @staticmethod
    def base(p):
        """what the middle speed of a pair on Newton's skies hangs on: separation, distance, error of the scaled speed; cubic"""
        s = np.log(p["sep"]); v = np.log(29.7847 * np.sqrt(p["M"] / (p["sep"] * 1e3))); e = np.exp(p["lnerr"]) * 4.74047 * p["dist"] / 1e3 / np.exp(v); q = np.stack([s, p["dist"] / 250 - 1, np.clip(np.log(e), -6, 1) + 3], 1); C = [np.ones(len(s))]
        for i in range(3):
            C.append(q[:, i])
            for j in range(i, 3):
                C.append(q[:, i] * q[:, j])
                for k in range(j, 3):
                    C.append(q[:, i] * q[:, j] * q[:, k])
        return np.stack(C, 1)

    def pool(self, z, f, l):
        """the new pairs of zone z in list l with a pull above a0 as a pool: weights mix, all, near as in the rules"""
        p, c = self.P[z], self.S7[l]; k = np.flatnonzero(((c["dist"] < 250) == (z == "U")) & (c["gN"] > A0[f])); J = {q: np.concatenate([p[q], c[q][k]]) for q in PROP + ("xb", "xf", "gN", "sep", "M")}
        n0 = len(p["gN"]); y = J["gN"] / A0[f]; wide = np.arange(len(y)) < n0; a = np.flatnonzero((y < 1) & wide); st = np.flatnonzero((y > 4) & wide); b = np.arange(n0, len(y))
        d, j = cKDTree(M5.feats(J, b, z)).query(M5.feats(J, a, z), k=3); found = d[:, 0] < 3; q = np.bincount(j.ravel(), minlength=len(b)).astype(float); o = dict(b=k, found=float(found.mean()), dist=float(np.median(d[:, 0])))
        o["mix"], e0 = tomix(J, st, b); o["all"], e1 = balance(J, a, b, np.ones(len(b))); i = np.flatnonzero(q); w, e2 = balance(J, a, b[i], q[i]); o["near"] = np.zeros(len(b)); o["near"][i] = w
        o["off"] = max(e0, e1, e2); o["eff"] = {k_: round(1 / float((o[k_] ** 2).sum())) for k_ in ("mix", "all", "near")}; return o


def power():
    D = New(); g = np.random.default_rng(1); print("Newton's middle speed from a smooth formula, tested on the other half of the old pairs: spread %.4f, left over %.4f, mean %.4f" % D.fitq)
    for f in FOOTS:
        X = Foot(f); E = {}
        for z in "UR":
            for l in ("N", "cN"):
                s = D.pool(z, f, l); n = len(s["b"]); x = g.normal(0, .64, (400, n)); L = {k: wmeds(x, s[k]) for k in ("mix", "all", "near")}; e = {p: (L[a] - L[b]).std() / X.d[z] for p, (a, b) in PART.items() if p != "raw"}; E[z, l] = e
                h = D.base(D.S7[l])[s["b"]] @ D.co; print(f[:3], z, l, "pairs", n, "partner found %.2f, median distance %.2f, off %.0e" % (s["found"], s["dist"], s["off"]), "effective", s["eff"], "errors in shares", {k: round(float(v), 2) for k, v in e.items()}, "Newton's own contrast %.3f" % (-(s["near"] - s["mix"]) @ h / X.d[z]), flush=True)
        for p in ("second", "whole"):
            ez = {z: sum(1 / E[z, l][p] ** 2 for l in ("N", "cN")) ** -.5 for z in "UR"}; print(f[:3], p, "error far %.2f, near %.2f, together %.2f" % (ez["R"], ez["U"], np.sqrt(sum((X.w[z] * X.d[z] * ez[z]) ** 2 for z in "UR")) / sum(X.w[z] * X.d[z] for z in "UR")))


if __name__ == "__main__":
    globals()[sys.argv[1]]()
