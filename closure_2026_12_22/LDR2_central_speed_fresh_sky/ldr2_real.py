#!/usr/bin/env python3
"""LDR2 the fresh sky (FROZEN_CRITERIA.md 4a626f33aa). python3 -W ignore -B ldr2_real.py <foot> "<row>" [sky] -> tmp/real/*.json. kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing"""
from ldr2_core import *; OD = os.path.join(T2, "real"); os.makedirs(OD, exist_ok=True)
ROWS = {"main": {}, "pairs weighted": dict(pairw=True), "pairs 30 to 200 kpc": dict(rmax=200.), "pairs 75 to 300 kpc": dict(rmin=75.), "z below 0.07": dict(k=lambda S: S["z"] < .07), "z above 0.07": dict(k=lambda S: S["z"] >= .07), "lines 180 and 215": dict(lines=(180., 215.)), "lines 200 and 235": dict(lines=(200., 235.)), "lone by 0.3 dex": dict(sky="fresh_iso3"), "lone by 0.7 dex": dict(sky="fresh_iso7"), "one weight for all stars": dict(wc=2.1), "gas 0.3 for the slow": dict(gas_=(.3, .9, .9)), "orbits +0.25": dict(beta=.25), "orbits -0.25": dict(beta=-.25), "two-body force": dict(two=True), "speeds better than 7 per cent": dict(k=lambda S: S["es"] < .07)}
if __name__ == "__main__":
    f, nm = sys.argv[1], sys.argv[2]; sk = sys.argv[3] if len(sys.argv) > 3 else "fresh"; r = dict(ROWS[nm]); S = sky(r.pop("sky", sk) if sk == "fresh" else sk); k = r.pop("k", None); inf = json.load(open(os.path.join(T2, "ka.json")))["infl"]; o = abc(S, f, inf, keep=None if k is None else k(S), nb=NW if nm == "main" else 100, **r); w = word(o); e = lambda q: [float(np.exp(q[0])), float(q[1:].std())]; res = dict(row=nm, sky=sk, word=w[0], A=w[1], B=w[2], c=w[3], C=[float(o["C"][0]), float(o["C"][1:].std())], **{n: dict(q=e(o[n]["q"]), hosts=o[n]["hosts"], pairs=o[n]["pairs"], kms=o[n]["kms"]) for n in CL})
    if nm == "main":
        LH = lnH(S, f); x = np.log(np.array(inf)); sg = S["sg"]; y, e7, mid, n7 = [], [], [], []
        for p, q in zip(SB[:-1], SB[1:]): u = S["has"] & (sg >= p) & (sg < q); d, rr = q_of(S, u, LH, f, max(inf), nb=100); y.append(d[0]); e7.append(d[1:].std()); mid.append(float(sg[rr["H"]].mean())); n7.append([rr["hosts"], rr["pairs"]])
        s = shape(np.array(mid), np.array(y), np.array(e7)); res["bins"] = dict(q=np.exp(y).tolist(), e=[float(v) for v in e7], speed=mid, n=n7, word=s[0], level=s[1], power=s[2], slope=s[3], p=[s[4], s[5]]); cl = classes(S); Y, X_, ER, cell = [], [], [], []
        for a, n in enumerate(CL):
            for p, q in zip(MB[:-1], MB[1:]):
                u = S["has"] & cl[n] & (S["lm"] >= p) & (S["lm"] < q)
                if u.sum() < 25: continue
                d, rr = q_of(S, u, LH, f, inf[a], nb=100); lm = float(S["lm"][rr["H"]].mean()); ds = float(np.log(sg[rr["H"]]).mean() - np.log(sg[S["has"] & cl[n]]).mean()); Y.append(d[0]); ER.append(d[1:].std()); X_.append([a == 0, a == 1, a == 2, lm - 11.2]); cell.append([n, float(p), float(q), float(np.exp(d[0])), float(d[1:].std()), rr["hosts"], rr["pairs"], lm, float(sg[rr["H"]].mean())])
        A = np.array(X_, float); w_ = 1 / np.array(ER) ** 2; I_ = np.linalg.inv(A.T @ (A * w_[:, None])); b = I_ @ (A.T @ (w_ * np.array(Y))); chi = float((w_ * (np.array(Y) - A @ b) ** 2).sum()); res["D"] = dict(m=float(b[3]), e=float(I_[3, 3] ** .5), chi=chi, dof=len(Y) - 4, cells=cell, word="MASS ADDS NOTHING SEEN" if abs(b[3]) < 2 * I_[3, 3] ** .5 else "MASS ADDS TOO")
    json.dump(res, open(os.path.join(OD, f"{sk}_{f}_{nm.replace(' ', '_')}.json"), "w")); print(sk, f, nm, "done", flush=True)
