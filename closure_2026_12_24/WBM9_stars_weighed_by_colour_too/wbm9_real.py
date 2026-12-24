#!/usr/bin/env python3
"""WBM9, the weak pairs (rules: FROZEN_CRITERIA.md sections 4 and 5).
  nice -n 10 python3 -B wbm9_real.py skies 128     skies whose true masses are the corrected ones -> _external_data/wbm9/corrected.npz
  nice -n 10 python3 -B wbm9_real.py fake N|B k    the reading tried on a made-up sky             -> _external_data/wbm9/fake_*.json
  nice -n 10 python3 -B wbm9_real.py real          the one reading                                -> wbm9.json"""
import sys; sys.dont_write_bytecode = True
import json, os, time
import numpy as np
from wbm9_lib import Lane, FOOTS, SAM, HERE, OUT, share, word, lane_word
from wbm9_check import Read, engine
NAT = {"published orbit shapes": "published", "no hidden stars": "nohidden", "hidden stars in 0.373": "hidden373", "slow hidden stars only": "slow"}
VAR = {"within 0.10 mag": dict(xlim=.1), "within 0.15 mag": dict(xlim=.15), "correction from close lists": dict(samples=("cU", "cR")), "correction above 8 a0": dict(lim=8.0), "near's on far, far's on near": dict(cross=True), "brightness slope too": dict(third=True), "no correction": dict(nocor=True), "match from all strong pairs": dict(way="pool"),
       "shown: WBM5's matching, corrected": dict(way="wbm5"), "shown: WBM5's matching, no correction": dict(way="wbm5", nocor=True)}


def main(step, *a):
    L = Lane(); t = time.time(); B = json.load(open(os.path.join(HERE, "wbm9_strong.json")))
    if step == "skies":
        d = {h + "_" + f: {s: L.delta(s, B[f]["main"]["b"]) for s in "UR"} for h in "NB" for f in FOOTS}; return engine(L, "corrected", int(a[0]), d, tuple(d))
    J = {}; ok = json.load(open(os.path.join(HERE, "wbm9_check.json")))["ok"]; J["checks before"] = ok
    for f in FOOTS:
        fk = None if step == "real" else ("N" if a[0] == "N" else "B_" + f, int(a[1])); v = {s: L.real(s, "all") if fk is None else L.sky("known", s, fk[0])[fk[1]] for s in SAM}; b = B[f]["main"]["b"]; J[f] = o = {}
        dl = {s: np.exp(L.delta(s, b) / 2) for s in ("cU", "cR")}; cs = {h: (lambda k, h=h: {**{s: L.sky("@corrected", s, h + "_" + f)[k] for s in "UR"}, **{s: L.sky("main", s, "N" if h == "N" else "B_" + f)[k] * dl[s] for s in ("cU", "cR")}}) for h in "NB"}
        ps = lambda case: {h: (lambda k, h=h: {s: L.sky(case, s, "N" if h == "N" else "B_" + f)[k] for s in SAM}) for h in "NB"}
        if fk:
            cs = ps("main")                                              # a plain made-up sky is read against plain skies

        def row(nm, R, S, r, boot):
            g = lambda x, h, k: {s: x[h][k, s] for s in "UR"}; z = {k: share(f, {s: r[k, s] for s in "UR"}, g(S, "N", k), g(S, "B", k), k, boot if k == "match" else None) for k in ("fit", "match")}; A = {}
            for h in "NB":
                q = {k: (sum(z[k]["all"]["w"][s] * S[h][k, s] for s in "UR") - z[k]["all"]["n0"]) / z[k]["all"]["D"] for k in z}; A[h] = q["match"] - q["fit"]
            d = z["match"]["all"]["A"] - z["fit"]["all"]["A"]; e = max(A[h].std(ddof=1) for h in "NB"); z["difference"] = dict(d=round(float(d), 3), error=round(float(e), 3), z=[round(float((d - A[h].mean()) / e), 2) for h in "NB"]); z["beta"] = np.round(r["beta"], 3).tolist(); z["scale"] = [round(r["scale", s], 3) for s in "UR"]
            for k in ("fit", "match"):
                for tag in z[k]:
                    for q in ("w", "D", "n0"):
                        z[k][tag].pop(q)
            o[nm] = z; print(f[:3], "%-38s" % nm, "fit %+.2f+-%.2f (z %+.1f %+.1f)  match %+.2f+-%.2f (z %+.1f %+.1f)  differ %+.2f+-%.2f" % (*[z["fit"]["all"][q] for q in ("A", "err", "zN", "zB")], *[z["match"]["all"][q] for q in ("A", "err", "zN", "zB")], d, e), z["beta"], "%.0f s" % (time.time() - t), flush=True)

        def boot(R, n=300, seed=21):
            g = np.random.default_rng(seed); x = [R(v, w={s: g.exponential(size=len(v[s])) for s in SAM}, fit=False) for _ in range(n)]; return {s: float(np.std([y["match", s] for y in x], ddof=1)) for s in "UR"}
        R = Read(L, f); S = {h: R.skies(cs[h], 128) for h in "NB"}; r = R(v); bt = boot(R); r32 = r; row("main", R, S, r32, bt); P0 = {h: R.skies(ps("main")[h], 128) for h in "NB"}; o["balance"] = {s: R.S[s]["info"] for s in "UR"}
        for nm, case in NAT.items():
            Q = {h: R.skies(ps(case)[h], 128) for h in "NB"}
            for h in "NB":
                for q in Q[h]:
                    if q[0] in ("fit", "match"):
                        Q[h][q] = Q[h][q] + S[h][q].mean() - P0[h][q].mean()
            row(nm, R, Q, r32, bt)
        for nm, kw in VAR.items():
            R2 = Read(L, f, **kw); g = ps("main") if kw.get("nocor") else cs; row(nm, R2, {h: R2.skies(g[h], 128) for h in "NB"}, R2(v), boot(R2))
    J["words"] = {}
    for nm in J["canonical"]:
        if nm == "balance":
            continue
        z = {k: {f: J[f][nm][k] for f in FOOTS} for k in ("fit", "match")}; w = {k: word(z[k]) for k in z}; ag = all(max(abs(x) for x in J[f][nm]["difference"]["z"]) < 2 for f in FOOTS); J["words"][nm] = dict(fit=w["fit"], match=w["match"], agree=ag, lane=lane_word(w["fit"], w["match"], ag))
        if nm == "main":
            J["words"][nm].update({k + tag: word(z[k], tag.strip()) for k in z for tag in (" near", " far")})
    m = J["words"]["main"]; fr = [k for k, x in J["words"].items() if k != "main" and k[:5] != "shown" and x["lane"] != m["lane"]]; km = {f: B[f]["pattern"]["word"] for f in FOOTS}; lw = m["lane"]
    if "COMPANION" in km.values() and J["words"]["no correction"]["lane"] != lw:
        lw = "CANNOT TELL"
    J["mass or companion"] = km; J["final"] = ("NO WORD (a check failed); would read " if not all(ok.values()) else "") + lw + ("; FRAGILE by " + ", ".join(fr) if fr else ""); J["agree"] = m["agree"]
    for k, x in J["words"].items():
        print("%-40s" % k, x)
    print("mass or companion", km, "\nAGREE", m["agree"], "\nWORD", J["final"]); json.dump(J, open(os.path.join(HERE, "wbm9.json") if step == "real" else os.path.join(OUT, "fake_%s_%s.json" % a), "w"), indent=1)


if __name__ == "__main__":
    main(*sys.argv[1:])
