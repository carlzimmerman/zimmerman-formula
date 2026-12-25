"""Made-up skies.  usage: twin_step3_madeup.py kind   (kind = true | triple | newt2)   restartable: one json line per sky."""
import sys, os, json, numpy as np, twin_common as t, twin_law as L
kind = sys.argv[1]; NSKY = 60; out = os.path.join(t.HERE, f"twin_step3_{kind}.jsonl")
D = t.load_dwarfs(); C, _ = t.load_clusters(); S = t.Set(C+D); n = len(S.y)
done = {(r["sky"], r["cls"], r["room"]) for r in map(json.loads, open(out))} if os.path.exists(out) else set()
with open(out, "a") as fh:
    for sky in range(NSKY):
        rng = np.random.default_rng([77, dict(true=0, triple=1, newt2=2)[kind], sky])
        law = L.LAWS[sky % len(L.LAWS)]
        lM = S.lM+0.15*t.LN10*rng.standard_normal(n); lr = S.lr+0.05*t.LN10*rng.standard_normal(n)
        y = L.lnS(lM, lr, S.lR, *law)
        if kind == "triple": y = y+np.where(S.d, np.log(3), 0)
        if kind == "newt2": y = np.where(S.d, L.lnS(lM, lr, S.lR, "simple", 1.2, True)+np.log(2), L.lnS(lM, lr, S.lR, "newton"))
        Z = S.sub(np.ones(n, bool)); Z.y = y+S.e*rng.standard_normal(n)
        for cls in (1, 2):
            for nm, dex in (("full", t.FULL), ("half", t.HALF)):
                if (sky, cls, nm) in done: continue
                q = t.test(Z, cls, t.room(dex), ns=1000, seed=1000+sky)
                fh.write(json.dumps(dict(sky=sky, law=str(law) if kind != "newt2" else "clusters newton, dwarfs 2 x simple 1.2", cls=cls, room=nm, T=q["T"], k=q["k"], n=q["n"], viol=q["viol"], gap=q["gap"]))+"\n"); fh.flush()
