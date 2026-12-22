#!/usr/bin/env python3
"""WFI1, second program, an afterthought: written AFTER the real speeds were seen. It changes nothing in blind.out.

In blind.py the two rows "simulated colour by halo mass" draw their colours once, and read "halo mass" as the mass of the halo
the galaxy lives in. On the canonical footing one of them decides whether the word is FRAGILE. How much hangs on the draw of
the random numbers, and on the reading? Here: strengths 0.4, 0.5 and 0.6; 60 draws of the colours for the reading of blind.py,
12 for two other readings; draw 0 is the one of blind.py. Information only; adopts nothing; kappa = 1/2, 5.41 and L* are
FITTED; footings never pooled.

Run after blind.py, with the same WFI_BLIND_CACHE:  python3 -B blind_after.py
"""
import json, os
import numpy as np
import blind as B

READ = {"halo it lives in": None, "own halo, today": "m", "own halo, at its peak": "mp"}
NSEED = {"halo it lives in": 60, "own halo, today": 12, "own halo, at its peak": 12}


def masses():
    """own halo masses of the simulated hosts, in the order of the pair list"""
    fn = os.path.join(B.CACHE, "host_masses.npz")
    if not os.path.exists(fn):
        d = np.memmap(B.SIMFILE, dtype=B.SIMDT, mode="r")
        g = np.concatenate([np.array(b[((b["flags"] & 16) == 0) & (b["obs_sm"] > 1e9)][["id", "m", "mp", "obs_sm"]])
                            for b in (d[i:i + 1000000] for i in range(0, len(d), 1000000))])
        g, q = g[np.argsort(g["id"], kind="stable")], B.sim_pairs()
        assert np.allclose(np.log10(g["obs_sm"][q["hg"]].astype(float)), q["hlm"])
        np.savez(fn, m=g["m"][q["hg"]], mp=g["mp"][q["hg"]])
    return dict(np.load(fn))


def job(j):
    reading, strength, seed, m = j
    q, plain = dict(B.D["Q"]), np.random.default_rng
    if READ[reading]:
        q["hmh"] = masses()[READ[reading]].astype(float)
    B.rng = lambda *t: plain([B.SEED + seed] + [int(x) for x in t])       # seed 0: the very colours of blind.py
    R = [B.real_side(B.D["P"], n) for n in B.SAMPLES]
    S = [B.sim_side(q, n, r, strength=strength) for n, r in zip(B.SAMPLES, R)]
    L = B.sim_lines(S, B.targets(R), B.rng(3, 8, {0.4: 2, 0.6: 3}.get(strength, 9)))        # the tags of blind.py's rows
    return {f: B.score(m, L, f) for f in B.A0}, [s.netK[0] / s.netK[1] for s in S], L["base"]["IN"]


if __name__ == "__main__":
    J = json.load(open(B.JS))
    assert J["check1"]["pass"] and J["check2"]["pass"] and J["program_sha256"] == B.sha() and "main" in J
    B.GATE_OPEN = True
    masses()
    R = [B.real_side(B.real_pairs(), n, speeds=True) for n in B.SAMPLES]
    m = B.measure(R, B.rng(6), B.NDRAW)
    assert np.allclose(m["r"], J["ratios"]["r"], atol=1e-5)
    keys = [(a, s) for a in READ for s in (0.4, 0.5, 0.6)]
    done = B.share_out(job, [(a, s, k, m) for a, s in keys for k in range(NSEED[a])])
    B.say(__doc__.split("\n\n")[0] + "\n" + "\n".join(__doc__.split("\n")[2:7]))
    B.say("\nReal company ratio, blue over red, net of chance neighbours: near %.2f, far %.2f" % tuple(s.netK[0] / s.netK[1] for s in R))
    B.say("Measured r: %s\n" % B.fmt(m["r"]))
    for i, (a, s) in enumerate(keys):
        n0 = sum(NSEED[b] for b, _ in keys[:i])
        g = done[n0:n0 + NSEED[a]]
        B.say("%-22s strength %.1f   company ratio near %.2f far %.2f   IN line %s" % (
            a, s, *np.mean([x[1] for x in g], 0), B.fmt(np.mean([x[2] for x in g], 0))))
        for f in B.A0:
            o = [x[0][f] for x in g]
            w = [x["word"] for x in o]
            v = np.array([x["x"] for x in o])
            B.say("    %-10s x %+.2f (scatter of the draws %.2f, stated error %.2f)   words of %d draws: %s" % (
                f, v.mean(), v.std(), np.mean([x["ex"] for x in o]), len(g),
                ", ".join("%s %d" % (k, w.count(k)) for k in sorted(set(w), key=w.count, reverse=True))))
            old = J["rows"].get("simulated colour by halo mass, strength %.1f" % s)
            if not READ[a] and old:
                assert abs(v[0] - old[f]["x"]) < 1e-4, "draw 0 must be the one of blind.py"
                B.say("               the draw of blind.py: x %+.2f, %s; %d of the other %d draws give a larger x" % (
                    v[0], w[0], np.sum(v[1:] > v[0]), len(g) - 1))
    open(os.path.join(B.HERE, "blind_after.out"), "w").write("\n".join(B.LINES) + "\n")
