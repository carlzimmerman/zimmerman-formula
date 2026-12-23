"""LHL1 A2: the scores of the lone pairs with some rings left out, in four skies, and their power. ADDENDUM_A2.md.
  python3 -W ignore -B lhl1_rings.py [MUTATE]     MUTATE: every ring left out; must read below 0.5 for the pairs' part, exit 1
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import sys, os, json, math; sys.dont_write_bytecode = True; HERE = os.path.dirname(os.path.abspath(__file__)); MUT = "MUTATE" in sys.argv; sys.argv = ["x"]; sys.path.insert(0, HERE)
import lhl1_pairs as L, numpy as np; from concurrent.futures import ProcessPoolExecutor
SK = (("as it was", "one", 0.), ("mended with S", "main", None), ("speed from C", "main", "C"), ("no lost galaxies", "none", 0.)); CUT = {"all rings": (), "beyond 200 kpc": (0, 1), "beyond 100 kpc": (0,), "inside 200 kpc": (2, 3), "no ring": (0, 1, 2, 3)}
R1, R2 = json.load(open(HERE + "/lhl1_simba_real.json")), json.load(open(HERE + "/lhl1_sky_real.json")); TS, TC = R1["P|main"]["t"], R2["desi|main"]["t"]; CLK = (("one", 0.), ("one", 2.), ("one", 3.5)) + tuple(("kwh", m) for m in L.KP.MU7) + (("own", .08), ("own", .13))
def job(a):
    sk, cut, ideal = a; nm, q, t = next(s for s in SK if s[0] == sk); t = TS if t is None else TC if t == "C" else t; Z = L.load(); D = L._keep.copy() if hasattr(L, "_keep") else Z["Z"]["D"].copy(); L._keep = D.copy()
    D = D.copy()
    for r in CUT[cut]: D[:, :, 1, r] = 100.
    if ideal:                                             # data exactly where ordinary fall puts them: ratio to THIS sky = the middle weight, so undo score()'s change of sky first
        s = np.array([[L.at(Z["S"][n, k], q, t) for k in L.WS.SD] for n in L.WS.DR]); D[:, :, 0] = .5 * math.log(L.NEW[0][1] * (1 / .9909 if q == "none" else 1.)) - np.log(Z["S0"][:, :, 0]) + np.log(s)
    L.L_["Z"] = dict(D=D, p=Z["Z"]["p"]); r = L.score(q, t, clocks=[c for c in CLK if ("canonical", "main", c, 1.) in Z["M"]]); L.L_["Z"] = dict(D=L._keep.copy(), p=Z["Z"]["p"]); o = {}
    for f in L.FT:
        w, m = L.least(r, f, "kwh", "T"); o[f] = dict(soft=w, mu=m, softpairs=r["o"][f, ("kwh", m)]["S"], one0=L.one(r, f, 0.), one2=L.one(r, f, 2.), one35=L.one(r, f, 3.5), th08=r["o"][f, ("own", .08)]["T"], th13=r["o"][f, ("own", .13)]["T"], th08p=r["o"][f, ("own", .08)]["S"], th13p=r["o"][f, ("own", .13)]["S"], none=r["none"][0], none2=r["none"][1])
    return a, o
if __name__ == "__main__":
    LG = []; P = lambda s="": (print(s, flush=True), LG.append(s)); cuts = ["no ring"] if MUT else ["all rings", "beyond 200 kpc", "beyond 100 kpc", "inside 200 kpc"]; J = [(s[0], c, i) for c in cuts for s in SK for i in (False, True)]
    with ProcessPoolExecutor(int(os.environ.get("NPROC", 6))) as ex: V = dict(ex.map(job, J))
    if MUT:
        bad = max(v[f][k] for v in V.values() for f in L.FT for k in ("softpairs", "one0", "one2", "one35", "th08p", "th13p")); P(f"every ring left out: the largest pairs' part {bad:.2f} (line 0.5): {'as it must be, nothing left to object with' if bad < .5 else 'FAIL'}; exit 1"); open(HERE + "/lhl1_rings_MUTATE.out", "w").write("\n".join(LG) + "\n"); sys.exit(1)
    W = json.load(open(HERE + "/lhl1_score.json")); d = max(abs(V[s, "all rings", False][f][k] - W[f"{f}|{n}"][w]) for s, n in (("as it was", "as is, the sky of all scores so far"), ("mended with S", "main"), ("speed from C", "t from source C"), ("no lost galaxies", "beside: none of them")) for f in L.FT for k, w in (("soft", "W1"), ("one0", "one0"), ("one35", "one35"), ("th08", "own08"), ("th13", "own13")))
    P(f"{'PASS' if d < .005 else 'FAIL'} known answer: with all rings the page's scores come back, largest difference {d:.4f}")
    KY = (("soft", "soft where held, with light"), ("one2", "one stiffness of 2 per Mpc"), ("one0", "one stiffness of 0"), ("one35", "one stiffness of 3.5"), ("th08", "threshold 0.08, with light"), ("th13", "threshold 0.13, with light"), ("none", "no clock")); out = {}
    for f in L.FT:
        P(f"\n{f}: score in each sky ({', '.join(s[0] for s in SK)}) | power: the same if pairs fell in the ordinary way")
        for c in cuts:
            P(f"  {c}")
            for k, n in KY:
                a = [V[s[0], c, False][f][k] for s in SK]; b = [V[s[0], c, True][f][k] for s in SK]; w = "" if k == "none" else "NO POWER" if max(b) < 3 else "SHUT IN EVERY SKY" if min(a) >= 5 else "AGAINST IT IN EVERY SKY" if min(a) >= 3 else "NO OBJECTION IN ANY SKY" if max(a) < 3 else "HANGS ON THE SKY"; out[f"{f}|{c}|{k}"] = dict(sky=a, power=b, word=w); P(f"     {n:30s} " + " ".join(f"{x:5.2f}" for x in a) + "  | " + " ".join(f"{x:5.2f}" for x in b) + f"  {w}")
    json.dump(out, open(HERE + "/lhl1_rings.json", "w"), indent=0); P("\nLHL1 A2; no vote; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"); open(HERE + "/lhl1_rings.out", "w").write("\n".join(LG) + "\n")
