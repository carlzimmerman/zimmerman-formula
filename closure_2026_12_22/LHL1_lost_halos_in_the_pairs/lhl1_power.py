"""LHL1 A2, an extra after its count (not in ADDENDUM_A2.md): what would today's test read if pairs fell in the ordinary way and the data were better? No vote.
  python3 -W ignore -B lhl1_power.py
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import sys, os, json, math; sys.dont_write_bytecode = True; HERE = os.path.dirname(os.path.abspath(__file__)); sys.argv = ["x"]; sys.path.insert(0, HERE)
import lhl1_pairs as L, numpy as np, inspect; from concurrent.futures import ProcessPoolExecutor
TS = json.load(open(HERE + "/lhl1_simba_real.json"))["P|main"]["t"]; CLK = (("one", 2.), ("one", 3.5)) + tuple(("kwh", m) for m in L.KP.MU7) + (("own", .08), ("own", .13)); SRC = inspect.getsource(L.WS.score); assert SRC.count(".05 ** 2") == 1
def job(a):
    pe, we, fl = a; Z = L.load(); D = Z["Z"]["D"].copy() if not hasattr(L, "_k") else L._k.copy(); L._k = D.copy(); D[:, :, 1] *= pe; q, t = "main", TS
    s = np.array([[L.at(Z["S"][n, k], q, t) for k in L.WS.SD] for n in L.WS.DR]); al = tuple((n, x, e * we) for n, x, e in L.NEW); D[:, :, 0] = .5 * math.log(L.NEW[0][1]) - np.log(Z["S0"][:, :, 0]) + np.log(s)
    ns = dict(math=math); exec(SRC.replace(".05 ** 2", f"{fl} ** 2"), ns); L.WS.score = ns["score"]; L.L_["Z"] = dict(D=D, p=Z["Z"]["p"]); r = L.score(q, t, al, clocks=[c for c in CLK if ("canonical", "main", c, 1.) in Z["M"]])
    return a, {f: (L.least(r, f, "kwh", "T")[0], L.one(r, f, 2.), L.one(r, f, 3.5), r["o"][f, ("own", .08)]["T"], r["o"][f, ("own", .13)]["T"]) for f in L.FT}
if __name__ == "__main__":
    LG = []; P = lambda s="": (print(s, flush=True), LG.append(s)); J = [(1., 1., .05), (.71, 1., .05), (1., .5, .05), (.71, .5, .05), (.5, .5, .05), (.71, .5, .025), (.5, .5, .025), (.5, .33, .025), (.35, .33, .025)]
    with ProcessPoolExecutor(6) as ex: V = dict(ex.map(job, J))
    P("If pairs fall in the ordinary way (sky mended with S, middle weight): what each clock would read. 3 = strained, 5 = shut"); P("pairs' errors x, weight's error x, common error of a ring (today 0.05) | canonical, alt: soft where held with light; one stiffness 2; 3.5; threshold 0.08, 0.13 with light")
    for a in J: P(f"  {a[0]:4.2f} {a[1]:4.2f} {a[2]:5.3f} | " + "   |   ".join(" ".join(f"{x:5.2f}" for x in V[a][f]) for f in L.FT))
    P("LHL1 A2, extra; no vote; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"); open(HERE + "/lhl1_power.out", "w").write("\n".join(LG) + "\n")
