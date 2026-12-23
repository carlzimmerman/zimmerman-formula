"""GWP1 section 5: groups, with settings taken from the grade and nothing changed.  python3 -W ignore -B gwp_groups.py N SETTING ...   (SETTING as A2_t4_L2)  -> gwp_groups.out
The 20 groups of QX5 as OPR7 and FCP1 used them: gas and whole mass at R2500 and R500. Their body: geometric mean of the gas at the two radii (alone, or doubled for stars equal to gas), a power law between and inside, growing as r out to 2000 kpc like the clusters' bodies.
A run gives q(r), the cold mass over the law's. Each group's model mass is its ordinary mass plus q times the law's cold mass round it. Printed: mean log10(measured/model), from no stars to stars equal to gas.
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
from gwp_grid import *
sys.path.insert(0, os.path.join(HERE, "..", "OPR7_three_regime_clock")); import opr7_groups as Gp
RR = np.array([50., 100., 150., 200., 300., 500., 700., 1000.])
def body(st):
    """st 1: gas alone, 2: stars equal to gas"""
    g = lambda k: math.exp(np.mean([math.log(k(x)) for x in Gp.GR])); r1, r2 = g(lambda x: x["R25"]), g(lambda x: x["R5"]); m1, m2 = g(lambda x: x["pts"][0]["M_gas"]) * st, g(lambda x: x["pts"][-1]["M_gas"]) * st; s = math.log(m2 / m1) / math.log(r2 / r1)
    r = [20, 30, 50, 70, 100, 150, 200, 300, 400, 500, r2, 700, 1000, 2000]; r = sorted(r); m = [m2 * (x / r2) ** s if x <= r2 else m2 * x / r2 for x in r]; return dict(name="group%d" % st, z=.02, Mt=m[-1], r=r, m=m)
def miss(f, q, st):
    d = []
    for g in Gp.GR:
        for p in g["pts"]: a = T.A0[f] * p["r_kpc"] ** 2 / T.G; b = p["M_gas"] * st / a; d.append(math.log10(p["M_obs"] / (a * (b + math.exp(np.interp(math.log(p["r_kpc"]), np.log(RR), np.log(np.maximum(q, 1e-3)))) * T.KL(b)))))
    return float(np.mean(d))
def parse(s): a, t, l = s.split("_"); return (a[0], float(a[1:]), float(t[1:]), int(l[1:]))
def one(a):
    f, st, s, e = a; p = BIG + "/cl/group%d_%s_%s_e%g.json" % (st, f, s if isinstance(s, str) else nm(s), e)
    if not os.path.exists(p): B = body(st); json.dump(cluster(B, f, 0 if isinstance(s, str) else s[2], .35, e, **(dict(push=0.) if isinstance(s, str) else kw_(s))), open(p, "w"))
    return json.load(open(p))
if __name__ == "__main__":
    n = int(sys.argv[1]); S = ["nopush"] + [parse(x) for x in sys.argv[2:]]; J = [(f, st, s, e) for s in S for f in FT for st in (1, 2) for e in EE]
    for st in (1, 2): B = body(st); P("body %d: %.2e Msun at 2000 kpc; at 200 kpc %.2e, at 500 kpc %.2e" % (st, B["Mt"], np.interp(200, B["r"], B["m"]), np.interp(500, B["r"], B["m"])))
    with ProcessPoolExecutor(n) as ex: O = dict(zip(J, ex.map(one, J)))
    for f in FT:
        P("%s: the law alone: %+.3f to %+.3f dex (FCP1: %s)" % (f, *sorted(miss(f, np.ones(8), st) for st in (1, 2)), dict(canonical="+0.20 to +0.36", alt="+0.16 to +0.32")[f]))
        for s in S:
            for e in EE: a, b = sorted(miss(f, O[f, st, s, e]["q"], st) for st in (1, 2)); P("  %-12s history %.2f: %+.3f to %+.3f dex: %s | q at 100 200 300 500 700 kpc, gas alone: %s" % (s if isinstance(s, str) else nm(s), e, a, b, "GROUPS AGREE" if a <= .10 and b >= -.10 else "GROUPS MISS, too light" if a > .10 else "GROUPS MISS, too heavy", " ".join("%.1f" % O[f, 1, s, e]["q"][i] for i in (1, 3, 4, 5, 6))))
    P(END); open(HERE + "/gwp_groups.out", "w").write("\n".join(LG) + "\n")
