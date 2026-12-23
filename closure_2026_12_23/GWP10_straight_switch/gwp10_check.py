"""GWP10 known answers (section 4; asks for the control runs).  python3 -W ignore -B gwp10_check.py N -> gwp10_check.out   |   MUTATE -> gwp10_MUTATE.out, exit 1: thrown shells get twice what the pool pays
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
from gwp10 import *; import gwp7_check as C7; LC, bad = [], 0
def ok(c, s): global bad; bad += not c; LC.append(("PASS " if c else "FAIL ") + s); print(LC[-1], flush=True)
BALL = dict(band=dict(), calm2=dict(sc=200.), band3=dict(h=3.), twice=dict(pay=.5))
def known(k):
    if k in BALL: take(); C7.NEW = NEW; return C7.ball(**BALL[k])
    if k == "gal old": return galaxy("canonical", 1e9, 3, OWN, prog=OLD)["d"]
    if k == "gal 7": return galaxy("canonical", 1e9, 3, OWN, prog=SEVEN)["d"]
    if k == "clu old": return cluster("group1", "canonical", .4, OWN, prog=OLD)["q"]
    if k == "clu 7": return cluster("group1", "canonical", .4, OWN, prog=SEVEN)["q"]
def books_(o, tx): ok(o["drift"] < .02 * (o["W"] + o["lost"]), "%s: motion, gravity, field energy and pools together stray by %.4f of the largest field energy plus what was handed over (0.02 allowed); %d of 3000 shells thrown, at the worst time %.0f per cent of the charge is calm" % (tx, o["drift"] / (o["W"] + o["lost"]), o["th"], 100 * o["calm"]))
def slope():
    """(c): F and F' as they stand in the program, at twenty values of q/s_c^2 around and across 1"""
    src = {k: open(BIG + "/gwp10_%s.c" % k).read() for k in ("cluster", "galaxy")}; w = 0.
    for k, s in src.items():
        i = s.index("double x = q / (c2); nF[j]"); line = s[i:s.index("nG[j]", i)] + s[s.index("nG[j]", i):].split(";")[0] + ";"; c = BIG + "/gwp10_probe_%s.c" % k
        open(c, "w").write(FS + "void probe(double q, double C2, double *o) { double nF[1], nG[1]; int j = 0; double c2 = C2; " + line + " o[0] = nF[0]; o[1] = nG[0]; o[2] = FS_(__builtin_sqrt(q / C2)); }\n"); subprocess.check_call(["clang", "-O3", "-shared", "-fPIC", "-o", c[:-2] + ".dylib", c, "-lm"]); f = C.CDLL(c[:-2] + ".dylib").probe; f.argtypes = [C.c_double, C.c_double, C.POINTER(C.c_double)]; o = (C.c_double * 3)()
        for u in np.linspace(.02, 1.6, 20): sc2 = 4.7e2 ** 2; f(u * sc2, sc2, o); w = max(w, abs(o[0] - max(0, 1 - u)), abs(o[1] * sc2 + (u < 1)), abs(o[2] - max(0, 1 - u)))
    return w
if __name__ == "__main__":
    if sys.argv[1:] == ["MUTATE"]:
        books_(known("twice"), "SABOTAGE, thrown shells get twice what the pool pays"); s = "refused, exit 1" if bad else "NOT REFUSED"; print(s); open(HERE10 + "/gwp10_MUTATE.out", "w").write("\n".join(LC + [s, END]) + "\n"); sys.exit(1 if bad else 0)
    J = ["gal old", "gal 7", "clu old", "clu 7", "band", "calm2", "band3"]
    with ProcessPoolExecutor(int(sys.argv[1])) as ex: R = dict(zip(J, ex.map(known, J)))
    for a, b, t in (("gal old", "gal 7", "galaxy, 1e9 Msun"), ("clu old", "clu 7", "group of gas alone")): e = float(np.abs(np.array(R[a]) - np.array(R[b])).max()); ok(e == 0, "(a) the old switch put back, %s, canonical: against GWP7's program, largest difference %.1e (0 asked)" % (t, e))
    books_(R["band"], "(b) a lone ball crosses the band, loss and exchange on"); books_(R["band3"], "    the same, nodes 3 per cent apart"); books_(R["calm2"], "    the same, switch twice as high")
    e = slope(); ok(e < 1e-12, "(c) the share F and its slope in both programs against the page's, twenty values of q: largest difference %.1e (1e-12)" % e)
    lad = {r: D.Ladder(r) for r in "MS"}; LDRJ = json.load(open(ROOT + "/closure_2026_12_22/LDR1_weighed_ladder/ldr1.json"))
    for f in FT:
        for r, nm in (("M", "main"), ("S", "lone by star mass")): v = np.exp(lad[r].d["lN_" + f][0]) / np.array(LDRJ[nm][f]["N"]) - 1; u = np.exp(lad[r].d["lH_" + f][0]) / np.array(LDRJ[nm][f]["H"]) - 1; ok(max(abs(v)) < .01 and max(abs(u)) < .01, "(d) KA1 %s, row %s: LDR1's needs and held shares come back, worst %.4f and %.4f (0.01)" % (f, r, max(abs(v)), max(abs(u))))
        e = [lad[r].need(f, b, HB[f][b], RW, np.ones(len(RW))) / HB[f][b] - 1 for r in "MS" for b in range(6)]; ok(max(map(abs, e)) < .02, "(d) KA2 %s: the law with the held mass returns the held mass, worst %+.4f (0.02)" % (f, max(e, key=abs)))
    N = needs("canonical", lad["S"], False); q = [a / b for a, b in zip(N, NSIM["canonical"])]; n = sum(abs(math.log(x)) < math.log(1.35) for x in q); s = "(d) KA3 canonical: no push at all needs %s, simulated halos %s, ratio %s: %d of 6 within 35 per cent (5 asked)" % (F2(N), F2(NSIM["canonical"]), F2(q), n); LC.append(("KA3 holds " if n >= 5 else "KA3 fails, the ladder says nothing ") + s); print(LC[-1])
    LC.append("ALL PASS" if not bad else "%d FAILED" % bad); print(LC[-1]); open(HERE10 + "/gwp10_check.out", "w").write("\n".join(LC + [END]) + "\n"); sys.exit(1 if bad else 0)
