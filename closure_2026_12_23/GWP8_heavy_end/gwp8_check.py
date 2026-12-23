"""GWP8 known answers (FROZEN_CRITERIA.md 4dcaa7a34c).  python3 -W ignore -B gwp8_check.py [MUTATE]   -> gwp8_check.out, gwp8_MUTATE.out (exit 1)
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
from gwp8 import *; MUT = "MUTATE" in sys.argv; LC, bad = [], 0; LDRJ = json.load(open(LDR + "ldr1.json"))
def ok(c, s): global bad; bad += not c; LC.append(("pass  " if c else "FAIL  ") + s); print(LC[-1], flush=True)
lad = {r: D.Ladder(r) for r in "MS"}
for f in FT:
    if not MUT:
        for r, nm in (("M", "main"), ("S", "lone by star mass")): v = np.exp(lad[r].d["lN_" + f][0]) / np.array(LDRJ[nm][f]["N"]) - 1; u = np.exp(lad[r].d["lH_" + f][0]) / np.array(LDRJ[nm][f]["H"]) - 1; ok(max(abs(v)) < .01 and max(abs(u)) < .01, "KA1 %s row %s: LDR1's needs and held shares come back, worst %.4f and %.4f (0.01)" % (f, r, max(abs(v)), max(abs(u))))
    e = [lad[r].need(f, b, HB[f][b], RW, np.full(len(RW), 10 ** (.05 * MUT))) / HB[f][b] - 1 for r in "MS" for b in range(6)]; ok(max(map(abs, e)) < .02, "KA2 %s: the law with the held mass returns the held mass, worst %+.4f (0.02)%s" % (f, max(e, key=abs), ", SABOTAGE: pull 0.05 dex too high" if MUT else ""))
if not MUT:
    for f in FT: N = needs(f, 0, lad["S"]); q = [a / b for a, b in zip(N, NSIM[f])]; n = sum(abs(math.log(x)) < math.log(1.35) for x in q); (ok if f == "canonical" else lambda c, s: (LC.append("      " + s), print(LC[-1])))(n >= 5, "KA3 %s: no push at all needs %s, simulated halos %s, ratio %s: %d of 6 within 35 per cent (5)" % (f, " ".join("%.2f" % x for x in N), " ".join("%.2f" % x for x in NSIM[f]), " ".join("%.2f" % x for x in q), n))
LC.append(("refused, exit 1" if bad else "NOT REFUSED") if MUT else "ALL PASS" if not bad else "%d FAILED" % bad); print(LC[-1]); open(HERE8 + ("/gwp8_MUTATE.out" if MUT else "/gwp8_check.out"), "w").write("\n".join(LC) + "\n" + END + "\n"); sys.exit(1 if bad else 0)
