"""STO1, addendum B: galaxies fed what the light of lone galaxies allows, 20 and 30 times their ordinary mass.
  python3 -W ignore -B sto1_supply.py run N mass,mass     python3 -W ignore -B sto1_supply.py read -> sto1_supply.out
Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled."""
import json, time; from concurrent.futures import ProcessPoolExecutor, as_completed
from sto1_lib import *; HERE = os.path.dirname(os.path.abspath(__file__)); D = BIG + "/supply"; os.makedirs(D, exist_ok=True); GA = ((1.5, .3), (3., 1.5), (6., 2.5)); H = [(X, a, g) for X in (20., 30.) for a in (.5, 1.) for g in GA]
def path(f, M, j): return D + "/%s_%g_x%g_a%g_g%g.json" % (f, M, H[j][0], H[j][1], H[j][2][0])
def job(a):
    f, M, j = a; p = path(f, M, j); t = time.time()
    if not os.path.exists(p):
        old = "%s/gal/%s_%g_%d_main.json" % (BIG, f, M, j)      # histories 0 to 5 of the vote are the runs with 20 times
        if j < 6 and os.path.exists(old): z = json.load(open(old))
        else:
            if H[j] not in Q.REAL: Q.REAL.append(H[j])
            z = galaxy(f, M, Q.REAL.index(H[j])); z["sec"] = time.time() - t
        json.dump(z, open(p + ".tmp", "w")); os.replace(p + ".tmp", p)
    return a, time.time() - t
if __name__ == "__main__":
    if sys.argv[1] == "run":
        J = [(f, float(M), j) for M in sys.argv[3].split(",") for j in (1, 7, 4, 10, 2, 8, 5, 11, 0, 6, 3, 9) for f in ("canonical", "alt")]
        with ProcessPoolExecutor(int(sys.argv[2])) as ex:
            for r in as_completed([ex.submit(job, a) for a in J]): (f, M, j), s = r.result(); z = json.load(open(path(f, M, j))); print("%-9s %g x%g a%g g%g  %4.0f s  %s worst %+.3f at %.0f of %.0f kpc" % (f, M, H[j][0], H[j][1], H[j][2][0], s, "on " if z["on"] else "OFF", z["worst"], z["at"], z["R"]), flush=True)
        sys.exit()
    LG = []; P_ = lambda s: (print(s), LG.append(s)); P_("STO1, addendum B: worst miss of the law from 2 kpc to R/2 and at R, dex; 0.10 is the line")
    for M in (3e11, 1e11):
        for f in ("canonical", "alt"):
            z = [json.load(open(path(f, M, j))) if os.path.exists(path(f, M, j)) else None for j in range(12)]; g = [json.load(open("%s/gal/%s_%g_%d_main.json" % (BIG14, f, M, i))) for i in range(12)]; T_ = lambda L: " ".join("%+.3f" % x["worst"] if x else "  --  " for x in L); h = [x for x in z if x]
            on, mid = sum(x["on"] for x in h), sum(abs(x["worst"]) <= .05 for x in h); w = "not all run (%d of 12)" % len(h) if len(h) < 12 else "HOLDS WITH ROOM" if on >= 10 and mid >= 6 else "HOLDS" if on >= 10 else "DOES NOT HOLD"
            P_("  %-9s %g Msun: fed 20 times %s | 30 times %s : on the law %d of %d, within 0.05 dex %d -> %s" % (f, M, T_(z[:6]), T_(z[6:]), on, len(h), mid, w)); P_("            GWP14's law:  20 times %s | 60 times %s" % (T_(g[:6]), T_(g[6:])))
    P_("STO1 addendum B; information only; adopts nothing; moves no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled"); open(HERE + "/sto1_supply.out", "w").write("\n".join(LG) + "\n")
