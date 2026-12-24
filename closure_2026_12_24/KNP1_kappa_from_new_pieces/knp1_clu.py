"""KNP1 addendum D: clusters with a0 as H alone (V) and with the rate of meetings as 1/H alone (W).  python3 -W ignore -B knp1_clu.py run N | grade
Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled."""
import sys; ASK = sys.argv[1:]; sys.argv = ["knp1_set.py", "none"]
from knp1_set import *
HERE = os.path.dirname(os.path.abspath(__file__)); K.LAWS["V"] = lambda f: dict(k=75., graze=.15, wb=900., afol=1.); K.LAWS["W"] = lambda f: dict(k=75., graze=.15, wb=900., bfol=1.)
if __name__ == "__main__":
    J = [a for z in zip(*[c_(f, v, KD, OLD3) for f in FT for v in "VW"]) for a in z]
    if ASK[0] == "run":
        J = [a for a in J if not os.path.exists(path(a))]; t = time.time(); n = 0
        with ProcessPoolExecutor(int(ASK[1])) as ex:
            for z in as_completed([ex.submit(job, a) for a in J]): n += 1; a, s = z.result(); o = ld(*a); print("%3d of %d, %5.0f s | %-28s %4.0f s  K/law at 100, 200, 300, 500 kpc %s" % (n, len(J), time.time() - t, " ".join(str(x) for x in a[1:]), s, " ".join("%.2f" % o["q"][j] for j in (1, 3, 4, 5))), flush=True)
        print("done"); sys.exit()
    for f in FT:
        P_("\n%s: C in errors at histories %s (minus: too heavy)" % (f, " ".join("%g" % e for e in OLD3))); w = {}
        for v, nm in (("ordinary", "ordinary halos"), ("main", "law on record"), ("V", "a0 as H, rate as on record"), ("W", "a0 fixed, rate as 1/H")):
            if v in "VW" and not have(c_(f, v, KD, OLD3)): P_("  %-28s not all run" % nm); continue
            z = M.fits(f, v, OLD3); w[v] = z[0]; P_("  %-28s %-12s %s" % (nm, z[0], " | ".join("%4.0f kpc %s" % (r, F_([z[1][e, r][0] for e in OLD3])) for r in (50., 100., 200., 300., 500.))))
        if "V" in w and "W" in w: a, b = w["V"] == "FITS", w["W"] == "FITS"; P_("  word, one program: %s" % ("ONLY TOGETHER" if a and b else "IT IS THE MEETINGS" if a else "CLUSTERS SPEAK AGAINST a0 AS H" if b else "EACH OF THEM"))
    P_("\n" + END); open(HERE + "/knp1_clu.out", "w").write("\n".join(LG) + "\n")
