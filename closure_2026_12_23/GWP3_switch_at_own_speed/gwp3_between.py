"""GWP3, AFTER THE FACT, NO VOTE: is there one share of the theory's own dividing speed that serves both footings? s_c(z) = share x v*(z), share 0.4 and 0.5; GWP2's lines. Chosen after both settings of the frozen page were graded (OWN 0.707, SCALED 0.309).
  python3 -W ignore -B gwp3_between.py N -> gwp3_between.out / .json. Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import sys; from gwp3 import *
SH = (.4, .5)
if __name__ == "__main__":
    J = [a for h in SH for a in cj("SCALED", EE, h / Q["SCALED"])] + [a for h in SH for a in gj("SCALED", (1e11, 1e9, 1e10), h / Q["SCALED"])]; J = [a for a in J if not have([a])]
    with ProcessPoolExecutor(int(sys.argv[1])) as ex: list(ex.map(job, J))
    OUT = {}; P("AFTER THE FACT, NO VOTE. s_c(z) = share x v*(z), falling as H0/H(z)")
    for f in FT:
        for h in SH:
            x = h / Q["SCALED"]; w = cw("SCALED", f, x=x); n, q = gal("SCALED", f, x=x); y = "both lines met" if w[0] == "FITS" and min(n) >= 10 else "clusters " + w[0] + ", galaxies " + ("hold" if min(n) >= 10 else "fail"); OUT["%s_%g" % (f, h)] = dict(C100=w[1], C300=w[2], alone=w[3][1:3], clusters=w[0], gal=n)
            P("%-9s share %.1f (%.0f km/s today): clusters C at 100 kpc %s, at 300 kpc %s, alone %s: %s; galaxies of 12 at 1e9 1e10 1e11: %s; %s" % (f, h, h * vstar(f), F_(w[1]), F_(w[2]), F_(w[3][1:3]), w[0], n, y))
    P(END); json.dump(OUT, open(HERE + "/gwp3_between.json", "w"), indent=0); open(HERE + "/gwp3_between.out", "w").write("\n".join(LG) + "\n")
