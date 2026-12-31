"""SBT1: do discs settle on the law by themselves, under ordinary gravity, with one cosmic input? Arithmetic in SI; fits nothing.

python3 -B sbt1.py          the vote and the rows, written to sbt1.out
python3 -B sbt1.py kept     the mutation (baryons kept in proportion to speed), written to sbt1_MUTATE_kept.out
SBT1; information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, math
G, C, MSUN, KMSMPC = 6.6743e-11, 2.99792458e8, 1.98847e30, 3.240779e-20
SP = [20, 50, 100, 150, 200, 300]; XS = [1.0, 1.15, 1.3]; LOG = []


def P(s=""): print(s); LOG.append(s)


def run(H0k, a0, ratio, x, kept=False):
    """x = flat speed over V200. Returns the slope, the six offsets in dex, and the speed in km/s at which the two relations cross."""
    H0 = H0k * KMSMPC; fb = 1 / (1 + ratio); veq = fb * a0 / (10 * H0 * x**3); d = []
    for v in SP:
        V = v * 1e3; mc = fb * (V / x)**3 / (10 * G * H0)          # the cosmic share of a body that gathered by ordinary gravity
        if kept: mc *= V / veq
        d.append(math.log10(mc / (V**4 / (G * a0))))               # against the law, M_b = V^4 / (G a0)
    return 4 + (d[-1] - d[0]) / math.log10(SP[-1] / SP[0]), d, veq / 1e3


def word(rows):
    if all(abs(s - 4) <= .2 and max(abs(q) for q in d) <= .1 for s, d, _ in rows): return "DISCS SETTLE ON THE LAW BY THEMSELVES"
    if all(sum(abs(q) > .3 for q in d) >= 4 for s, d, _ in rows): return "NOT BY THEMSELVES"
    return "CANNOT TELL"


def show(label, H0k, a0, ratio, kept=False):
    rows = [run(H0k, a0, ratio, x, kept) for x in XS]; P("\n%s   (H0 %.1f km/s/Mpc, a0 %.3e m/s^2, ratio %.2f)" % (label, H0k, a0, ratio))
    P("  flat speed, km/s      " + "".join("%8d" % v for v in SP) + "    slope   they cross at")
    for x, (s, d, ve) in zip(XS, rows): P("  x = %.2f, offset dex  " % x + "".join("%+8.2f" % q for q in d) + "   %5.2f   %6.0f km/s" % (s, ve))
    s, d, ve = rows[0]; P("  x = 1.00, too many by " + "".join("%8.1f" % 10**q for q in d) + "   (times the mass the law allows)")
    P("  share that must be kept" + "".join("%7.1f%%" % (100 * 10**-q) for q in d) + "   (of the cosmic share, x = 1.00)")
    w = word(rows); P("  word: " + w); return w


def main(kept):
    a0 = C * 67.4 * KMSMPC / 5.79; m = (2e5)**3 / (10 * G * 67.4 * KMSMPC) / MSUN
    k1 = abs(a0 / 1.13e-10 - 1) <= .01; k2 = abs(m / 2.77e12 - 1) <= .01
    P("SBT1: do discs settle on the law by themselves, under ordinary gravity, with one cosmic input?%s" % ("   MUTATION: baryons kept in proportion to speed" if kept else ""))
    P("known answer 1: c H0 / 5.79 at 67.4 km/s/Mpc = %.4e m/s^2 (1.13e-10 asked): %s" % (a0, "holds" if k1 else "FAILS"))
    P("   beside it: 0.94e-10 m/s^2 would need H0 = %.1f km/s/Mpc in the same formula" % (0.94e-10 * 5.79 / C / KMSMPC))
    P("known answer 2: a body with V200 = 200 km/s has M = %.3e Msun (2.77e12 asked): %s" % (m, "holds" if k2 else "FAILS"))
    w = show("THE VOTE", 67.4, a0, 5.36, kept)
    if not (k1 and k2): w = "NOT EVALUABLE"
    P("\nWORD OF THE PAGE: " + w)
    if not kept:
        P("\nrows that carry no vote")
        show("a0 = 0.94e-10", 67.4, 0.94e-10, 5.36); show("H0 = 73.0", 73.0, C * 73.0 * KMSMPC / 5.79, 5.36); show("ratio 5.41", 67.4, a0, 5.41)
    P("\nSBT1; information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled")
    open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "sbt1_MUTATE_kept.out" if kept else "sbt1.out"), "w").write("\n".join(LOG) + "\n")


if __name__ == "__main__": main(len(sys.argv) > 1 and sys.argv[1] == "kept")
