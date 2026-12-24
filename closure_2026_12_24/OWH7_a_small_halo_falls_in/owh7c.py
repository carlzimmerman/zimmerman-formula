"""OWH7, departure D5: Andromeda's clock read in this program's runs at 1e11 Msun. python3 -B owh7c.py -> owh7c.out
Reads runs that are not finished too, once they are 2.25 billion years past the first close pass. Information only; adopts nothing; no vote; kappa = 1/2 and 5.41 FITTED; footings never pooled"""
import os, re
import owh7, owh3
SEEN = {"canonical": -.056, "alt": -.084}


def lines(n):
    p = os.path.join(owh7.RUNS, n + ".txt")
    o = []
    for l in open(p) if os.path.exists(p) else ():
        if l[:2] == "t " and "| miss" in l and l.endswith("\n"):
            z = [float(a) for a in l.split("| miss")[1].split()[:10]]
            if len(z) == 10:
                o.append((float(l.split()[1]), float(l.split()[3]), z, abs(float(re.search(r"strays (\S+)", l)[1]))))
    return o


def radii(f):
    R = 48.5 * 10 ** .5 * (9.3603e-11 / float(owh3.FT[f])) ** .5  # the program's own R at 1e10 Msun, carried by the root of the mass over a0
    return [2 * (R / 4) ** (k / 9) for k in range(10)]


def mean(L, ks, a, b):
    v = [sum(z[k] for k in ks) / len(ks) for t, d, z, s in L if a - 1e-6 <= t <= b + 1e-6]
    return sum(v) / len(v) if v else None


def main():
    O = []
    say = lambda s: (O.append(s), print(s))
    p = lambda v: "%+.3f" % v if v is not None else "not yet"
    say("OWH7 D5: Andromeda's clock, 1e11 Msun joined, share 0.15, in this program. Information only; adopts nothing; no vote; kappa = 1/2 and 5.41 FITTED; footings never pooled")
    for f in owh3.FT:
        r = radii(f)
        ks = [k for k in range(10) if 14 <= r[k] <= 40]
        say("%s: read at %s kpc; Andromeda is seen at %+.3f +- 0.12" % (f, ", ".join("%.0f" % r[k] for k in ks), SEEN[f]))
        for s, a in (("P", "alone"), ("Pg", "alonePg")):
            c = owh7.load("%s_%s_1e11" % (a, f))
            lone = max(abs(c["lm"][k]) for k in ks) if c else None
            word = []
            for q in owh3.ORB:
                L = lines("%s_%s_1e11_%s" % (s, f, q))
                T = next((t for i, (t, d, _, _) in enumerate(L) if 0 < i and d <= min(x[1] for x in L[:i + 1]) and any(x[1] > d for x in L[i + 1:])), None)
                if T is None or L[-1][0] < T + 2.25 - 1e-6:
                    word.append(None)
                    say("  %-2s %-8s not far enough yet" % (s, q))
                    continue
                m = mean(L, ks, T + 1.75, T + 2.25)
                e = max(x[3] for x in L if x[0] <= T + 2.25 + 1e-6)
                word.append(None if e >= .05 else abs(m) <= .1)
                w = min(L, key=lambda x: abs(x[0] - T - 2))
                say("  %-2s %-8s %-8s %+.3f (each radius %s); at 1 and 3 billion years %s %s, at the end %s; galaxies %.0f kpc apart; energy strays %.4f"
                    % (s, q, "NO COUNT" if e >= .05 else "IN TIME" if abs(m) <= .1 else "OFF", m, " ".join("%+.2f" % w[2][k] for k in ks), p(mean(L, ks, T + .9, T + 1.1)), p(mean(L, ks, T + 2.9, T + 3.1)) if L[-1][0] >= T + 2.9 else "not yet",
                       p(mean(L, ks, 6.4, 6.6)), w[1], e))
            no = word.count(False)
            say("  WORD %-2s %s: %s (lone galaxy off by %s at most at these radii)" % (s, f, "NO WORD" if lone is None or lone > .05 else "NOT IN TIME" if no > 1 else "not settled" if None in word else "ALL BUT ONE" if no else "IN TIME", "%.3f" % lone if lone is not None else "?"))
    L = lines("sabotage_canonical_1e11")
    ks = [k for k in range(10) if 14 <= radii("canonical")[k] <= 40]
    say("sabotage, nobody may go over (canonical): %s" % ("at %.2f billion years %+.3f" % (L[-1][0], mean(L, ks, L[-1][0], L[-1][0])) if L else "not run"))
    open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "owh7c.out"), "w").write("\n".join(O) + "\n")


if __name__ == "__main__":
    main()
