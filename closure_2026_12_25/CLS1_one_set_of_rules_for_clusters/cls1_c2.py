"""CLS1 test C2 (FROZEN_CRITERIA_C2.md): test C with 80,000 charges.   python3 -W ignore -B cls1_c2.py run | grade
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import cls1_c as C, cls1_c_rows as R, sys, os, json
from cls1_lib import BIG, HERE, END, FT
NC = 80000; OUT = BIG + "/c2"; os.makedirs(OUT, exist_ok=True); O = [o for o in C.ORB if o != "alone"]; LINE = .07; MID = .005
def one(f, g, o):
    old = C.NC, C.OUT; C.NC, C.OUT = NC, OUT
    try: return C.one(f, g, o)
    finally: C.NC, C.OUT = old
if __name__ == "__main__":
    if sys.argv[1] == "run":
        for g in ("1e11", "3e10"):
            for o in ("alone", "round500", "o1000_150", "o1500_300"):
                for f in FT: print("==", g, o, f, flush=True); one(f, g, o)
        print("done"); sys.exit()
    L = []; P = lambda s: (print(s), L.append(s)); J = {}; P("Test C2: test C with 80,000 charges. Mass inside the half-light radius, in the cluster less alone, dex, mean of the last half billion years; line: within 0.07 of +0.005\n")
    for f in FT:
        S = {}
        for g in C.GAL:
            a = one(f, g, "alone"); z = {o: one(f, g, o) for o in O}; S.update({(g, o): C.last(z[o]) - C.last(a) for o in O}); P("  %-9s %s: %s | inside 30 kpc %s | left inside 100 kpc %s" % (f, g, "  ".join("%s %+.3f" % (o, S[g, o]) for o in O), " ".join("%+.3f" % (C.last(z[o], 3) - C.last(a, 3)) for o in O), " ".join("%.2f" % 10 ** (C.last(z[o], 8) - C.last(a, 8)) for o in O)))
        fine = {k: abs(d - MID) < LINE for k, d in S.items()}; w = "HOLDS" if all(fine.values()) else "STRAINED" if all(q for k, q in fine.items() if k[1] != "o1000_150") else "DOES NOT"
        n1 = C.last(C.one(f, "1e11", "round500")) - C.last(C.one(f, "1e11", "alone")); n2 = C.last(R.row("charges2", f, "round500")) - C.last(R.row("charges2", f, "alone")); n4 = S["1e11", "round500"]; far = 2 * n4 - n2; st = abs(n4 - n2) < .015
        fr = [k for k, d in S.items() if abs(abs(d - MID) - LINE) < .01] + (["endless charges"] if (abs(far - MID) < LINE) != fine["1e11", "round500"] else []); J[f] = dict(word=w if st else "NOT SETTLED", line=w, fragile=[str(k) for k in fr], round=[n1, n2, n4, far], d={"%s %s" % k: d for k, d in S.items()})
        P("  round orbit, 1e11, with 20, 40, 80 thousand charges: %+.3f %+.3f %+.3f; endless %+.3f: %s\n  WORD %s: %s%s\n" % (n1, n2, n4, far, "SETTLED" if st else "NOT SETTLED", f, J[f]["word"], ", FRAGILE (%s)" % ", ".join(J[f]["fragile"]) if fr else ""))
    P(END); open(HERE + "/cls1_c2.out", "w").write("\n".join(L) + "\n"); json.dump(J, open(HERE + "/cls1_c2.json", "w"), indent=1)
