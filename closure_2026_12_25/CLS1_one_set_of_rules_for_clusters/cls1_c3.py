"""CLS1 test C3 (FROZEN_CRITERIA_C3.md): test C with 160,000 charges, the heavier galaxy on two orbits.   python3 -W ignore -B cls1_c3.py run [FOOTING] | grade
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import cls1_c as C, sys, os, json
from cls1_lib import BIG, HERE, END, FT
NC = 160000; OUT = BIG + "/c3"; os.makedirs(OUT, exist_ok=True); LINE, MID = .07, .005; NEW = ("round500", "o1000_150")
def one(f, g, o, n=NC, d=OUT):
    old = C.NC, C.OUT; C.NC, C.OUT = n, d
    try: return C.one(f, g, o)
    finally: C.NC, C.OUT = old
two = lambda f, g, o: json.load(open("%s/c2/%s_%s_%s.json" % (BIG, f, g, o)))
if __name__ == "__main__":
    if sys.argv[1] == "run":
        for o in ("alone",) + NEW:
            for f in ([sys.argv[2]] if len(sys.argv) > 2 else FT): print("==", o, f, flush=True); one(f, "1e11", o)
        print("done"); sys.exit()
    L = []; P = lambda s: (print(s), L.append(s)); J = {}; P("Test C3: the heavier galaxy with 160,000 charges on the round orbit and the deepest, the rest from C2 (80,000). Mass inside the half-light radius, in the cluster less alone, dex, mean of the last half billion years; line: within 0.07 of +0.005\n"); ins = lambda d: abs(d - MID) < LINE
    for f in FT:
        S = {(g, o): C.last(two(f, g, o)) - C.last(two(f, g, "alone")) for g in C.GAL for o in C.ORB if o != "alone"}; old = dict(S); a = one(f, "1e11", "alone"); st, fr = True, []
        for o in NEW:
            z = one(f, "1e11", o); S["1e11", o] = d = C.last(z) - C.last(a); b = old["1e11", o]; far = 2 * d - b; st &= abs(d - b) < .015
            if ins(far) != ins(d): fr.append("%s, endless charges" % o)
            P("  %-9s 1e11 %-9s with 80 and 160 thousand charges %+.4f %+.4f; endless %+.4f | inside 30 kpc %+.3f | left inside 100 kpc %.2f" % (f, o, b, d, far, C.last(z, 3) - C.last(a, 3), 10 ** (C.last(z, 8) - C.last(a, 8))))
        fr += ["%s %s" % k for k, d in S.items() if abs(abs(d - MID) - LINE) < .01]; w = "HOLDS" if all(map(ins, S.values())) else "STRAINED" if all(ins(d) for k, d in S.items() if k[1] != "o1000_150") else "DOES NOT"
        J[f] = dict(word=w if st else "NOT SETTLED", line=w, fragile=fr, d={"%s %s" % k: d for k, d in S.items()}); P("  the six: %s\n  WORD %s: %s%s\n" % ("  ".join("%s %s %+.3f" % (*k, d) for k, d in S.items()), f, J[f]["word"], ", FRAGILE (%s)" % "; ".join(fr) if fr else ""))
    P(END); open(HERE + "/cls1_c3.out", "w").write("\n".join(L) + "\n"); json.dump(J, open(HERE + "/cls1_c3.json", "w"), indent=1)
