"""TNG1, after the review, no vote: line 1's soft clock over t with ALL lost galaxies kept and with half of them (tng1_free_words.py has the main number only). python3 -W ignore -B tng1_kept_words.py -> .out
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import sys, os; sys.dont_write_bytecode = True; ME = os.path.dirname(os.path.abspath(__file__)); UP = os.path.dirname(ME); sys.argv = ["x"]; sys.path.insert(0, UP + "/LHL1_lost_halos_in_the_pairs"); import lhl1_pairs as Q; AL = (("main", .8821, .1078), ("blindalpha", .861, .095)); LG = []; P = lambda s="": (print(s, flush=True), LG.append(s))
P("soft clock, light and pairs, canonical / alt; below 3 it is allowed")
for q in ("one", "main", "half"):
    for t in (0., .11, .37, .54, .71, 1., 1.32): s = Q.score(q, t, AL, clocks=[c for c in Q.CL[1:] if c[0] == "kwh"]); P(f"   q {q:4s} t {t:4.2f}: " + " / ".join(f"{Q.least(s, f, 'kwh', 'T')[0]:.2f}" for f in ("canonical", "alt")) + "; by stiffness " + "; ".join(f"{f[:3]} " + " ".join(f"{c[1]:g}:{s['o'][f, c]['T']:.2f}" for c in Q.CL[1:] if c[0] == "kwh") for f in ("canonical", "alt")))
P("TNG1; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"); open(ME + "/tng1_kept_words.out", "w").write("\n".join(LG) + "\n")
