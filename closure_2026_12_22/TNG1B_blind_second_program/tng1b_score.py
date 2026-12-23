"""TNG1B: W1 of the closing rule at given (q, t), with LHL1's scoring as it stands (called, not changed). Reads a JSON list of [name, q, t, weight, error of weight], writes scores as JSON.
  python3 -W ignore -B tng1b_score.py in.json out.json      Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import sys, os, json
sys.dont_write_bytecode = True; HERE = os.path.dirname(os.path.abspath(__file__)); UP = os.path.dirname(HERE); a, b = [os.path.abspath(x) for x in sys.argv[1:3]]
sys.argv = ["x"]; sys.path.insert(0, UP + "/LHL1_lost_halos_in_the_pairs")
import lhl1_pairs as Q
SEC = {.8821: (.861, .095), .8784: (.874, .098)}; O = {}
for n, q, t, w, e in json.load(open(a)):
    s = Q.score(q, min(max(t, -.25), 2.), (("main", w, e), ("blindalpha",) + SEC[w])); O[n] = {}
    for f in ("canonical", "alt"):
        W1, m = Q.least(s, f, "kwh", "T"); O[n][f] = dict(W1=W1, mu=m, raw2=Q.one(s, f, 2.), clusters=Q.least(s, f, "kwh", "J")[0], own08=s["o"][f, ("own", .08)]["T"], own13=s["o"][f, ("own", .13)]["T"], raw0=Q.one(s, f, 0.), raw35=Q.one(s, f, 3.5), speeds=[float(x) for x in s["speeds"]])
    print(n, q, t, [round(O[n][f]["W1"], 2) for f in O[n]], flush=True)
json.dump(O, open(b, "w"), indent=0, default=float)
