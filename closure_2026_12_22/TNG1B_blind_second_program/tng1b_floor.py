"""TNG1B: W2 of the closing rule at given (q, t): KTP1's frozen grade counted again in that sky, way B, one stiffness of 2 per Mpc, weakest voting row (ktp1_mended.py called, not changed).
  OMP_NUM_THREADS=1 python3 -W ignore -B tng1b_floor.py in.json out.json      Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import sys, os, json
sys.dont_write_bytecode = True; HERE = os.path.dirname(os.path.abspath(__file__)); UP = os.path.dirname(HERE); a, b = [os.path.abspath(x) for x in sys.argv[1:3]]
os.environ.setdefault("WGH1_TREE", os.path.dirname(UP) + "/_external_data/ktp1/tree/closure_2026_12_22/MGP1_many_galaxy_pairs"); sys.argv = ["x"]; sys.path.insert(0, UP + "/KTP1_known_truth_pairs")
import ktp1_mended as K
G = K.G; O = {}
for n, q, t, w, e in json.load(open(a)):
    t = min(max(t, -.25), 2.); K.setsky(q, t); O[n] = {}
    for f in ("canonical", "alt"):
        g = G.rep(lambda r: G.P(r, f, 2)[0] * K.change(f, 2, q, t), f, w, e, rows=K.RW); O[n][f] = dict(W2=g["use"], main=g["main"], row=g["row"])
    print(n, q, t, [(round(O[n][f]["W2"], 2), O[n][f]["row"]) for f in O[n]], flush=True)
json.dump(O, open(b, "w"), indent=0, default=float)
