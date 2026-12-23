"""CXC4: KWH1's count for lone galaxies (light with pairs, theta 0.5) at each stiffness, in LHL1's, LHL2's and (added later) TNG1's skies. LHL1's scoring, weight of WGH3. -> cxc4_galaxies.json
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import sys, os, json; sys.dont_write_bytecode = True; HERE = os.path.dirname(os.path.abspath(__file__)); UP = os.path.dirname(HERE); sys.argv = ["x"]; sys.path[:0] = [UP + "/LHL1_lost_halos_in_the_pairs"]; import lhl1_pairs as Q
AL = (("main", .8821, .1078), ("blindalpha", .861, .095)); O = {f: {} for f in ("canonical", "alt")}
for n, q, t in (("the sky as it was", "one", 0.), ("DESI's crowds", "main", .49), ("TNG300's speeds", "main", 1.32), ("Simba's speeds", "main", 1.56)):
    s = Q.score(q, t, AL)
    for f in O: O[f][n] = {"%g" % c[1]: float(x["T"]) for (g, c), x in s["o"].items() if g == f and c[0] == "kwh"}; print(f, n, {k: round(v, 2) for k, v in O[f][n].items()})
json.dump(O, open(HERE + "/cxc4_galaxies.json", "w"), indent=0)
