import os, sys, json, math
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
EVP1 = os.path.abspath(os.path.join(HERE, "..", "..", "..", "closure_2026_12_28", "EVP1_every_part_at_once"))
sys.path.insert(0, EVP1)
import evp1_lib as E

MW = E.MW
print("Q grid:", MW["Q"])
print("F grid:", MW["F"])
for foot in E.FEET:
    src = json.load(open(os.path.join(EVP1, f"evp1_search_{foot}.json")))["with row 1b, without part 7"]
    P = dict(src["set"])
    print("\n", foot, "q=", P["q"], "s0=", P["s0"], "k=", P["k"], "p=", P["p"], "X0=", P["X0"], "reads=", P["reads"], "a=", P["a"], "b=", P["b"], "w=", P["w"])
    MM = E.MM
    m = float(E.free(np.array([MM]), np.array([20.]), P)[0])
    print("  free(6.2e10, 20kpc) =", m, " F_max=", MW["F"][-1], " log10(m+1e9)=", np.log10(min(m, MW["F"][-1]) + 1e9))
    r = np.array([20., 50.]); s = .8; gn = E.GK * MM / r ** 2
    g = E.pull(gn * s, gn * (1 - s), MM, s, r, P, E.AK[foot]); full = E.pull(gn * s, gn * (1 - s), MM, s, r, dict(P, X0=np.inf), E.AK[foot])
    hole = float(np.max((1 - np.sqrt(g / full)) * np.array([211.3 / 3.9, 182.8 / 13.7])))
    c, v, t = E.MWI[foot]((P["q"], np.log10(min(m, MW["F"][-1]) + 1e9)))
    print("  chi2=", c, " dV=", v, " t=", t, " hole=", hole)
    print("  terms c/77.9=", c / 77.9, " v/3=", v / 3, " t/3=", t / 3, " over=", max(0., m / MW["F"][-1] - 1), " hole-term=", max(0., hole - 1) / 3)
    print("  part8 =", E.part8(P, foot))
