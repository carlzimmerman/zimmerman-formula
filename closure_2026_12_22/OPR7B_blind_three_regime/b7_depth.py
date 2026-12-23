"""OPR7B, reported without a vote. python3 -B b7_depth.py. G7(b): the law's radius with a host's depth 3 sigma^2 added to the clock's own (the halo as when alone, its switch read at the added depth), and SPARC's Ursa Major galaxies (distance method 4) with sigma 148 km/s. G8: how many last measured points lie beyond a halo of 5.41 M_b."""
import json; from b7_core import *; from b7_sparc import sparc
O = []; P = lambda s: (O.append(s), print(s, flush=True)); S_ = sparc(); RES = {}
def Rlaw(M, a0, mu, th, sig):
    """largest R whose halo keeps the law's pull above the switch at every radius inside, S = own + host's"""
    m = mof(M, a0, mu); S0 = mu / 1e3 * 3 * (sig * 1e3) ** 2 / a0 / KPC; R0 = edge(M, a0, mu, th)[0] * mu / 1e3
    if R0 <= 0: return 0.0
    for R in R0 * np.geomspace(0.999, 0.01, 200):
        SR = L.SRt(R, m / law(m / R ** 2), th)
        if not SR > 0: continue
        x = np.geomspace(R, 0.02 * R, 60); u = law(m / x ** 2); S = SR + S0 + np.r_[0, np.cumsum(0.5 * (u[1:] + u[:-1]) * -np.diff(x))]
        if all(u[i] >= L.u1of(float(S[i]), th) for i in range(0, 60, 3)): return R / mu * 1e3
    return 0.0
um = [g for g in S_ if g["fD"] == 4]; P(f"SPARC galaxies in the sample at the Ursa Major distance: {len(um)}")
for f, a0 in A0.items():
    n = 0.185 ** 2 / 1.185; far = [g["name"] for g in S_ if g["r"][-1] > np.sqrt(KM * g["M"] / a0 / ((1 / 5.41) ** 2 / (1 + 1 / 5.41)))]; P(f"{f}: last measured point beyond a law halo of 5.41 M_b: {len(far)} of {len(S_)} ({100*len(far)/len(S_):.1f} per cent)"); RES[f + "|5.41"] = [len(far), len(S_)]
    for mu in (1, 2, 4, 6.3, 10):
        r = [[Rlaw(M, a0, mu, 0.8, s) for s in (0, 148, 300)] for M in (1e9, 1e10, 1e11)]; b = sum(g["r"][-1] > Rlaw(g["M"], a0, mu, 0.8, 148) for g in um); RES[f"{f}|{mu:g}"] = dict(R=r, ursa=[int(b), len(um)]); P(f"{f} theta 0.8 mu_L {mu:4g}: law radius in kpc alone / sigma 148 / sigma 300: " + "; ".join(f"{M:.0e} {q[0]:.0f}/{q[1]:.0f}/{q[2]:.0f}" for M, q in zip((1e9, 1e10, 1e11), r)) + f"; Ursa Major galaxies measured beyond it {b} of {len(um)}")
json.dump(RES, open(HERE + "/b7_depth.json", "w"), indent=0); open(HERE + "/b7_depth.out", "w").write("\n".join(O) + "\n")
