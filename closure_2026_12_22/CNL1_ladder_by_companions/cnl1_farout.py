#!/usr/bin/env python3
"""CNL1 after the words, NOT frozen: does the hot gas run on beyond 250 kpc? Same photons and tools as cnl1_gas.py, two more rings (300 to 450, 450 to 700 kpc), class 2, by company. Steepness beta and gas inside 250, 450 and 700 kpc for gas that ends at 700 kpc. python3 -W ignore -B cnl1_farout.py -> cnl1_farout.out. kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing"""
from cnl1_gas import *; from lgx1_lib import RG; LC.IN = 9
if __name__ == "__main__":
    P(__doc__.split("python3")[0]); K = json.load(open(os.path.join(HC_, "cnl1_kt.json")))["2"]; d = LC.Data(real=True); kl, rg = rungs(d); out = {}
    for nm, js in (("1 companion", (1,)), ("2", (2,)), ("3-4", (3,)), ("5-7", (4,)), ("8+", (5,))):
        g = (kl == 2) & np.isin(rg, js); kT = float(np.mean([K[j] for j in js])); S = LC.stack(d, g & (d.S0 == 0) & (d.lm >= 11.1), rings=range(9), kT0=kT, Tm=0., edge=700.); ex = (d.T[S["u"]][:, :9] / d.NP[S["u"]][:, :9]).sum(0) / 100; X = S["X"].sum(0).reshape(9, 2).sum(1); V = S["V"].sum(0).reshape(9, 2).sum(1); P(f"{nm} ({S['n']} hosts, {kT:.2f} keV): photons above empty sky per host and 100 s, rings to 30, 60, 100, 150, 200, 250, 300, 450, 700 kpc: " + ", ".join(f"{a / b:.2f} +- {np.sqrt(v) / b:.2f}" for a, v, b in zip(X, V, ex)))
        T = []
        for b in (.30, .37, .45, .55, .65):
            bb = LC.bins_(d); L = [LC.stack(d, g & (d.S0 == 0) & x, rings=range(9), kT0=kT, Tm=0., edge=700., beta=b, rc=30.) for x in bb]; f = LC.fit([l for l in L if l["n"] > 3]); s = (1 + (RG / 30.) ** 2) ** (-1.5 * b); dm = 4 * np.pi * RG ** 2 * s; m = np.r_[0, np.cumsum(.5 * (dm[1:] + dm[:-1]) * np.diff(RG))]; q = LC.sq(f["a"]); T.append((f["chi2"], b, [q * float(np.interp(r, RG, m) / np.interp(250., RG, m)) for r in (250., 450., 700.)], f["dof"]))
        t = min(T); out[nm] = T; P("   steepness beta: " + "; ".join(f"{b:.2f}: chi-square {c:.1f}, gas inside 250 / 450 / 700 kpc {m_[0]:.1f} / {m_[1]:.1f} / {m_[2]:.1f}" for c, b, m_, _ in T) + f"; for {t[3]}")
    json.dump(out, open(os.path.join(HC_, "cnl1_farout.json"), "w"), indent=1, default=float); open(os.path.join(HC_, "cnl1_farout.out"), "w").write("\n".join(LG) + "\n")
