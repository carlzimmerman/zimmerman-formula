"""WFI14, post hoc (no word): how much the chi-square moves from one set of drawn errors to the next, and one more row, blue galaxies' masses too high by 0.17 dex on top of MID. python3 -W ignore -B wfi14_after2.py -> wfi14_after2.out
kappa = 1/2, 5.41 and L* are FITTED; adopts nothing; "cold" means cold dark energy, never a particle."""
from wfi14_fit import *
np.seterr(all="ignore"); O = []; P2 = lambda s: (print(s, flush=True), O.append(s)); sky = Sky("kids"); l = {t: light(sky, sim(t)) for t in ("LOW", "LOW_2", "MID", "MID_2", "HIGH", "MID+blue")}; l0 = light(sky, Sim())
for t in ("LOW", "MID"): P2(f"{t}: light over the simulation's with two sets of errors {f(l[t]['a'], 3)} / {f(l[t + '_2']['a'], 3)}")
for t in ("LOW", "MID", "HIGH"):
    for nm in ("desi", "fresh"):
        g = (t if nm == "desi" else "F" + t); v = {d: sp(nm, bt(g, nm, d)) for d in ((1,), (2,), (3,), (4,), (5,), (6,), (1, 2, 3, 4, 5, 6))}; c = {d: Joint(l[t], x).best()[0] for d, x in v.items()}; k = (1, 2, 3, 4, 5, 6); s = np.array([c[(d,)] for d in k]); q = f"; with the second light {Joint(l[t + '_2'], v[k]).best()[0]:.1f}" if t != "HIGH" else ""; m = np.array([np.r_[ONE(v[(d,)], "P"), ONE(v[(d,)], "M")] for d in k])
        P2(f"[{nm}] {t}: chi-square with each of six sets {f(s, 1)}; with their mean {c[k]:.1f} (chance {chi2.sf(c[k], 5):.2g}){q}; sky over box, mean of six, pull {f(np.exp(ONE(v[k], 'P')))}, companions {f(np.exp(ONE(v[k], 'M')))}; one set's scatter, ln: pull {f(m.std(0, ddof=1)[:3], 3)}, companions {f(m.std(0, ddof=1)[3:], 3)}")
P2(f"MID and blue galaxies 0.17 dex too heavy: light over the simulation's {f(l['MID+blue']['a'])} (MID {f(l['MID']['a'])})")
for nm in ("desi", "fresh"):
    v = sp(nm, bt(("" if nm == "desi" else "F") + "MID+blue", nm)); b = Joint(l["MID+blue"], v).best(); P2(f"[{nm}] the same: pull {f(np.exp(ONE(v, 'P')))}, companions {f(np.exp(ONE(v, 'M')))}; chi-square {b[0]:.1f} for 5 (chance {chi2.sf(b[0], 5):.2g})")
open(os.path.join(HERE14, "wfi14_after2.out"), "w").write("\n".join(O) + "\n")
