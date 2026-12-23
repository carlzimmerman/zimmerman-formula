"""CKP1 BEAT: how unlike are the two halos of WGH1's simulated pairs, how many turns of difference do they get, and what is the law at the k one turn needs? python3 -B beat_twins.py"""
import os, sys, math, numpy as np; sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.dirname(os.path.dirname(os.path.dirname(HERE))); T = np.load(REPO + "/_external_data/ktp1/sc/truepairs.npz"); G = 4.30091727e-6; C = 299792.458; L = []
def P(s): print(s); L.append(s)
c = 9.; dep = lambda M, R: G * M / R * c / (math.log(1 + c) - c / (1 + c)); e1, e2 = dep(T["M1"], T["Rv1"]), dep(T["M2"], T["Rv2"]); r = np.sqrt((T["r"]**2).sum(1)); k = (r > 50) & (r < 1000); de = np.abs(e1 - e2)[k] / C**2; cT = C * 10 / 977.8 * 1e3 * 1e0
cT = C * 10 * 1.0227            # 10 Gyr of light travel, kpc (1 km/s = 1.0227 kpc per Gyr)
P(f"{k.sum()} simulated pairs, 50 to 1000 kpc. Central depth over c^2 (deepest point, the kindest choice): median {np.median(e1[k]/C**2):.1e}; difference: 10, 50, 90 per cent below " + " ".join(f"{x:.1e}" for x in np.quantile(de, [.1, .5, .9])))
for f, km in (("canonical", 3.58), ("alt", 3.44)):
    N = km / 1e3 * de * cT / (2 * math.pi); P(f"{f}: turns in 10 Gyr at the largest calm k {km}: median {np.median(N):.1e}, 90 per cent below {np.quantile(N,.9):.1e}, largest {N.max():.1e}; share of pairs with one turn or more {(N >= 1).mean():.3f}")
for w in (10, 50, 90): q = np.quantile(de, 1 - w / 100); P(f"  for {w} per cent of the pairs to get one turn in 10 Gyr k must be {2*math.pi/(q*cT)*1e3:.0f} per Mpc (wave {q*cT:.2f} kpc long)")
q = 2 * math.pi / (np.median(de) * cT)       # per kpc
P(f"At the median pair's k the push inside a halo that is smooth over 10 kpc is about 1/(k x 10 kpc)^2 = {1/(q*10)**2:.1e} of what holds it")
s = np.sort(de)[::-1]; Nm = 3.; P("Twins, if a rate were large enough for the median pair to turn three times: share of pairs below one turn " + f"{(de/np.median(de)*Nm < 1).mean():.2f}")
rm = np.abs(np.log10(T['M1'] / T['M2']))[k]; P("  their halo masses differ by less than " + f"{np.quantile(rm[de/np.median(de)*Nm < 1], .9):.2f} dex (90 per cent of them)")
P("Termination line: CKP1 BEAT; information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."); open(HERE + "/beat_twins.out", "w").write("\n".join(L) + "\n")
