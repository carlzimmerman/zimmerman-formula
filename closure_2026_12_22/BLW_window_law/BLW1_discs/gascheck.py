#!/usr/bin/env python3
"""BLW1: does a runaway gas fit sit in the mass models? (raised by the coordinator before the result was written: QX8's ring fit for UGC02953.)
This lane's gas masses against 1.33 M_HI for all 175; points where T was set to 0 because a pull was not inward; QX8's stored AQUAL T for UGC02953 against a refit on this lane's bounded gas; scores with it repaired and left out."""
import sparc_solve as S
from blwlib import *
import spd1 as SP
from scipy.sparse.linalg import splu
Q8 = S.Q8; A = Q8.A; OUT = []
def P(s=""): print(s, flush=True); OUT.append(str(s))
GAL = Q8.load_sparc(); n = len(GAL); Z = np.load(os.path.join(HERE, "sparc_T.npz")); off = np.concatenate([[0], np.cumsum(Z["count"])]); iu = [k for k, q in enumerate(GAL) if q["name"] == "UGC02953"][0]; Mg = []; MOD = None
for i, q in enumerate(GAL):
    m = S.model(q); Mg.append(m[2][0].M if m[2][0] is not None else 0.)
    if i == iu: MOD = m
Mg = np.array(Mg); HI = np.array([1.33e9 * q["meta"]["MHI"] for q in GAL]); r = Mg / HI; P(f"this lane, gas mass over 1.33 M_HI, 175 galaxies: median {np.median(r):.3f}, 5 and 95 per cent {np.percentile(r, 5):.3f} {np.percentile(r, 95):.3f}, least {r.min():.3f} ({GAL[r.argmin()]['name']}), most {r.max():.3f} ({GAL[r.argmax()]['name']}); above 2: {[GAL[k]['name'] for k in np.flatnonzero(r > 2)]}")
P(f"UGC02953: this lane {Mg[iu]:.3e}, 1.33 M_HI {HI[iu]:.3e} Msun; its share of all weights in the pooled rms {GAL[iu]['W'].sum() / sum(q['W'].sum() for q in GAL):.3f}")
i6 = int(np.argmin(np.abs(Q8.UPS - .6))); Wt = sum((q["W"] * q["OK"][:, i6]).sum() for q in GAL)
for s in W.SHAPES:
    L = [(GAL[i]["name"], int(k.sum()), float((GAL[i]["W"] * k).sum() / Wt)) for i in range(n) for k in [(Z[f"{s}_T"][0, 0, 2, off[i]:off[i + 1]] == 0) & GAL[i]["OK"][:, i6]] if k.any()]; P(f"  {s}: graded radii with T set to 0 at U 0.6 (algebraic law used there): {L or 'none'} (galaxy, radii, share of the weight)")
q = GAL[iu]; g = Q8.grid_for(q, Q8.GRID); dep = Q8.Dep(g); c0 = Q8.components(q, g, dep); P(f"QX8's own fit for UGC02953: gas {2 * c0['Mg'].sum():.3e} Msun = {2 * c0['Mg'].sum() / HI[iu]:.3g} times 1.33 M_HI")
gas = MOD[2][0]; c1 = dict(c0, v2=dict(c0["v2"])); c1["Mg"] = dep(lambda R, z: np.where(R < gas.rmax, gas.dens(R), 0.) * vert(gas.h, 1, z)); lu = splu(A.assemble(g, np.zeros((g.nr, g.nt)), 1., True).tocsc()); c1["v2"]["gas"] = Q8.vc2(g, lu.solve(4 * np.pi * A.G * c1["Mg"].ravel()).reshape(g.nr, g.nt), q["R"])
k = np.abs(q["Vgas"]) > 20; P(f"  refit on this lane's gas: {2 * c1['Mg'].sum() / HI[iu]:.3f} times 1.33 M_HI; V_gas^2 on QX8's grid over SPARC's where |V_gas| > 20 km/s: {np.median(c1['v2']['gas'][k] / (np.sign(q['Vgas']) * q['Vgas'] ** 2)[k]):.3f}"); FIX = {}
for f, a0 in FOOT.items():
    T1, res, it, bad = Q8.exact_T(q, g, c1, A.a0_kpc(a0), Q8.NODES); FIX[f] = T1; T0 = np.load(os.path.join(Q8.PARTS, f, f"{iu:03d}.npz"))["T"]; P(f"  [{f}] AQUAL T at U 0.6: stored median {np.median(T0[2]):+.4f}, range {T0[2].min():+.3f} to {T0[2].max():+.3f}, zeros {int((T0 == 0).sum())} of {T0.size}; refitted median {np.median(T1[2]):+.4f}, range {T1[2].min():+.3f} to {T1[2].max():+.3f}, zeros {int((T1 == 0).sum())}; residual {max(res):.0e}")
np.savez(os.path.join(HERE, "ugc02953_aqual.npz"), **FIX)
gr = lambda T, a0, idx: SP.grade_set(GAL, T, a0, idx, False, np.random.default_rng(SP.SEED)); fm = lambda r: f"rms {r['S_ex']['rms']:.4f} U {r['S_ex']['U_median']:.2f} tilt {r['t_ex']:+.3f}"; al = list(range(n)); wo = [i for i in al if i != iu]
for j, (f, a0) in enumerate(FOOT.items()):
    T = [np.load(os.path.join(Q8.PARTS, f, f"{i:03d}.npz"))["T"] for i in al]; TF = list(T); TF[iu] = FIX[f]; P(f"[{f}] AQUAL as stored {fm(gr(T, a0, al))} | UGC02953 repaired {fm(gr(TF, a0, al))} | left out {fm(gr(T, a0, wo))}")
    for s in W.SHAPES: T = [Z[f"{s}_T"][0, j][:, off[i]:off[i + 1]] for i in al]; P(f"[{f}] P-{s} as run {fm(gr(T, a0, al))} | UGC02953 left out {fm(gr(T, a0, wo))}")
open(os.path.join(HERE, "gascheck.out"), "w").write("\n".join(OUT) + "\n")
