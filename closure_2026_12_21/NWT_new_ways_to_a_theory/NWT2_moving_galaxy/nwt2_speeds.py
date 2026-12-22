#!/usr/bin/env python3
"""NWT2 step 1: which speed counts. Linear theory, form B's own cold share. kappa = 1/2, 5.41 FITTED. No boost is computed here."""
import json, math
import numpy as np, camb
from scipy.stats import maxwell
from scipy.integrate import solve_ivp
OUT = []
def P(s=""): print(s); OUT.append(s)
H0, OB, X = 67.4, 0.0224, 5.41
h = H0 / 100; OC = X * OB; OM = (OB + OC) / h**2
p = camb.set_params(H0=H0, ombh2=OB, omch2=OC, mnu=0.0, ns=0.965, As=2.1e-9, omk=0)
p.set_matter_power(redshifts=[0.0], kmax=60.0); p.NonLinear = camb.model.NonLinear_none
r = camb.get_results(p)
s8 = float(r.get_sigma8_0()); f = float(r.get_fsigma8()[0] / s8)
kh, _, pk = r.get_matter_power_spectrum(minkh=1e-5, maxkh=80, npoints=3000)
k = kh * h; pk = pk[0] / h**3                                    # 1/Mpc, Mpc^3
rhom = OM * 2.77536627e11 * h**2                                 # Msun/Mpc^3
W = lambda x: np.where(x < 1e-2, 1 - x**2/10, 3*(np.sin(x) - x*np.cos(x)) / np.maximum(x, 1e-30)**3)
j0 = lambda x: np.sinc(x / math.pi)
def s3(win): return f * H0 * math.sqrt(np.trapz(pk * win**2, k) / (2 * math.pi**2))      # 3D rms, km/s
def q(s, pc): return float(maxwell.ppf(pc, scale=s / math.sqrt(3)))
# mean overdensity inside today's turnaround radius (spherical collapse, flat LCDM, bisection on the launch overdensity)
def ta_over():
    ai = 1e-2; OL = 1 - OM; H = lambda a: math.sqrt(OM / a**3 + OL)
    t0 = 2 / (3 * math.sqrt(OL)) * math.asinh(math.sqrt(OL / OM)); ti = 2 / (3 * math.sqrt(OL)) * math.asinh(math.sqrt(OL / OM) * ai**1.5)
    def run(d):
        s = solve_ivp(lambda t, y: [y[1], -0.5 * OM * (1 + d) / y[0]**2 + OL * y[0]], (ti, t0), [ai, ai * H(ai) * (1 - d / 3)], rtol=1e-9, atol=1e-12)
        return s.y[1, -1], s.y[0, -1]
    lo, hi = 0.003, 0.03
    for _ in range(50):
        m = 0.5 * (lo + hi)
        try: v = run(m)[0]
        except Exception: v = -1
        if v > 0: lo = m
        else: hi = m
    x = run(lo)[1]; return (1 + lo) / x**3
D = ta_over()
P(f"NWT2 speeds. OM {OM:.4f}, sigma8 {s8:.4f}, f {f:.4f}; mean density inside today's turnaround radius {D:.2f} x the cosmic mean")
P("3D Maxwellian speeds, km/s: rms / median / 84th percentile")
res = dict(OM=OM, sigma8=s8, f=f, Delta_ta=D, rows={})
for lm in (9.5, 10.75, 11.3):
    M = (1 + X) * 10**lm; RL = (3 * M / (4 * math.pi * rhom))**(1/3); rta = RL / D**(1/3)
    row = dict(M=M, RL_Mpc=RL, rta_Mpc=rta)
    P(f"log M_b {lm}: patch {M:.3g} Msun, R_L {RL:.3f} Mpc, r_ta {rta:.3f} Mpc")
    wins = {"S-CMB": W(k*RL)}
    for n in (1, 2, 3): wins[f"S-LOC n={n}"] = W(k*RL) - j0(k*n*RL)
    for n in (1, 2, 3): wins[f"  Eulerian shell n={n} r_ta"] = W(k*RL) - j0(k*n*rta)
    for nm, w in wins.items():
        s = s3(w); row[nm.strip()] = [s, q(s, .5), q(s, .84)]
        P(f"  {nm:28s} {s:7.1f} {q(s,.5):7.1f} {q(s,.84):7.1f}")
    qs = np.array([.25, .5, .75, 1, 1.25, 1.5, 2, 2.5, 3, 4, 6]); row["profile_q_over_RL"] = qs.tolist()
    row["profile"] = [s3(W(k*RL) - j0(k*x*RL)) for x in qs]
    P("  drift profile over q/R_L (rms): " + ", ".join(f"{a:g}: {b:.0f}" for a, b in zip(qs, row["profile"])))
    res["rows"][str(lm)] = row
sat = {s: [q(math.sqrt(3) * s, .5), q(math.sqrt(3) * s, .84)] for s in (100, 200, 300)}
G = 4.30091e-6; res["S-SAT"] = sat; res["S-INF"] = {}
P("S-SAT, sigma_V 100/200/300: median, p84 = " + "; ".join(f"{a[0]:.0f}, {a[1]:.0f}" for a in sat.values()))
for nm, a0 in (("canonical", 9.3603e-11), ("alt", 1.1312e-10)):
    A = a0 * 3.0857e19 / 1e6
    v = [(G * 10**m * A)**.25 for m in (11, 12)]; res["S-INF"][nm] = v
    P(f"S-INF {nm}: host law speed {v[0]:.0f} / {v[1]:.0f} (log M_b 11 / 12); infall {1.414*v[0]:.0f} to {2*v[1]:.0f}")
P("The speeds are footing-free except S-INF. These are linear velocities; tides and near neighbours add a non-linear tail not counted.")
json.dump(res, open("nwt2_speeds.json", "w"), indent=1); open("nwt2_speeds.out", "w").write("\n".join(OUT) + "\n")
