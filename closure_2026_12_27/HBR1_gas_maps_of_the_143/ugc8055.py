"""UGC 8055 (AGC 8055): the law against its public gas model, by tilt. After the fact, one galaxy, no word. Inputs: WALLABY pilot 2 kinematic model (CASDA AS102.wallaby_pdr2_kinematic_models_v01, J125604+034843); gas tilt of FIGGS (Begum et al. 2008, arXiv 0802.3982); our own masses, radius and stars' axis ratio."""
import os, sys, math, numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "../../closure_2026_12_24/HBM4_second_program"))
import load as ld
g = ld.load()["C"]; i = list(g["id"]).index("AGC8055"); D, R, q = g["D"][i], g["R"][i], g["q"][i]; as_ = R / D / 1e3 * 206264.8
r = [7.5, 22.56, 37.61, 52.67, 67.72, 82.78, 97.84]; v = [29.6, 42.8, 53.0, 60.5, 64.4, 64.2, 60.4]; V = np.interp(as_, r, v); P = V * math.sin(math.radians(39.0))
print(f"distance {D} Mpc, R = 3 half-light radii = {R:.2f} kpc = {as_:.1f} arcsec; model speed there {V:.1f} km/s at tilt 39.0 +- 5.6, that is {P:.1f} km/s along the line of sight")
law = {f: float(ld.vlaw(g, a)[i]) for f, a in ld.A0.items()}; print("the law on ordinary matter as a point mass, as in HBM1 to HBM5:", {f: round(x, 1) for f, x in law.items()})
st = lambda q0: math.degrees(math.acos(math.sqrt((q * q - q0 * q0) / (1 - q0 * q0))))
for n, t in (("WALLABY gas model, 39 deg", 39.), ("  lower end, 33.4", 33.4), ("  upper end, 44.6", 44.6), ("FIGGS gas shape, 45 deg", 45.), (f"stars, thickness 0.2: {st(.2):.0f} deg", st(.2)), (f"stars, thickness 0.4: {st(.4):.0f} deg", st(.4))):
    u = P / math.sin(math.radians(t));
    print(f"  {n:36s} speed {u:5.1f}  D = log10(pull / law's pull): " + ", ".join(f"{f} {2 * math.log10(u / x):+.3f}" for f, x in law.items()))
print("tilt that puts it on the law:", {f: round(math.degrees(math.asin(P / x)), 1) for f, x in law.items()}, "; no pressure support added (it would raise the speed)")
