"""HOLD1 H4: the localised-source normalisation (FROZEN_CRITERIA.md section 3, H4).

(i) Known answers by Gauss's law with K = 4 pi G: point G M/r^2, line 2 G lam/r, plane 2 pi G Sigma, uniform sphere
    (4 pi/3) G rho r; the Green's function 1/(4 pi r) carries flux -1; the de Sitter static patch proper volume pi^2 R^3.
(ii) Vacuum constructions a0 = f G m / l^2, m = rho_DE V: kappa = f (V / l^3) (l / L_rho), L_rho = c/sqrt(G rho_DE).
    pi-weight of kappa^2 counted in powers of pi.
--mutate plants the sphere volume 4 pi l^3 (the /3 dropped): the sqrt(2 pi/3) known answer must fail.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
"""
import sympy as sp
from hold1_common import Checker, decoys_hit, reaches

ck = Checker("verify_h4_localised")
G, M, lam, Sig, rho, r, R, c, xx = sp.symbols("G M lambda Sigma rho r R c x", positive=True)
K = 4 * sp.pi * G

# (i) Gauss: g * (area) = K * (enclosed source)
point = sp.simplify(K * M / (4 * sp.pi * r ** 2))
line = sp.simplify(K * lam / (2 * sp.pi * r))  # per unit length through a cylinder of area 2 pi r L
plane = sp.simplify(K * Sig / 2)
sphere = sp.simplify(K * rho * (sp.Rational(4, 3) * sp.pi * r ** 3) / (4 * sp.pi * r ** 2))
ck.check("KA point source g = G M/r^2 (pi-free in G)", sp.simplify(point - G * M / r ** 2) == 0)
ck.check("KA line source g = 2 G lambda/r (pi-free in G)", sp.simplify(line - 2 * G * lam / r) == 0)
ck.check("KA plane g = 2 pi G Sigma = K Sigma/2 (pi-free in K)", sp.simplify(plane - 2 * sp.pi * G * Sig) == 0)
ck.check("KA uniform sphere g = (4 pi/3) G rho r = K rho r/3 (pi-free in K)", sp.simplify(sphere - K * rho * r / 3) == 0)
# Green's function: grad(1/(4 pi r)) flux through a sphere is -1, Laplacian zero off the origin
gr = sp.diff(1 / (4 * sp.pi * r), r)
ck.check("KA Green's function: flux of grad(1/(4 pi r)) = -1, Laplacian 0 for r > 0",
         sp.simplify(gr * 4 * sp.pi * r ** 2) == -1 and sp.simplify(sp.diff(r ** 2 * gr, r) / r ** 2) == 0)
ck.say("(i) The 4 pi of K cancels against the 1/(4 pi) of the Green's function only for sources localised in two or"
       " three transverse directions (point: G; line: 2G); for codimension 1 or 0 (plane, uniform volume) K survives.")
patch = sp.integrate(4 * sp.pi * xx ** 2 / sp.sqrt(1 - xx ** 2), (xx, 0, 1))
ck.check("KA de Sitter static patch proper volume = pi^2 R^3", sp.simplify(patch - sp.pi ** 2) == 0, f"{patch} R^3")

# (ii) vacuum constructions; lengths in units of L_rho = c / sqrt(G rho)
Lr = c / sp.sqrt(G * rho)
lengths = {"R_Lambda": c * sp.sqrt(3 / (8 * sp.pi * G * rho)), "1/sqrt(Lambda)": c / sp.sqrt(8 * sp.pi * G * rho),
           "L_rho": Lr}
sph = (4 * sp.pi if ck.mutate else sp.Rational(4, 3) * sp.pi)
vols = {"sphere": lambda l, n: sph * l ** 3, "static patch": lambda l, n: sp.pi ** 2 * l ** 3 if n == "R_Lambda" else None,
        "per steradian": lambda l, n: l ** 3 / 3}
rows = []
for ln, l in lengths.items():
    for vn, vf in vols.items():
        V = vf(l, ln)
        if V is None:
            continue
        for f in (1, 2):
            a0 = f * G * rho * V / l ** 2
            kap = sp.simplify(a0 / (c * sp.sqrt(G * rho)))
            k2 = sp.simplify(kap ** 2)
            w = sp.degree(sp.Poly(k2 * sp.pi ** 4, sp.pi)) - 4 if k2.has(sp.pi) else 0
            rows.append((ln, vn, f, kap, float(kap), w))
            ck.say(f"  l = {ln:15s} V = {vn:13s} f = {f}: kappa = {sp.simplify(kap)} = {float(kap):.4f};"
                   f" pi-weight of kappa^2 = {w}; decoys {decoys_hit(float(kap))}; 1/2? {reaches(float(kap), 0.5)}")
ck.check("KA Hubble-sphere vacuum mass at R_Lambda, f = 1: sqrt(2 pi/3) (a named decoy)",
         any(rw[0] == "R_Lambda" and rw[1] == "sphere" and rw[2] == 1 and reaches(rw[4], 1.4472, 1e-4) for rw in rows))
w0 = [rw for rw in rows if rw[5] == 0]
ck.check("weight 0 (rational kappa) only with the per-steradian volume AND the G-length L_rho (premise A's G reading)",
         all(rw[1] == "per steradian" and rw[0] == "L_rho" for rw in w0) and len(w0) == 2, str([(rw[0], rw[1], rw[2], rw[3]) for rw in w0]))
ck.check("no natural construction reaches 1/2", not any(reaches(rw[4], 0.5) for rw in rows))
ck.check("MENU: natural constructions reach named decoys (sqrt(2 pi/3), 2.894)",
         {"sqrt(2pi/3)", "2.894"} <= {d for rw in rows for d in decoys_hit(rw[4])})
ck.say("  1/2 inside the weight-0 class needs l = (3/2) L_rho (f = 1) or (3/4) L_rho (f = 2): no GR length is a rational"
       " multiple of L_rho (de Sitter lengths carry (8 pi/3)^(-1/2)).")
ck.finish()
