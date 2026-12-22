#!/usr/bin/env python3
"""CLD06 second route for the DES-calibrated rows: the mean shear signal at one count rate and redshift by a direct sum (nothing shared with cld06_lib's grid but the input numbers), and the row's level from that one cell.
    python3 -I cld06_cells.py -> cells.json (25 s; needs post.json, rel.json, cache/)     kappa = 1/2, 5.41 and L* FITTED; adopts nothing."""
import glob, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); from cld06_lib import *
def cell(p, cr, z, ecr):
    """mean DES shear signal at one count rate and redshift by a direct sum over 120 masses; nothing shared with cld06_lib's grid but the input numbers"""
    c = cosmology.setCosmology("cld06rel2", dict(flat=True, H0=68.06, Om0=.331, Ob0=.0486, sigma8=.81, ns=.9707)); lm = np.linspace(math.log(6e12), math.log(5e15), 120); x = math.log((1 + z) / 1.35); mu = math.log(.1 * p["A"]) + (p["B"] + p["F"] * x) * (lm - math.log(2e14)) - 2 * math.log(c.luminosityDistance(z) / c.luminosityDistance(.35)) + 2 * math.log(c.Ez(z) / c.Ez(.35)) + p["G"] * x
    c = cosmology.setCosmology("cld06main2", dict(flat=True, H0=70., Om0=.3, Ob0=.048, sigma8=.81, ns=.96)); M = np.exp(lm) * .6806 / .7; w = mass_function.massFunction(M * .7, z, mdef="500c", model="tinker08", q_in="M", q_out="dndlnM") * np.exp(-(math.log(cr) - mu) ** 2 / (2 * (p["S"] ** 2 + ecr ** 2))); b = np.interp(z, ZB, BWL["DES"][0]) + .03 * (lm - math.log(2e14)); Mw = M * np.exp(b); rr = np.logspace(math.log10(.714), math.log10(3.05), 40)
    return float((w * [np.mean(profile_nfw.NFWProfile(M=m * .7, c=concentration.concentration(m * .7, "500c", z, model="diemer15"), z=z, mdef="500c").deltaSigma(rr * 700.)) * .7e-6 for m in Mw]).sum() / w.sum())
E = Engine(); pD = central(json.load(open(os.path.join(HERE, "post.json")))["DES"]); REL = json.load(open(os.path.join(HERE, "rel.json"))); Q = {}; [Q.update(json.load(open(f))) for f in glob.glob(os.path.join(HERE, "cache", "des_*.json"))]; ids = REL["ids"]; W, S = np.array(REL["W"]), np.array(REL["S"]["DES"]); col = lambda k: np.array([Q[a][k] for a in ids]); F = col("R2M1|canonical|0.672"); isl = np.array([Q[a]["row"] == "light" for a in ids]); OUT = {}
for n, k in (("light", isl), ("heavy", ~isl)):
    cr, z, ec = (float(np.median(col(q)[k])) for q in ("cr", "z", "ecr")); g = math.exp(E.moments(pD, np.array([cr]), np.array([z]), np.array([ec]), "DES")[1][0]); d = cell(pD, cr, z, ec); A = np.c_[np.ones(k.sum()), np.log(col("cr")[k] / cr), col("z")[k] - z]; f = np.linalg.lstsq(A, np.log10(F[k]), rcond=None)[0]; r = np.log10(F[k]) - A @ f; sc = np.linalg.lstsq(A, np.log10(S[k]), rcond=None)[0][0]
    OUT[n] = dict(cr=cr, z=z, direct_over_grid=math.log10(d / g), one_cell=math.log10(d) - f[0], curvature=sc - math.log10(g), scatter=float(r.std())); print(n, {a: round(b, 4) for a, b in OUT[n].items()})
json.dump(OUT, open(os.path.join(HERE, "cells.json"), "w"), indent=1)
