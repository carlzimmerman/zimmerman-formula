#!/usr/bin/env python3
"""MPD3 model side for departure D2: Phi(R0, z) - Phi(R0, 0) at z = 0.1 and 0.4 kpc for ODF1 on every one of MPD2's
way-S counts (grid f = 1, MPD2's program imported unchanged), and baryons alone. Model numbers only; no data read.

    python3 -I -B mpd3_models.py   -> mpd3_models.out, mpd3_models.json
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
"""
import os, sys, json, importlib.util
sys.dont_write_bytecode = True
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
M2 = os.path.join(os.path.dirname(HERE), "MPD2_potential_at_400_pc_across_censuses", "mpd2.py")
sys.argv = [sys.argv[0], "none"]
s = importlib.util.spec_from_file_location("mpd2_ro", M2); P = importlib.util.module_from_spec(s); sys.modules["mpd2_ro"] = P
s.loader.exec_module(P)
S = P.S
LOG = []


def say(*a):
    t = " ".join(str(x) for x in a); print(t, flush=True); LOG.append(t)


def phis(F):
    zs = np.linspace(0.0, 0.4, 801); gz = -np.asarray(F(np.full_like(zs, P.R0), zs)[1])
    c = np.concatenate([[0.0], np.cumsum(0.5 * (gz[1:] + gz[:-1]) * np.diff(zs))])
    return float(np.interp(0.1, zs, c)), float(c[-1])


def solve(rho, foot):
    gr = P.grid(1); M = gr.cell_mass(rho); a0 = None if foot is None else S.A0[foot]
    return phis(S.Field(gr, S.solve(gr, M, a0)["P"]))


models = {}
for tag in P.RHO:
    models[(tag, "C-own", "-")] = P.RHO[tag]
    for c in P.CENS:
        for way in ("glob", "loc"):
            models[(tag, c, way)] = P.rescaled(tag, c, way)[0]
out = {}
say("Phi(0.1), Phi(0.4), segment Phi(0.4) - Phi(0.1), km^2/s^2, grid f = 1")
for foot in (None, "canonical", "alt"):
    name = foot or "baryons alone"; out[name] = {}
    for key, rho in models.items():
        p1, p4 = solve(rho, foot); out[name]["|".join(key)] = dict(phi01=p1, phi04=p4, seg=p4 - p1)
        say(f"   {name:13s} {P.LABEL[key[0]]:12s} {key[1]:8s} {key[2]:4s} Phi(0.1) {p1:6.1f}  Phi(0.4) {p4:6.1f}  segment {p4 - p1:6.1f}")
    if foot:
        m = min(out[name].items(), key=lambda kv: kv[1]["seg"])
        say(f"   {name}: smallest segment {m[1]['seg']:.1f} ({m[0]}); smallest Phi(0.4) {min(v['phi04'] for v in out[name].values()):.1f}")
json.dump(out, open(os.path.join(HERE, "mpd3_models.json"), "w"), indent=1)
open(os.path.join(HERE, "mpd3_models.out"), "w").write("\n".join(LOG) + "\n")
