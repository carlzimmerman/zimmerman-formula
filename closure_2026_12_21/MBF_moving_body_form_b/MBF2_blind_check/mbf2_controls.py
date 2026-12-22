#!/usr/bin/env python3
"""MBF2 controls, read from the run outputs; writes mbf2_controls.out.
C1: the discrete static solution against the law g^2 = g_N (g + a0) (mu_K = 0), and the w = 0 runs holding f = 1 for 10 Gyr.
C1b: mu_K = 0.1 per Mpc static solution against the mu_K = 0 law.
Resolution and domain: the 1e10 canonical 230 km/s boosted_held tests (Nr 80/160, Nt 24/48, dt/3, R_out 1.5/3/6 Mpc).
Mutation: the planted coupling (-grad phi + 0.5 grad Xi) must move f at w = 0."""
import json, glob, os

here = os.path.dirname(os.path.abspath(__file__))
out = []
p = out.append


def load(fn):
    return json.load(open(os.path.join(here, fn)))


p("C1. static held solution vs the law (|g_static/g_law - 1|), and f after 10 Gyr at w = 0")
for fn in sorted(glob.glob(os.path.join(here, "runs_A", "*_w0_boosted_held.json"))):
    d = json.load(open(fn))
    h0, h1 = d["hist"][0], d["hist"][-1]
    dev = max(abs(v["static_vs_law"]) for v in h0["f"].values() if v)
    fmax = max(abs(v[q] - 1) for v in h1["f"].values() if v for q in ("up", "down", "across", "avg"))
    p(f"  {os.path.basename(fn)[:-5]:45s} max|g_static/g_law-1| = {dev:.4f} ; t = {h1['t_gyr']:.1f} Gyr max|f-1| = {fmax:.2e}")

p("\nResolution / domain / background tests (1e10 canonical, mu_K 0, 230 km/s, boosted_held; old tolerance 1e-10):")
for tag in ("t230", "t230_Nr160", "t230_Nt48", "t230_dt", "t230_R1500", "t230_R6000", "t230_rho01", "t600", "t46"):
    fn = os.path.join(here, "runs_test", tag + ".json")
    if not os.path.exists(fn):
        p(f"  {tag}: no json (stopped by hand)")
        continue
    d = json.load(open(fn))
    hs = [h for h in d["hist"] if h["t_gyr"] <= 5.0 + 1e-6]
    h5 = hs[-1]
    v = h5["f"]["100.0"]
    p(f"  {tag:12s} last t = {d['hist'][-1]['t_gyr']:.3f} Gyr, stopped: {d['fail'] or 'no'}; at t = {h5['t_gyr']:.1f}: "
      f"f(100 kpc) up/down/avg = {v['up']:.3f}/{v['down']:.3f}/{v['avg']:.3f}")

p("\nMutation (dust force -grad phi + 0.5 grad Xi), 1e10 canonical, w = 0 and 230 km/s:")
for fn in sorted(glob.glob(os.path.join(here, "runs_mutate", "*_MUTATE.json"))):
    d = json.load(open(fn))
    h = [x for x in d["hist"] if x["t_gyr"] <= 3.0 + 1e-6][-1]
    s = " ".join(f"{float(k):g}:{v['avg']:.3f}" for k, v in h["f"].items() if v)
    p(f"  {os.path.basename(fn)[:-5]}: t = {h['t_gyr']:.1f} Gyr f_avg {s}  -> {'BITES' if any(abs(v['avg'] - 1) > 0.1 for v in h['f'].values() if v) else 'DOES NOT BITE'}")

txt = "\n".join(out)
open(os.path.join(here, "mbf2_controls.out"), "w").write(txt + "\n")
print(txt)
