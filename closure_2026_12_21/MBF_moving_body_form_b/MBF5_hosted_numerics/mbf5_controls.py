#!/usr/bin/env python3
"""MBF5 static controls (no time stepping):
  C1   g_ext = 0: the static solve gives the simple-mu law within 1 per cent (point mass, lo and xlo grids)
  C1z  the discrete S-EFE held state exerts no force on the charge, max |grad(Xi - phi)| / g < 1e-6, for the Sun's and
       Pal 4's x_e (point mass and Plummer)
  S    static EFE extra pull over Newton at every graded radius of every named system (which radii the frozen 10 per
       cent line grades), both footings
  K    mu_K = 0.1 per Mpc (scaled mu_K = 0.1 r_M / Mpc): static S-EFE pull changes by < 1e-6 at the graded radii
  I    S-ISO in the host field: does the hold equation have a solution (its flux is capped at a0)?
Writes mbf5_controls.json / .out; MBF5_MUTATE=1 (the force on the charge drops +grad Xi): C1z must fail; exit 1.
"""
import json
import math
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import mbf5_core as C  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
SYS = json.load(open(os.path.join(HERE, "mbf5_systems.json")))["systems"]
RES = {"lo": (0.08, 32), "xlo": (0.12, 24), "hi": (0.053, 48)}
out, checks, res = [], [], {}


def P(*a):
    s = " ".join(str(x) for x in a)
    print(s)
    out.append(s)


def check(name, ok, detail):
    checks.append(dict(name=name, ok=bool(ok), detail=detail))
    P(("PASS " if ok else "FAIL ") + name + ": " + detail)


def model_for(kind, a_pl, xe, rin, rout=2000.0, rs="xlo", muK=0.0):
    dl, nt = RES[rs]
    g = C.Grid(rin, rout, dl, nt)
    body = C.PointBody(1.0) if kind == "point" else C.PlummerBody(1.0, a_pl)
    return g, body, C.Model(g, body, muK=muK, g_ext=-xe)


def static_pull(g, body, m, held, radii):
    u_out = m.outer_value()
    gst = C.radial_g(g, held["psi"], u_out) - m.g_ext * g.ct * np.ones((g.nr, 1))
    s = C.sample(g, gst, radii)
    return {r: s[r]["avg"] / float(body.gN(r)) - 1 for r in radii}, s


# ---------------- C1
c1 = {}
for rs in ("lo", "xlo"):
    g, body, m = model_for("point", 1, 0.0, 0.3, rs=rs)
    h = m.static_held()
    radii = [0.5, 1.0, 3.0, 10.0, 30.0]
    _, s = static_pull(g, body, m, h, radii)
    err = {str(r): s[r]["avg"] / float(C.law_g(body.gN(r), 1.0)) - 1 for r in radii}
    c1[rs] = err
    P(f"C1 {rs}: law error at r/r_M = 0.5, 1, 3, 10, 30:", " ".join("%+.2e" % v for v in err.values()))
mx = max(abs(v) for d in c1.values() for v in d.values())
check("C1 static law at g_ext = 0 within 1 per cent", mx < 0.01, "max |error| %.2e" % mx)
res["C1"] = c1

# ---------------- C1z
c1z = {}
for lab, kind, a_pl, xe, rin in (("Sun canonical", "point", 1, SYS["Sun|canonical"]["xe_list"][0], 0.3),
                                 ("Sun alt", "point", 1, SYS["Sun|alt"]["xe_list"][0], 0.3),
                                 ("Pal4 canonical", "plummer", SYS["Pal4|canonical"]["a_scaled"],
                                  SYS["Pal4|canonical"]["xe"], 0.05 * SYS["Pal4|canonical"]["a_scaled"])):
    g, body, m = model_for(kind, a_pl, xe, rin)
    h = m.static_held()
    drho = h["m_held"].copy()
    Xi, phi, rn, it = m.fields(drho, h["M_in0"], h["psi"], h["psi"])
    Fz, FR = m.force(Xi, phi)
    gs = C.radial_g(g, h["psi"], m.outer_value())
    z = float(np.max(np.hypot(Fz, FR)) / np.max(np.abs(gs)))
    c1z[lab] = dict(zero_force=z, aq_res=h["aq_res"], min_density=float(h["m_held"].min()),
                    max_density=float(h["m_held"].max()), held_charge=float((h["m_held"] * g.V).sum()),
                    negative_share=float(-(np.minimum(h["m_held"], 0) * g.V).sum() / (np.abs(h["m_held"]) * g.V).sum()))
    P(f"C1z {lab}: max |grad(Xi - phi)|/g = {z:.1e}; held charge in box {c1z[lab]['held_charge']:.4f} M; "
      f"negative share of |charge| {c1z[lab]['negative_share']:.3f}")
mz = max(d["zero_force"] for d in c1z.values())
check("C1z the discrete S-EFE held state exerts no force on the charge (line 1e-6)", mz < 1e-6, "max %.1e" % mz)
res["C1z"] = c1z

# ---------------- S: static EFE extra over Newton at the graded radii, every system
stat = {}
for key, d in SYS.items():
    name, fo = key.split("|")
    if d["kind"] == "point":
        for k, xe in enumerate(d["xe_list"]):
            g, body, m = model_for("point", 1, xe, 0.15, rs="lo")
            h = m.static_held()
            rr = [r for r in d["rgr_scaled"] if r > 0.16]
            ex, _ = static_pull(g, body, m, h, rr)
            lab = f"{name}|{fo}|g{d['gext_list'][k]:.4g}"
            stat[lab] = {f"{r:.4f}": v for r, v in ex.items()}
            P(f"S {lab}: static EFE extra/Newton at r/r_M", {f"{r:.3f}": round(v, 4) for r, v in ex.items()},
              "| isolated law", {f"{r:.3f}": round(float(C.law_g(1 / r ** 2, 1.0)) * r ** 2 - 1, 4) for r in rr})
    else:
        g, body, m = model_for("plummer", d["a_scaled"], d["xe"], 0.05 * d["a_scaled"], rs="lo")
        h = m.static_held()
        ex, _ = static_pull(g, body, m, h, d["rgr_scaled"])
        lab = f"{name}|{fo}"
        stat[lab] = {f"{r:.4f}": v for r, v in ex.items()}
        P(f"S {lab}: static EFE extra/Newton at r_h (and 2 r_h)", {f"{r:.3f}": round(v, 4) for r, v in ex.items()},
          "| isolated law", {f"{r:.3f}": round(float(C.law_g(body.gN(r), 1.0) / body.gN(r)) - 1, 4)
                             for r in d["rgr_scaled"]})
res["static_extra"] = stat

# ---------------- K: mu_K = 0.1 per Mpc
kk = {}
for lab, kind, a_pl, xe, rin, rM_pc in (("Sun canonical", "point", 1, SYS["Sun|canonical"]["xe_list"][0], 0.3,
                                         SYS["Sun|canonical"]["r_M_pc"]),
                                        ("Draco canonical", "plummer", SYS["Draco|canonical"]["a_scaled"],
                                         SYS["Draco|canonical"]["xe"], 0.05 * SYS["Draco|canonical"]["a_scaled"],
                                         SYS["Draco|canonical"]["r_M_pc"])):
    rr = [1.0, 3.0, 8.0]
    vals = []
    for muK in (0.0, 0.1 * rM_pc * 1e-6):
        g, body, m = model_for(kind, a_pl, xe, rin, muK=muK)
        try:
            h = m.static_held()
            ex, _ = static_pull(g, body, m, h, rr)
            vals.append(ex)
        except RuntimeError as exc:
            vals.append(None)
            P(f"K {lab}: static solve at mu_K {muK:.2e} failed: {exc}")
    if all(v is not None for v in vals):
        dmax = max(abs(vals[0][r] - vals[1][r]) for r in rr)
        kk[lab] = dmax
        P(f"K {lab}: scaled mu_K = {0.1 * rM_pc * 1e-6:.2e}; max change of extra/Newton {dmax:.1e}")
check("K mu_K = 0.1 per Mpc converges and changes the static pull by < 1e-6", len(kk) == 2 and max(kk.values()) < 1e-6,
      str(kk))
res["muK01"] = kk

# ---------------- I: S-ISO in the field
iso = {}
for lab, kind, a_pl, xe, rin in (("Sun canonical", "point", 1, SYS["Sun|canonical"]["xe_list"][0], 0.3),
                                 ("Sun alt", "point", 1, SYS["Sun|alt"]["xe_list"][0], 0.3),
                                 ("Pal4 canonical", "plummer", SYS["Pal4|canonical"]["a_scaled"],
                                  SYS["Pal4|canonical"]["xe"], 0.05 * SYS["Pal4|canonical"]["a_scaled"])):
    g, body, m = model_for(kind, a_pl, xe, rin)
    hi = m.static_held(isolated=True)
    he = m.static_held()
    try:
        Xi, phi, rn, it = m.fields(hi["m_held"].copy(), hi["M_in0"], he["psi"], he["psi"])
        Fz, FR = m.force(Xi, phi)
        iso[lab] = dict(solvable=True, max_force_over_xe=float(np.max(np.hypot(Fz, FR)) / max(xe, 1e-30)),
                        iso_charge=float((hi["m_held"] * g.V).sum()), efe_charge=float((he["m_held"] * g.V).sum()))
    except RuntimeError as exc:
        iso[lab] = dict(solvable=False, error=str(exc))
    P(f"I {lab}: S-ISO in the field:", iso[lab])
res["S_ISO"] = iso

ok_all = all(c["ok"] for c in checks)
P("CONTROLS", sum(c["ok"] for c in checks), "/", len(checks), "PASS")
suf = "" if C.MUTATE_MODE == "0" else "_MUTATE"
json.dump(dict(checks=checks, results=res, mutate=C.MUTATE_MODE), open(os.path.join(HERE, f"mbf5_controls{suf}.json"), "w"),
          indent=1)
open(os.path.join(HERE, f"mbf5_controls{suf}.out"), "w").write("\n".join(out) + "\n")
sys.exit(0 if ok_all else 1)
