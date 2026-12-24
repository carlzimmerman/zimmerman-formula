"""OWH4 (FROZEN_CRITERIA.md): could an energy between unlike marks do what OWH2's rule does by hand? Bodies, round Milky Way and orbits of SDR1, read only.
  python3 -B owh4.py -> owh4.out      Units kpc, km/s, Msun. Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled."""
import os, sys, json, math
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, "..", "SDR1_satellites_under_the_drag"))
import numpy as np, sdr1_orbits as o, sdr1_body as b
L = []; TZ = o.TZ
def P(s): print(s); L.append(s)
def depth(H):
    """potential of the Milky Way's push, (km/s)^2: at rest the push balances the whole pull, out to the edge"""
    g = np.where(H.r < H.edge, H.g, 0); c = np.concatenate([[0], np.cumsum(.5 * (g[1:] + g[:-1]) * np.diff(H.r))]); return c[-1] - c
def sat(z, f, at=1.):
    r, Mc, g, re, *_ = b.body(z["Ms"], z["Rh"], o.A0[f], 3.); rh = 1.3048 * z["Rh"] * at; rho = np.gradient(Mc, r) / (4 * np.pi * r * r)
    return dict(rho=float(np.interp(rh, r, rho)), g=float(np.interp(rh, r, g)), r=rh, edge=re)
def one(z, f, H, y, line=2., at=1., mid=False):
    W = o.follow(z["X"], z["V"], H, 0.); d = np.linalg.norm(W[:, 1:4], axis=1); v = np.linalg.norm(W[:, 4:7], axis=1); i = int(np.argmin(d))
    if mid: i = int(np.argmin(np.abs(d - np.median(d))))
    s = sat(z, f, at); u = (H.r >= 1) & (H.r < H.edge * .999); R, q = H.r[u], H.rho[u]; star = float(R[0]) if s["rho"] >= q[0] else float(np.interp(-math.log(s["rho"]), -np.log(q), R))
    c = float(np.interp(star, H.r, y)); rh = float(np.interp(d[i], H.r, H.rho)); hold = line * s["rho"] * s["g"] * s["r"]; n = d < H.edge
    return dict(name=z["name"], d=float(d[i]), v=float(v[i]), star=star, climb=c / (.5 * v[i] ** 2), wind=rh * v[i] ** 2 / hold, slow=float(v[n].min()) if n.any() else None, rho_s=s["rho"], rho_h=rh, lost=bool(c >= .5 * v[i] ** 2 and rh * v[i] ** 2 > hold), s=s)
def word(q): n = sum(x["lost"] for x in q); return "DENSITY ALONE CANNOT DO IT" if n >= 5 and n >= len(q) / 4 else "STRAINED" if n >= 2 else "ROOM IS LEFT"
P("OWH4: could an energy that depends on the densities of two marks do what OWH2's rule does by hand? Information only; adopts nothing; moves no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled")
Z = o.satellites(); names = [z["name"] for z in Z]; J = {}
for f in ("canonical", "alt"):
    H = o.Host(f); y = depth(H); ok = True
    # known answer 1: the depth on another grid, from the law's formula
    for r0 in (2., 20., 80.):
        r = np.linspace(r0, H.edge, 200001); gn = o.G * H.Mb / (r + 3) ** 2; h = TZ(.5 * (gn + np.sqrt(gn ** 2 + 4 * H.a0 * gn)), r); a = float(np.interp(r0, H.r, y)); ok &= abs(a / h - 1) < .01; P("%-9s known: depth of the push at %.0f kpc %.4e, by hand %.4e (km/s)^2" % (f, r0, a, h))
    Q = [one(z, f, H, y) for z in Z]
    # known answer 2: one satellite in SI
    q = Q[0]; K, S = 3.0856776e19, 1.98841e30; w = q["rho_h"] * S / K ** 3 * (q["v"] * 1e3) ** 2; hold = 2 * q["s"]["rho"] * S / K ** 3 * (q["s"]["g"] * 1e6 / K) * q["s"]["r"] * K; ok &= abs(w / hold / q["wind"] - 1) < .01
    P("%-9s known: %s in SI, wind %.3e Pa, hold %.3e Pa, ratio %.4f against %.4f   %s" % (f, q["name"], w, hold, w / hold, q["wind"], "PASS" if ok else "FAIL"))
    P("%-9s edge of the Milky Way's calm halo %.0f kpc. climb: least cost of a foreign bit in the satellite over v^2/2; wind: pressure over the satellite's hold" % (f, H.edge))
    for q in sorted(Q, key=lambda q: -q["wind"]): P("   %-18s nearest %6.1f kpc at %4.0f km/s, as dense as the Milky Way at %5.1f kpc, climb %6.2f, wind %7.2f  %s   slowest %s km/s" % (q["name"], q["d"], q["v"], q["star"], q["climb"], q["wind"], "LOST" if q["lost"] else "    ", "%4.0f" % q["slow"] if q["slow"] else "outside"))
    W = word(Q); T = []
    for n, k in (("line 1", dict(line=1.)), ("line 4", dict(line=4.)), ("twice the half-light radius", dict(at=2.)), ("middle of the orbit", dict(mid=True))):
        x = [one(z, f, H, y, **k) for z in Z]; P("%-9s row, %s: %d of %d lost, %s" % (f, n, sum(a["lost"] for a in x), len(x), word(x))); T += [n] if word(x) != W else []
    # printed: OWH1's sabotage
    p = os.path.join(HERE, "..", "..", "_external_data", "oby1"); g = [x for x in os.listdir(p) if x == "again_%s_sabotage.jsonl" % f] if os.path.isdir(p) else []
    if g:
        R = {}
        for l in open(os.path.join(p, g[0])): a = json.loads(l); R[a["name"]] = a["broken"]
        P("%-9s against the runs in which all of the Milky Way's charge touches: both lost %d, only here %s, only there %s, neither %d" % (f, sum(q["lost"] and R.get(q["name"], False) for q in Q), [q["name"] for q in Q if q["lost"] and not R.get(q["name"], False)], [q["name"] for q in Q if not q["lost"] and R.get(q["name"], False)], sum(not q["lost"] and not R.get(q["name"], False) for q in Q)))
    s = [q["slow"] for q in Q if q["slow"]]; P("%-9s the way round: slowest satellite inside the edge %.0f km/s (%s), middle of the 26 %.0f" % (f, min(s), min((q for q in Q if q["slow"]), key=lambda q: q["slow"])["name"], np.median(s)))
    P("%-9s and that shuts too: a bit that slows past that speed has at most %.0f (km/s)^2 of motion left to pay with; the price is %.0f at 2 kpc, %.0f at 20 kpc" % (f, .5 * min(s) ** 2, np.interp(2, H.r, y), np.interp(20, H.r, y)))
    P("WORD %s: %s%s, %d of %d; climb over 1 in %d, wind over 1 in %d" % (f, W if ok else "NO WORD, a known answer fails", ", FRAGILE (%s)" % ", ".join(T) if T else "", sum(q["lost"] for q in Q), len(Q), sum(q["climb"] >= 1 for q in Q), sum(q["wind"] > 1 for q in Q)))
open(os.path.join(HERE, "owh4.out"), "w").write("\n".join(L) + "\n")
