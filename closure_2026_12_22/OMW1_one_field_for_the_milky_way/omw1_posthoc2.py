#!/usr/bin/env python3
"""OMW1, second set of looks taken AFTER the frozen fit, prompted by the independent repeat: python3 -B omw1_posthoc2.py. Writes omw1_posthoc2.json / .out.
P5 the discs' own pull worked out directly (what OMW1 took out of the sealed curves holds RM-v's extra; the rival and the free curve had inherited it). P6 rings whose streaming is shared with their neighbours.
P7 a longer stellar disc in place of a ring. Information only. Adopts nothing; kappa = 1/2 FITTED; not theory closed."""
import json, math, sys, os; sys.dont_write_bytecode = True
import numpy as np
import omw1 as O
sys.path.insert(0, os.path.join(O.LANES, "RNG1_is_there_a_ring")); import rng1 as X
from scipy.stats import chi2 as CHI2
from scipy.optimize import brentq, minimize
FT = ("canonical", "alt"); say, OUT = O.Out(), {}; O.sag_load(); q = json.load(open(os.path.join(O.HERE, "omw1_fit.json"))); EPS, TAU = q["errors"]["eps"], q["errors"]["tau"]; O.set_eps(EPS)
def words(ft, tau=TAU, rival=None): g = O.grade(ft, tau, rival=rival); return g, f"{g['word']}: chi^2 {g['chi2']:.1f} (p {g['p']:.2g}), level {100 * (math.exp(g['A']) - 1):+.1f} per cent ({g['zA']:+.1f} errors), shape b {g['b']:+.3f} ({g['zb']:+.1f})"
keep = {k: 1 for k in ()}
# ---- P5
RT = O._R; st = X._c["thin"].v2(RT) + X._c["thick"].v2(RT) + O.G * X.MB * RT / (RT + X.AB) ** 2; gs = X._c["HI"].v2(RT) + X._c["H2"].v2(RT); s0, g0 = O._star.copy(), O._gas.copy()
say("OMW1 after the fit, second set (post hoc; no word rests on this)\nP5: the discs' own pull worked out directly. Speed of the census discs and bulge alone at 8, 12, 20 kpc: direct " + str(np.sqrt(np.interp([8, 12, 20], RT, st + gs)).round(1)) + ", as used in the frozen fit " + str(np.sqrt(np.interp([8, 12, 20], RT, s0 + g0)).round(1)))
O._star[:], O._gas[:] = st, gs; nq, nc, nf, nx = O.fit_nfw(TAU); OUT["P5"] = dict(NFW2=dict(nq, chi2=nc)); say(f"  rival NFW2: chi^2 {nc:.1f} (was {q['NFW2']['chi2']:.1f}); star mass x {nq['s']:.2f}, halo log M {nq['lM']:.2f}, c {10 ** nq['lc']:.1f}; p {CHI2.sf(nc, 28):.2g}")
for ft in FT: g, t = words(ft, rival=nc); OUT["P5"][ft] = {k: g[k] for k in ("word", "chi2", "p", "A", "zA", "b", "zb", "star")}; say(f"  form B [{ft}], round cloud from the round law (RM-phi): {t}; against that rival {g['against_rival']:+.1f}")
O._star[:], O._gas[:] = s0, g0
for ft in FT: say(f"  form B [{ft}], the adopted reading as frozen: chi^2 {q[ft]['chi2']:.1f}; against the rival with the direct discs {q[ft]['chi2'] - nc - 4:+.1f}"); OUT["P5"][ft]["frozen_against_direct_rival"] = q[ft]["chi2"] - nc - 4
# ---- P6
say(f"\nP6: streaming shared between neighbouring rings (correlation exp(-dR / 2 kpc)), its size set so that the free curve's rings have chi^2 15, as in AMENDMENT_A1.md"); d = np.abs(O.D1["R"][:, None] - O.D1["R"][None])
def shared(e, L=2.0): O.D1["C"] = O.D1["C0"] + e * e * np.exp(-d / L); O.D1["iC"] = np.linalg.inv(O.D1["C"])
def part(e): shared(e); z = O.fit_free(TAU); return O.rows(O.free_V2(z.x), 1.0, O.ALL, TAU, parts=True)[1]["D1"] - 15.0
e = float(brentq(part, 1.0, 12.0, xtol=0.05)); shared(e); nq6, nc6 = O.fit_nfw(TAU)[:2]; OUT["P6"] = dict(eps=e, NFW2=nc6); say(f"  size {e:.1f} km/s; rival chi^2 {nc6:.1f}")
for ft in FT: g, t = words(ft, rival=nc6); OUT["P6"][ft] = {k: g[k] for k in ("word", "chi2", "p", "A", "zA", "b", "zb", "star")}; say(f"  [{ft}] {t}; against the rival {g['against_rival']:+.1f}")
for e2 in (4.5, 6.0):
    shared(e2); r = {ft: words(ft) for ft in FT}; OUT["P6"][f"eps {e2}"] = {ft: r[ft][0]["word"] for ft in FT}; say(f"  size {e2} km/s: " + "; ".join(f"[{ft}] {r[ft][0]['word']} (p {r[ft][0]['p']:.2g})" for ft in FT))
O.set_eps(EPS)
# ---- P7: the thin disc's length changed, its column at the Sun kept
say("\nP7: the thin disc's length changed, its column at the Sun kept (census 2.5 kpc); RM-v reading rebuilt from the direct discs. chi^2 of the unchanged law, and the pull toward the disc at 1.1 kpc"); OUT["P7"] = {}; M = O.MOD; c0 = dict(M.MC["thin"]); r0 = 8.122
MS0 = O.MS.copy()
for L in (2.5, 3.0, 3.5, 4.0):
    S = c0["S0"] / M.MSUN_PC2 * math.exp(-r0 / 2.5 + r0 / L); D = X.Disc(lambda r: S * np.exp(-r / L), 0.3, "exp"); dv = D.v2(RT) - X._c["thin"].v2(RT)
    mr = lambda r, l, s: 2 * math.pi * 1e6 * s * l * l * (1 - np.exp(-r / l) * (1 + r / l)); dM = mr(O.RG, L, S) - mr(O.RG, 2.5, c0["S0"] / M.MSUN_PC2); O.MS[:] = MS0 + dM; t = []
    kz = {}
    for ft in FT:
        a0 = O.A0[ft]; law = lambda v: v * O.nu(v / RT / a0); p1 = st + gs + dv; r1 = np.interp(np.log(RT), O.lnR, O.bar_sph(1.0)); full = law(p1) - r1 + p1   # RM-v from its definition
        ds = law(p1) - np.interp(np.log(RT), O.lnR, O.law_sph(ft, 1.0, r6=False)); O._star[:], O._gas[:] = st + dv + ds, gs; x, c, f, v = O.fit_B(ft, TAU); OUT["P7"].setdefault(ft, {})[L] = dict(chi2=c, star=x["s"], V=np.sqrt(np.interp([8, 12, 16, 20], RT, full)).tolist()); cl = full - p1
        kz[ft] = [float(D.kz([r], 1.1)[0] - X._c["thin"].kz([r], 1.1)[0] + X.discs_kz([r], 1.1)[0] + np.interp(math.hypot(r, 1.1), RT, cl) / r * 1.1 / r / (2 * math.pi * O.G) / 1e6) for r in (8.0, 10.0, 12.0)]; OUT["P7"][ft][L]["kz"] = kz[ft]
        t.append(f"[{ft}] chi^2 {c:.1f}, star mass x {x['s']:.2f}, V at 8/12/16/20 kpc {np.array(OUT['P7'][ft][L]['V']).round(0)}, pull at 8/10/12 kpc {np.round(kz[ft], 1)}")
    say(f"  length {L}: star mass of the census changes by {dM[-1] / 1e10:+.2f}e10; " + "; ".join(t))
O.MS[:] = MS0; O._star[:], O._gas[:] = s0, g0
O.save(OUT, say, "omw1_posthoc2")
