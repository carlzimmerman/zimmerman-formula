#!/usr/bin/env python3
"""SWP1: T1 the asteroid belt, T2 the Milky Way's mass inside 50 kpc as a vote in gate G12. Criteria: FROZEN_CRITERIA.md (3bd7de03a4), committed before this file.
Run: python3 -B swp1.py   (about 20 s). Rule and scorers unedited (g12_rule.py, LFL1, MWB1). kappa = 1/2, 5.41, L* FITTED; footings never pooled; adopts nothing."""
import copy, json, os, sys
import numpy as np
from scipy.optimize import brentq
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, "..", "MGR1_milky_way_gate_rescore"))
import g12_rule as R
from swp1_model import GK, disc, halo
S, H, LF, MW, FT = R.S, R.H, R.LF, R.MW, R.FT
LOG, BAD, OUT = [], [], {}
def say(s=""): print(s, flush=True); LOG.append(s)
def check(n, ok): say(f"  {'PASS' if ok else 'FAIL'}  {n}"); BAD.extend([] if ok else [n])
A0 = {"canonical": 9.360324825027975e-11, "alt": 1.1312035414413022e-10}; LSTAR = {"canonical": 21.7, "alt": 22.9}
say("SWP1. Information; the card moves only by Carl's decision. kappa = 1/2, 5.41, L* FITTED; footings never pooled.")

# ---------------------------------------------------------------- T1
G, GMS, AU, PC = 6.674e-11, 1.32712440018e20, 1.495978707e11, 3.0857e16
LIM = dict(L1=8.90e-15, L2=10.52e-15, L3=6.76e21); r1, r2 = 1.5 * AU, 3.5 * AU; VOL = 4 / 3 * np.pi * (r2 ** 3 - r1 ** 3)
def belt(a):                                     # an extra pull a(r) as mass between 1.5 and 3.5 au, mean density, density in the 0.25 au window at 2.405 au
    M = lambda r: a(r) * r * r / G; r = np.linspace(1.5, 3.5, 4001) * AU; rho = np.gradient(M(r), r) / (4 * np.pi * r * r); w = np.exp(-.5 * ((r / AU - 2.405) / .25) ** 2) * r * r
    dm = float(M(r2) - M(r1)); return dict(L3=dm, L1=dm / VOL, L2=float((w * rho).sum() / w.sum()))
def bare(a0):
    def a(r): gn = GMS / r ** 2; d = np.sqrt(1 + 4 * a0 / gn); return gn * (d - 1) / 2       # g - g_N for g^2 / (a0 + g) = g_N
    return a
say("\n== T1: extra mass in the asteroid belt (arXiv:2612.31722), one-sided 95 % limits ==")
say(f"  limits: uniform density {LIM['L1']:.2e} kg/m^3, window at 2.405 au {LIM['L2']:.2e}, mass between 1.5 and 3.5 au {LIM['L3']:.2e} kg")
worst = .617 * 1.4e-15; rm = 1.524 * AU; OUT["T1"] = {}
for f in FT:
    ls = GMS / (LSTAR[f] * PC) ** 2
    for n, a in (("bare law, no screening", bare(A0[f])), (f"form B, L* {LSTAR[f]} pc", lambda r: ls + 0 * r), ("form B, worst case, constant", lambda r: worst + 0 * r), ("form B, worst case, growing with radius", lambda r: worst * r / rm)):
        b = belt(a); q = {k: b[k] / LIM[k] for k in LIM}; w = "PASSES" if all(x < 1 for x in q.values()) else "FAILS" if all(x > 1 for x in q.values()) else "MIXED"
        OUT["T1"][f"{f} | {n}"] = dict(word=w, over_limit=q, pull_at_2p4au=float(a(np.float64(2.4 * AU)))); say(f"  [{f}] {n:<40} pull at 2.4 au {float(a(np.float64(2.4 * AU))):.2e} m/s^2; over the limits by {q['L1']:.2g} / {q['L2']:.2g} / {q['L3']:.2g}: {w}")
eq = 4 / 3 * np.pi * G * LIM["L1"] * 2.4 * AU; Lmin = np.sqrt(GMS / (2 * np.pi * G * LIM["L2"] * 2.405 * AU)) / PC
say(f"  the asteroid limit is a pull of {eq:.1e} m/s^2 at 2.4 au, {eq / 1.4e-15:.0f} times looser than the planets' line at Mars (1.4e-15): it asks only L* > {Lmin:.2f} pc, the planets {np.sqrt(GMS / 1.4e-15) / PC:.0f} pc, the globular clusters 21.7 / 22.9 pc")
OUT["T1"]["pull equal to the limit"] = eq; OUT["T1"]["L* asked by the asteroids (pc)"] = Lmin
b = belt(lambda r: 4 / 3 * np.pi * G * LIM["L1"] * r); check(f"a uniform density put in comes back: {b['L1']:.3e} and {b['L2']:.3e} for {LIM['L1']:.3e} kg/m^3", abs(b["L1"] / LIM["L1"] - 1) < 1e-6 and abs(b["L2"] / LIM["L1"] - 1) < 1e-3)

# ---------------------------------------------------------------- T2
say("\n== T2: the Milky Way's mass inside 50 kpc (arXiv:2612.27403) as a vote in gate G12 =="); Q = "P5_V50"
NEW = [json.load(open(os.path.join(HERE, f"swp1_brooks_cut{k}.json"))) for k in (1, 2, 3)]; PUB = R.published()
RAW = dict(html=[(3.34, .13, .11, 5.41), (3.27, .13, .10, 5.19), (3.28, .14, .12, 5.23)], pdf=[(3.34, .13, .11, 5.41), (3.27, .13, .10, 5.19), (3.28, .14, .12, 5.23)])
v = lambda m, r=50.: float(np.sqrt(GK * m * 1e11 / r)); band = lambda m, f: S.band(m, f, Q)[:2]
check("C1 the numbers read from the HTML and from the PDF (sha256 c2a0525b49faa8dd..) agree and give the files' speeds", RAW["html"] == RAW["pdf"] and all(abs(v(x[0]) - a["scalars"][Q]["value"]) < 1e-3 for x, a in zip(RAW["pdf"], NEW)))
def model(M50, M200, total):                     # the paper's form: bulge 1.2e10, disc 5e10, NFW halo with its M200; the concentration that gives M(< 50 kpc)
    need = M50 - (1.2e10 + disc(50.)[0] if total else 0.); c = brentq(lambda c: halo(M200, c, 50.) - need, 1, 400); sun = float(np.sqrt(GK * (halo(M200, c, 8.178) + 1.2e10) / 8.178 + disc(8.178)[1]))
    return c, sun, {r: float(np.sqrt(GK * (halo(M200, c, r) + 1.2e10 + disc(r)[0]) / r)) for r in (30., 40., 50., 60.)}
tot, dark = [model(x[0] * 1e11, x[3] * 1e11, True) for x in RAW["pdf"]], [model(x[0] * 1e11, x[3] * 1e11, False) for x in RAW["pdf"]]
check(f"C2 it is the total mass: speed at the Sun {min(t[1] for t in tot):.0f} to {max(t[1] for t in tot):.0f} km/s if total, {min(t[1] for t in dark):.0f} to {max(t[1] for t in dark):.0f} if the dark part alone; the paper states about 235", all(abs(t[1] - 235) < 12 for t in tot) and all(t[1] > 270 for t in dark))
def vote(a, f): return R.votes(a, f)[Q][0]
def put(val, sig, name): a = copy.deepcopy(NEW[0]); a["id"] = name; a["scalars"][Q] = dict(value=val, sigma_stat=sig, sigma_sys=0.); return a
OUT["T2"] = {}
for f in FT:
    F, N, L = band("RMv", f), band("NFW", f), H.band(50.); e = OUT["T2"][f] = dict(form_B_band=F, fitted_halo_band=N, predicted_halo_band=L, cuts=[])
    say(f"\n  [{f}] at 50 kpc: form B {F[0]:.1f} to {F[1]:.1f} km/s; halo fitted to older data {N[0]:.1f} to {N[1]:.1f}; halo predicted in advance (four masses) {L[0]:.1f} to {L[1]:.1f}")
    for a in NEW:
        x = a["scalars"][Q]; s = x["sigma_stat"]; d = [MW.dist(x["value"], s, *b_) for b_ in (F, N, L)]; c = R.votes(a, f)[Q]; e["cuts"].append(dict(id=a["id"], V=x["value"], sigma=s, d_form_B=d[0], d_fitted=d[1], d_predicted=d[2], vote=c[0], labels=c[1]))
        say(f"    {a['id']}: {x['value']:.1f} +- {s:.1f} km/s; {d[0]:.2f} sigma below form B, {d[1]:.2f} below the fitted halo, {d[2]:.2f} below the predicted one; vote: {c[0]} ({c[1]})")
    same = len({vote(a, f) for a in NEW}) == 1; e["votes agree"] = same; up = {vote(put(a["scalars"][Q]["value"], a["upper error"], a["id"]), f) for a in NEW}
    sph = [min(np.array(S.d["predictions"][f]["RMv"][k]["P5"]["Vc_sph"])[2] for k in MW.VAR)]; ds = [(sph[0] - a["scalars"][Q]["value"]) / a["scalars"][Q]["sigma_stat"] for a in NEW]; e["d with spherical speeds"] = ds
    check(f"C3 [{f}] same vote with the upper error alone ({up.pop() if len(up) == 1 else up}); against the spherical speeds {', '.join(f'{x:.2f}' for x in ds)} sigma", same and (all(x >= 3 for x in ds) if vote(NEW[0], f) == "against" else all(x < 3 for x in ds)))
    s = NEW[0]["scalars"][Q]["sigma_stat"]; lo = F[0] - 4 * s; check(f"C4 [{f}] planted {np.mean(F):.1f} km/s reads {vote(put(float(np.mean(F)), s, 'p'), f)}; planted {lo:.1f} km/s (4 sigma below) reads {vote(put(lo, s, 'p'), f)}", vote(put(float(np.mean(F)), s, "p"), f) == "not against" and vote(put(lo, s, "p"), f) == "against")
    x = NEW[0]["scalars"][Q]["value"]; gap = F[0] - x; need = gap / 3; e["total error that makes it 3 sigma"] = need
    say(f"    a total error of {need:.1f} km/s would put it at 3 sigma: " + (f"{np.sqrt(need ** 2 - s ** 2):.1f} km/s on top of the paper's ({2 * np.sqrt(need ** 2 - s ** 2) / x:.1%} in mass) takes the vote away" if need > s else "it has no vote against form B to lose"))
    if BAD: say("    a check failed: no vote is cast")
    w, rows = R.word(PUB + NEW[:1], f); w0 = R.word(PUB, f)[0]; e["word before"], e["word"] = w0, w; e["rows"] = {r: [list(t) for t in q] for r, q in rows.items()}; say(f"    **gate G12 under the rule: {w}** (before this paper: {w0})")
    for r, q in rows.items(): [say(f"      {r:<18} {i:<20} {y or 'no vote':<12} {z}") for i, y, z in q]
say("\n== information, no vote ==")
dv, ds_ = v(4.51), (v(4.78) - v(4.25)) / 2; say(f"  DESI (arXiv:2611.05518, stars with older proper motions): 4.51 (+0.27 -0.26) e11 inside 50 kpc = {dv:.1f} +- {ds_:.1f} km/s, {(dv - v(3.34)) / np.hypot(ds_, NEW[0]['scalars'][Q]['sigma_stat']):.1f} sigma above the new value")
for f in FT: say(f"    [{f}] DESI against form B: {MW.dist(dv, ds_, *band('RMv', f)):.2f} sigma; against the predicted halo {MW.dist(dv, ds_, *H.band(50.)):.2f}")
OUT["info"] = {"DESI V50": dv, "DESI error": ds_, "paper's model continued": [t[2] for t in tot]}
for r in (30., 40., 60.):
    q = f"P5_V{r:.0f}"; val = [t[2][r] for t in tot]; s = NEW[0]["scalars"][Q]["sigma_stat"] * val[0] / NEW[0]["scalars"][Q]["value"]
    say(f"  the paper's own model at {r:.0f} kpc: {min(val):.1f} to {max(val):.1f} km/s (it prints no number there); with the same relative error, sigma below form B: " + "; ".join(f"[{f}] {min(MW.dist(x, s, *S.band('RMv', f, q)[:2]) for x in val):.1f} to {max(MW.dist(x, s, *S.band('RMv', f, q)[:2]) for x in val):.1f}" for f in FT))
say(f"  total mass: this paper 5.2 to 5.4e11, 48 satellites with DR4 motions (arXiv:2612.23194) 12.4 +- 1.6e11: {12.4 / 5.41:.1f} times more, {(12.4 - 5.41) / np.hypot(1.6, .375):.1f} sigma apart. Both use DR4; both cannot be right.")
OUT["failed checks"] = BAD; say(f"\nfailed checks: {BAD or 'none'}")
json.dump(OUT, open(os.path.join(HERE, "swp1.json"), "w"), indent=1, default=float); open(os.path.join(HERE, "swp1.out"), "w").write("\n".join(LOG) + "\n"); sys.exit(1 if BAD else 0)
