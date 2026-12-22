#!/usr/bin/env python3
"""ALL17 step 1, second run (DEPARTURES.md D1, D2): the Milky Way row with Brooks et al.'s 50 kpc votes, and forms F1 to F5 searched without a grid.
    nice -n 10 python3 -B all17_fit2.py canonical|alt [MUTATE]   -> all17_fit2_<foot>[_MUTATE].out / .json"""
import sys, time
from scipy.optimize import minimize
from all17_lib import *
f = sys.argv[1]; MUT = "MUTATE" in sys.argv; T0 = time.time(); OUT = []; D = L.DK * (1.5 if MUT else 1.0); STEM = os.path.join(HERE, f"all17_fit2_{f}" + ("_MUTATE" if MUT else ""))
def P(s=""): OUT.append(str(s)); print(s, flush=True)
P(f"ALL17 step 1, second run [{f}]{' MUTATE: lens data x 1.5' if MUT else ''}. Information only; footings never pooled; kappa = 1/2, 5.41 and L* FITTED")
W = L.mw(); W["pub"] = W["R"].published() + [json.load(open(os.path.join(L.REPO, "closure_2026_12_21", "SWP1_every_paper_since_gaia_dr4", f"swp1_brooks_cut{i}.json"))) for i in (1, 2, 3)]
K0 = lambda M, r, k: 0.0; mw0 = L.milkyway(K0, f); ref = dict(canonical="NOT DECIDED", alt="FAILS")[f]; good0 = mw0["word"] == ref
P(f"{'PASS' if good0 else 'FAIL'} law alone returns the card's word for G12: {mw0['word']} ({ref}); against {mw0['against']}")
if not good0: P("NOT EVALUABLE"); open(STEM + ".out", "w").write("\n".join(OUT) + "\n"); sys.exit(2)
# room left inside 50 kpc: the largest cold mass that keeps the word, for a puff of 3.5 and of 7 (the radial shape hardly matters)
LMW = float(np.mean(L.lump_gal(W["Mb"]))); vMW = float(L.vesc(LMW, "milkyway")); room = {}
for p in (3.5, 7.0):
    lo, hi = 0.0, 1.0; M50 = lambda s: float(s * L.puffed(lambda M, k: 1.0, p)(np.array(LMW), np.array(50.0), "milkyway") * L.lump(LMW, 50.0))
    if mw0["word"] == "FAILS": room[p] = 0.0; continue
    if L.milkyway(L.puffed(lambda M, k: 1.0, p), f)["word"] != "FAILS": room[p] = M50(1.0); continue
    for _ in range(12): c = 0.5 * (lo + hi); lo, hi = (c, hi) if L.milkyway(L.puffed(lambda M, k, c=c: c, p), f)["word"] != "FAILS" else (lo, c)
    room[p] = M50(lo)
P(f"[{f}] the Milky Way's lump: {LMW:.2e} Msun, escape speed {vMW:.0f} km/s; cold mass allowed inside 50 kpc before G12 reads FAILS: " + ", ".join(f"{m:.1e} Msun at puff {p:g}" for p, m in room.items()) + (" (the law alone already fails)" if mw0["word"] == "FAILS" else ""))
c_, R_ = L.pars(L.LL, 0.3); X = np.maximum(L.RG, 1e-9)[None] * 1e3 / R_[:, None]; CC = c_[:, None]; PGRID = np.geomspace(1, 16, 113); m0 = lens_model(f, K0)
VP_ = np.array([np.einsum("aik,ak->ai", L.RESP[f], np.diff(mn(np.minimum(X / p, 1) * CC) / mn(np.minimum(X, 1) * CC) * L.COLDF * L.LUMPL, prepend=0.0, axis=1)) for p in PGRID]); vL = L.vesc(L.LL, "lens"); lp = np.log(PGRID); ia = np.arange(len(vL))
def fast(q): s, p = sp(f, q, vL); x = np.interp(np.log(p), lp, np.arange(len(lp))); j = np.minimum(x.astype(int), len(lp) - 2); t = (x - j)[:, None]; return m0 + s @ ((1 - t) * VP_[j, ia] + t * VP_[j + 1, ia])
def m50(q): s, p = sp(f, q, vMW); return float(s * L.puffed(lambda M, k: 1.0, float(p))(np.array(LMW), np.array(50.0), "milkyway") * L.lump(LMW, 50.0))
FREE = {"F1": (2,), "F2": (0, 2), "F3": (2, 3), "F4": (0, 1, 2), "F5": (0, 1, 2, 3)}; BASE = np.array([1.0, 0.0, 4.0, 0.0]); LOq, HIq = np.array([0.02, -1.0, 1.0, -1.0]), np.array([1.0, 4.0, 16.0, 4.0]); lim = min(room.values()) if room else 0.0
def full(x, form): q = BASE.copy(); q[list(FREE[form])] = x; return q
def J(x, form, mw):
    q = full(x, form); b = np.sum(np.maximum(LOq - q, 0) + np.maximum(q - HIq, 0)); q = np.clip(q, LOq, HIq); m = fast(q); g = group_amps(m, D); y = L.krr(m, D) + 200 * b + 20 * sum(max(0, abs(a - 1) / e - 2) for a, e in g.values())
    return y + (300 * max(0, m50(q) / lim - 1) if mw and lim > 0 else 0)
RES = dict(foot=f, mutate=MUT, room=room, mw_law_alone=dict(word=mw0["word"], against=mw0["against"]), forms={}); chosen = {}
for mw in ((True, False) if lim > 0 else (False,)):
    tag = "with the Milky Way's room" if mw else "without asking the Milky Way"
    for form in FREE:
        rng = np.random.default_rng(17); best = None
        for _ in range(60 if len(FREE[form]) > 2 else 25):
            i = list(FREE[form]); x0 = LOq[i] + rng.random(len(i)) * (np.array([1.0, 3.0, 9.0, 2.0])[i] - LOq[i]); o = minimize(J, x0, args=(form, mw), method="Nelder-Mead", options=dict(maxiter=600, xatol=1e-3, fatol=1e-3))
            if best is None or o.fun < best[0]: best = (float(o.fun), np.clip(full(o.x, form), LOq, HIq))
        q = best[1]; k = keep_of(f, q); g = g11a(lens_model(f, k), D); r = L.rms_disc(L.ev(k, L.S_["L"], L.S_["R"][:, None], "disc") * L.GC1, f); w = L.milkyway(k, f)
        P(f"[{f}] {tag}: {form} least G11a {g['chi2']:6.2f}, groups {show_g(g['groups'])}, worst {g['worst']:.2f} sigma | G10a {r:.4f} | Milky Way {w['word']} {w['against']} | s0 {q[0]:.3f} ks {q[1]:.2f} p0 {q[2]:.2f} kp {q[3]:.2f}; cold inside 50 kpc {m50(q):.1e} | {time.time() - T0:.0f} s")
        RES["forms"][f"{form}|{'mw' if mw else 'free'}"] = dict(q=q, G11a=g, G10a=r, MW=w["word"], against=w["against"], V=w["V"]); okk = g["ok"] and r <= 0.0660
        if okk and "lens" not in chosen: chosen["lens"] = dict(form=form, q=q, asked=tag)
        if okk and w["ok"] and "all" not in chosen: chosen["all"] = dict(form=form, q=q, asked=tag)
        if (mw and "all" in chosen) or (not mw and "lens" in chosen): break
RES["chosen"] = chosen; P(f"[{f}] first form that meets G11a and G10a: {chosen.get('lens', {}).get('form', 'none')}; that also keeps G12 off FAILS: {chosen.get('all', {}).get('form', 'none')}")
for n, c in chosen.items():
    v = np.array([150, 300, 500, 700, 1000, 1400, 2000, 2500, 3500, 4200.]); s, p = sp(f, c["q"], v); P(f"   [{n}] {c['form']} s0 {c['q'][0]:.3f} ks {c['q'][1]:.2f} p0 {c['q'][2]:.2f} kp {c['q'][3]:.2f}: escape speed " + " ".join(f"{x:5.0f}" for x in v) + "\n        kept share   " + " ".join(f"{x:5.2f}" for x in s) + "\n        puff         " + " ".join(f"{x:5.2f}" for x in p))
json.dump(RES, open(STEM + ".json", "w"), indent=1, default=lambda o: o.tolist() if hasattr(o, "tolist") else str(o)); open(STEM + ".out", "w").write("\n".join(OUT) + "\n"); P(f"{time.time() - T0:.0f} s")
