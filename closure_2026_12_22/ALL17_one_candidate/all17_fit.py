#!/usr/bin/env python3
"""ALL17 step 1: controls, then the forms F1 to F5 of FROZEN_CRITERIA.md section 2 in order, on the lenses (G11a, both conditions) and SPARC (G10a), then the Milky Way. Groups, X-COP and G13a do not see the galaxy numbers.
    nice -n 10 python3 -B all17_fit.py canonical|alt [MUTATE]   -> all17_fit_<foot>[_MUTATE].out / .json"""
import itertools, sys, time
from all17_lib import *
f = sys.argv[1]; MUT = "MUTATE" in sys.argv; T0 = time.time(); OUT = []; D = L.DK * (1.5 if MUT else 1.0); STEM = os.path.join(HERE, f"all17_fit_{f}" + ("_MUTATE" if MUT else ""))
def P(s=""): OUT.append(str(s)); print(s, flush=True)
P(f"ALL17 step 1 [{f}]{' MUTATE: lens data x 1.5' if MUT else ''}. Information only; footings never pooled; kappa = 1/2, 5.41 and L* FITTED")
ok = []; ctl = lambda n, c, m: (ok.append(bool(c)), P(f"{'PASS' if c else 'FAIL'} {n}: {m}"))
K0 = lambda M, r, k: 0.0; m0 = lens_model(f, K0); g0 = g11a(m0); r0 = L.rms_disc(0.0, f); kn = dict(canonical=(127.03, 0.0541, (1.07, 1.23, 1.25, 1.37, 1.09), 96.0), alt=(95.08, 0.0537, (0.98, 1.12, 1.14, 1.25, 0.99), 100.6))[f]
ctl("law alone, G11a", abs(g0["chi2"] - kn[0]) < 0.02, f"{g0['chi2']:.2f} ({kn[0]})"); ctl("law alone, five groups", all(abs(a[0] - b) < 0.006 for a, b in zip(g0["groups"].values(), kn[2])), show_g(g0["groups"])); ctl("law alone, G10a", abs(r0 - kn[1]) < 6e-5, f"{r0:.4f} ({kn[1]})")
mb = lens_model(f, L.curve("G", "v", REC[f][2], math.exp(REC[f][3]), REC[f][4])); gb = g11a(mb); ctl("NWT33's best curve, G11a", abs(gb["chi2"] - kn[3]) < 0.06, f"{gb['chi2']:.1f} ({kn[3]}), groups {show_g(gb['groups'])}")
# lens vectors of a full lump at every lens mass on a grid of puffs; the puff in between is a straight line in ln p (checked below against the exact model)
PGRID = np.round(np.geomspace(1, 16, 57), 4); c_, R_ = L.pars(L.LL, 0.3); X = np.maximum(L.RG, 1e-9)[None] * 1e3 / R_[:, None]; CC = c_[:, None]
VP_ = np.array([np.einsum("aik,ak->ai", L.RESP[f], np.diff(mn(np.minimum(X / p, 1) * CC) / mn(np.minimum(X, 1) * CC) * L.COLDF * L.LUMPL, prepend=0.0, axis=1)) for p in PGRID]); vL = L.vesc(L.LL, "lens"); lp = np.log(PGRID); ia = np.arange(len(vL))
def fast(q): s, p = sp(f, q, vL); x = np.interp(np.log(p), lp, np.arange(len(lp))); j = np.minimum(x.astype(int), len(lp) - 2); t = (x - j)[:, None]; return m0 + s @ ((1 - t) * VP_[j, ia] + t * VP_[j + 1, ia])
q = (0.6, 0.7, 4.3, 0.5); e = np.max(np.abs(fast(q) / lens_model(f, keep_of(f, q)) - 1)[L.IX]); ctl("fast lens model against the exact one", e < 2e-3, f"largest difference {e:.1e}")
if not all(ok): P("NOT EVALUABLE: a control fails"); open(STEM + ".out", "w").write("\n".join(OUT) + "\n"); sys.exit(2)
S0 = np.round(np.arange(0.05, 1.0001, 0.05), 2); P0 = np.round(np.concatenate([np.arange(1, 6, 0.25), np.arange(6, 16.01, 0.5)]), 2); KS = np.round(np.arange(-1.0, 3.01, 0.25), 2); KP = np.round(np.arange(-1.0, 3.01, 0.25), 2)
GRID = {"F1": itertools.product((1.0,), (0.0,), P0, (0.0,)), "F2": itertools.product(S0, (0.0,), P0, (0.0,)), "F3": itertools.product((1.0,), (0.0,), P0, KP), "F4": itertools.product(S0, KS, P0, (0.0,)), "F5": itertools.product(S0[1::2], KS[::2], P0[::2], KP[::2])}
RES = dict(foot=f, mutate=MUT, law_alone=g0, forms={}); chosen = None
for form, grid in GRID.items():
    best = None; hits = []; n = 0
    for q in grid:
        n += 1; m = fast(q); c = L.krr(m, D)
        if best is None or c < best[0]: best = (c, q)
        if c <= LINE + 1.0: hits.append((c, q))
    good = []
    for c, q in sorted(hits)[:400]:                              # the group test and SPARC on the settings under or just above the line, exact model
        m = lens_model(f, keep_of(f, q)); g = g11a(m, D)
        if g["ok"]:
            r = L.rms_disc(L.ev(keep_of(f, q), L.S_["L"], L.S_["R"][:, None], "disc") * L.GC1, f)
            if r <= 0.0660: good.append((g["worst"], g["chi2"], r, q))
    gb = g11a(lens_model(f, keep_of(f, best[1])), D); P(f"[{f}] {form} ({FORMS[form]} chosen numbers, {n} settings, {time.time() - T0:.0f} s): least G11a {gb['chi2']:.1f} at s0 {best[1][0]:g}, ks {best[1][1]:g}, p0 {best[1][2]:g}, kp {best[1][3]:g}, groups {show_g(gb['groups'])}; {len([1 for c, _ in hits if c <= LINE])} settings under 73.68, {len(good)} meet G11a's two conditions and G10a")
    RES["forms"][form] = dict(least=gb, q=best[1], under=len([1 for c, _ in hits if c <= LINE]), good=len(good))
    for w, c, r, q in sorted(good):                              # least strained group first; the Milky Way decides
        mw = L.milkyway(keep_of(f, q), f)
        if mw["ok"]: chosen = dict(form=form, q=q, G11a=g11a(lens_model(f, keep_of(f, q)), D), G10a=r, MW=mw["word"], V=mw["V"], against=mw["against"]); break
        P(f"      s0 {q[0]:g} ks {q[1]:g} p0 {q[2]:g} kp {q[3]:g}: G11a {c:.1f}, G10a {r:.4f}, but the Milky Way reads {mw['word']} (against: {mw['against']}), V(8.1), V(20) {[tuple(round(x) for x in v) for v in mw['V']]}"); RES["forms"][form].setdefault("mw_fails", []).append((q, mw["word"], mw["against"]))
        if len(RES["forms"][form]["mw_fails"]) >= 12: P("      twelve settings tried for the Milky Way, none passes: next form"); break
    if chosen: break
mw0 = L.milkyway(K0, f); P(f"[{f}] law alone beside: Milky Way {mw0['word']}, against {mw0['against']}, V(8.1), V(20) {[tuple(round(x) for x in v) for v in mw0['V']]}"); RES["mw_law_alone"] = dict(word=mw0["word"], against=mw0["against"], V=mw0["V"])
if chosen:
    q = chosen["q"]; g = chosen["G11a"]; v = np.array([150, 300, 500, 700, 1000, 1400, 2000, 2500, 3500, 4200.]); s, p = sp(f, q, v)
    P(f"\n[{f}] CHOSEN {chosen['form']}: s0 {q[0]:g}, ks {q[1]:g}, p0 {q[2]:g}, kp {q[3]:g} | G11a {g['chi2']:.2f} (73.68), groups {show_g(g['groups'])}, worst {g['worst']:.2f} sigma | G10a {chosen['G10a']:.4f} | Milky Way {chosen['MW']}")
    P("   escape speed km/s " + " ".join(f"{x:6.0f}" for x in v)); P("   kept share        " + " ".join(f"{x:6.2f}" for x in s)); P("   puff              " + " ".join(f"{x:6.2f}" for x in p))
else: P(f"\n[{f}] no form meets the galaxy rows: NOT EVEN BY HAND with these forms")
RES["chosen"] = chosen; json.dump(RES, open(STEM + ".json", "w"), indent=1, default=lambda o: o.tolist() if hasattr(o, "tolist") else str(o)); open(STEM + ".out", "w").write("\n".join(OUT) + "\n"); P(f"{time.time() - T0:.0f} s"); sys.exit(0)
