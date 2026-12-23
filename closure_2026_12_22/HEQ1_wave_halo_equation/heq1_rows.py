#!/usr/bin/env python3
"""HEQ1, the data rows of one wave field with ordinary gravity and no law (FROZEN_CRITERIA.md section 4): counted halos at full weight on ALL17's / NWT33's graders, unchanged, law switched off.
    NWT33_DIR=<scratch mirror of NWT33_wanted_share> python3 -B heq1_rows.py <canonical|alt> [MUTATE]   -> heq1_rows_<foot>[_MUTATE].out, .json ; exit 1 if a control does not come back (or, for MUTATE, if no more rows fail than in the real run)
MUTATE: halo masses times 3. Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, json, math, time
HERE = os.path.dirname(os.path.abspath(__file__)); sys.dont_write_bytecode = True; sys.path.insert(0, os.path.join(HERE, "../ALL17_one_candidate"))
import numpy as np
import all17_lib as A; L = A.L
f = sys.argv[1]; MUT = "MUTATE" in sys.argv; T0 = time.time(); OUT, BAD = [], []; TAG = f + ("_MUTATE" if MUT else ""); A0 = L.A0[f]
def P(s=""): OUT.append(str(s)); print(s, flush=True)
def check(n, ok, m):
    P(f"{'PASS' if ok else 'FAIL'} {n}: {m}")
    if not ok: BAD.append(n)
one = lambda M200, r, kind: (3.0 if MUT else 1.0) * np.ones(np.broadcast(M200, r).shape)
P(f"HEQ1 rows [{f}]{' MUTATE, halo masses times 3' if MUT else ''}: no law, counted halos of one wave field. Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled")
# ---- known answers: the law with no cold part (ALL17's stored numbers), no law with counted halos (NWT31's stored numbers)
g_law = L.rms_disc(0.0, f, True); k_law = L.krr(L.lens_vec(np.zeros_like(L.LUMPL), f, True)); want = {"canonical": (0.0541, 127.0), "alt": (0.0537, 95.1)}[f]
check("law_alone", abs(g_law - want[0]) < 1e-4 and abs(k_law - want[1]) < 0.1, f"law switched on, no cold part: G10a {g_law:.4f} (stored {want[0]}), G11a {k_law:.1f} (stored {want[1]})")
g_n = L.rms_disc(L.GC1, f, False); k_n = L.krr(L.lens_vec(L.COLDF * L.LUMPL, f, False)); check("no_law", abs(g_n - 0.0683) < 1.5e-4 and abs(k_n - 429.0) < 0.6, f"law off, counted halos: G10a {g_n:.4f} (NWT31 0.0683), G11a {k_n:.1f} (NWT31 429.0)")
# ---- the rows
W = L.mw(); W["pub"] = W["R"].published() + [json.load(open(os.path.join(L.REPO, "closure_2026_12_21", "SWP1_every_paper_since_gaia_dr4", f"swp1_brooks_cut{i}.json"))) for i in (1, 2, 3)]
R = L.rows(one, f, law=False); m = L.lens_vec(L.ev(one, L.LL[:, None], np.maximum(L.RG, 1e-9)[None] * 1e3, "lens") * L.COLDF * L.LUMPL, f, False); g = A.g11a(m); assert abs(g["chi2"] - R["G11a"]["value"]) < 1e-6
P(L.show(R)); P(f"G11a groups (data over model, each within 2 errors of 1): {A.show_g(g['groups'])}; worst {g['worst']:.2f} errors; G11a {'met' if g['ok'] else 'NOT met'}")
P(f"Milky Way: {R['MW']['word']}; V(8.1), V(20) of the five models {', '.join(f'{a:.0f}/{b:.0f}' for a, b in R['MW']['V'])}; against: {R['MW']['against'] or 'none'}"); P(f"  votes: {json.dumps({k: v for k, v in R['MW']['votes'].items()})}")
bad = [k for k in R["failed"] if k != "G11a"] + ([] if g["ok"] else ["G11a"]); P(f"rows not met of the six: {bad or 'none'}")
# ---- does the law come out of how ordinary matter sits in these halos? (section 3; choices fixed in DEPARTURES.md D1 before the run)
S = L.S_; k0 = int(np.argmin(abs(np.log10(np.asarray(L.T10.N["UPS"], float) / 0.5)))); GB = S["GB"][:, k0]; ok = (S["W"][:, k0] > 0) & (GB > 0); w = S["W"][:, k0][ok]; gb = GB[ok]; law = lambda x, a: 0.5 * x + np.sqrt(0.25 * x * x + a * x)
def own(gt, w=w, gb=gb):
    la = np.linspace(-12.5, -8.5, 4001); t = [float(np.sum(w * (np.log10(gt) - np.log10(law(gb, 10 ** a))) ** 2)) for a in la]; i = int(np.argmin(t)); return 10 ** la[i], math.sqrt(t[i] / w.sum())
COME = {}
def comes(name, gt, word=True):
    a, s = own(gt); d = math.log10(a / A0); W_ = "COMES OUT ROUGHLY" if abs(d) <= 0.10 and s <= 0.0660 else "DOES NOT COME OUT"; mb = np.log10(S["Mb"][:, k0][ok]); parts = []
    for lo, hi in ((0, 9.5), (9.5, 10.5), (10.5, 20)): q = (mb >= lo) & (mb < hi); x, y = own(gt[q], w[q], gb[q]); parts.append(f"{lo}-{hi}: {x:.2e} ({y:.3f})")
    P(f"law from the halos, {name}: best a_e {a:.3e} m/s^2, log10(a_e/a0) {d:+.3f}, spread round it {s:.4f} dex" + (f" -> {W_}" if word else "") + f"; by log ordinary mass (spread): {'; '.join(parts)}"); COME[name] = dict(a_e=a, dlog=d, spread=s, word=W_)
k3 = 3.0 if MUT else 1.0; comes("counted halos", gb + k3 * L.GC1[:, k0][ok])
own_law, s0 = own(law(gb, A0)); check("own_law", abs(math.log10(own_law / A0)) < 0.002 and s0 < 1e-3, f"the same fit on the law itself gives back a0: {own_law:.3e}, spread {s0:.1e}")
# ---- beside, no vote: halo mass after STAR mass (Moster 2013 at z 0, the form on disk in APF1)
def moster(l): x = 10 ** (l - 11.590); return l + np.log10(2 * 0.0351 / (x ** -1.376 + x ** 0.608))
LH = np.linspace(8, 16, 3201)                                                  # moster() gives log star mass from log halo mass; it is inverted here (ADDENDUM_A1.md, a slip repaired)
UPS = np.asarray(L.T10.N["UPS"], float); MST = np.concatenate([np.repeat((UPS * q["meta"]["L36"] * 1e9)[None], len(q["R"]), 0) for q in L.GALS])
def halo_of_star(ms): return 10 ** np.interp(np.log10(np.maximum(ms, 1e4)), moster(LH), LH)
GM = L.G * L.lump(halo_of_star(MST), S["R"][:, None]) * L.MSUN / S["Rm"][:, None] ** 2; x = L.rms_disc(k3 * GM, f, False); P(f"beside, halo mass after star mass (Moster): G10a {x:.4f} against 0.0660"); comes("Moster", gb + k3 * GM[:, k0][ok], word=False)
json.dump(dict(foot=f, mutate=MUT, rows=R, G11a=g, not_met=bad, law=COME, moster_G10a=x, controls_failed=BAD), open(os.path.join(HERE, f"heq1_rows_{TAG}.json"), "w"), indent=1, default=lambda o: o.tolist() if hasattr(o, "tolist") else str(o))
if MUT:
    real = json.load(open(os.path.join(HERE, f"heq1_rows_{f}.json")))["not_met"]; bite = len(bad) > len(real); P(f"MUTATE {'bites' if bite else 'DOES NOT BITE'}: {len(bad)} rows not met against {len(real)}")
P(f"controls failed: {BAD or 'none'}"); print(f"{time.time() - T0:.0f} s"); open(os.path.join(HERE, f"heq1_rows_{TAG}.out"), "w").write("\n".join(OUT) + "\n"); sys.exit(1 if BAD or MUT else 0)
