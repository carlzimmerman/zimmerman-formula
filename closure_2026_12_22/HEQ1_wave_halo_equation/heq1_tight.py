#!/usr/bin/env python3
"""HEQ1 addendum A1: the same halos after ordinary matter has settled in them (Cautun et al. 2020, through OVL1's functions, read only), no law.
    NWT33_DIR=<scratch mirror of NWT33_wanted_share> python3 -B heq1_tight.py   -> heq1_tight.out, .json ; exit 1 if OVL1's stored row does not come back
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, json, math
HERE = os.path.dirname(os.path.abspath(__file__)); sys.dont_write_bytecode = True; SRC = os.path.join(HERE, "../OVL1_count_once/ovl1_rows.py"); s = open(SRC).read(); sys.argv = [SRC]
o = {"__file__": os.path.abspath(SRC), "__name__": "ovl1_rows_read"}; exec(compile(s[:s.index('P(f"OVL1 rows')], SRC, "exec"), o); N, np = o["N"], o["np"]; o["MODE"] = "halo"; OUT, BAD, RES = [], [], {}
def P(x=""): OUT.append(str(x)); print(x, flush=True)
def check(n, ok, m):
    P(f"{'PASS' if ok else 'FAIL'} {n}: {m}")
    if not ok: BAD.append(n)
sys.path.insert(0, os.path.join(HERE, "../ALL17_one_candidate")); st = json.load(open(os.path.join(HERE, "../OVL1_count_once/ovl1_rows.json")))["rows"]["canonical|same halos, no law"]
P("HEQ1 A1: counted halos tightened by their ordinary matter, no law. Not blind; the frozen words on bare halos stand. Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled")
W = N.mw(); S = N.S_; j = int(np.argmin(abs(np.asarray(N.T10.N["UPS"], float) - 0.5))); k = int(np.argmin(abs(np.log10(np.asarray(N.T10.N["UPS"], float) / 0.5)))); assert j == k; b = S["GB"][:, k]; ok = (S["W"][:, k] > 0) & (b > 0); w = S["W"][:, k][ok]; law = lambda x, a: 0.5 * x + np.sqrt(0.25 * x * x + a * x); BR = [json.load(open(os.path.join(N.REPO, "closure_2026_12_21", "SWP1_every_paper_since_gaia_dr4", f"swp1_brooks_cut{i}.json"))) for i in (1, 2, 3)]
def own(gt, gb, w):
    la = np.linspace(-12.5, -8.5, 4001); t = [float(np.sum(w * (np.log10(gt) - np.log10(law(gb, 10 ** a))) ** 2)) for a in la]; i = int(np.argmin(t)); return 10 ** la[i], math.sqrt(t[i] / w.sum())
for f in N.FEET:
    W["pub"] = W["R"].published(); a = o["g10a"](f); kr, rw = o["lens"](f); xc = float(o["xcop"](f).mean()); g2 = o["groups"](f); m0 = o["milky"](f); W["pub"] = W["R"].published() + BR; m = o["milky"](f); v = [float(np.median([q[i] for q in m["V"]])) for i in (0, 1)]
    if f == "canonical": check("ovl1_row", abs(a - st["G10a"]) < 1e-6 and abs(kr - st["KRR"]) < 1e-3 and abs(xc - st["XCOP"]) < 1e-6 and m0["word"] == st["MW"], f"OVL1's stored row comes back: G10a {a:.4f}, G11a {kr:.1f}, X-COP {xc:+.3f}, Milky Way {m0['word']} without Brooks et al.")
    P(f"[{f}] G10a {a:.4f} (0.0660) {'met' if a <= 0.0660 else 'NOT met'} | G11a {kr:.1f} (73.68) {'met' if kr <= 73.68 else 'NOT met'} | X-COP {xc:+.3f} (0.05) | groups R2500 {g2[0]:+.3f} +- {g2[1]:.3f} {g2[2]} | G13a {st['G13a'][0]:+.2f}, {st['G13a'][1]:+.2f} (2; OVL1's stored row) | Milky Way {m['word']}, V(8.1) {v[0]:.0f}, V(20) {v[1]:.0f} km/s; against: {m['against'] or 'none'}"); P(f"  votes: {json.dumps(m['votes'])}")
    gt = o["felt"](S["GB"], N.GC1, N.A0[f])[:, k][ok]; x, sp = own(gt, b[ok], w); d = math.log10(x / N.A0[f]); word = "COMES OUT ROUGHLY" if abs(d) <= 0.10 and sp <= 0.0660 else "DOES NOT COME OUT"; mb = np.log10(S["Mb"][:, k][ok]); parts = []
    for lo, hi in ((0, 9.5), (9.5, 10.5), (10.5, 20)): q = (mb >= lo) & (mb < hi); y, z = own(gt[q], b[ok][q], w[q]); parts.append(f"{lo}-{hi}: {y:.2e} ({z:.3f})")
    P(f"  law from the halos: best a_e {x:.3e} m/s^2, log10(a_e/a0) {d:+.3f}, spread {sp:.4f} dex -> {word}; by log ordinary mass (spread): {'; '.join(parts)}"); RES[f] = dict(G10a=a, G11a=kr, XCOP=xc, groups=[g2[0], g2[1], g2[2]], G13a=st["G13a"], MW=m["word"], against=m["against"], votes=m["votes"], V=v, a_e=x, dlog=d, spread=sp, law=word)
P(f"controls failed: {BAD or 'none'}"); json.dump(RES, open(os.path.join(HERE, "heq1_tight.json"), "w"), indent=1, default=float); open(os.path.join(HERE, "heq1_tight.out"), "w").write("\n".join(OUT) + "\n"); sys.exit(1 if BAD else 0)
