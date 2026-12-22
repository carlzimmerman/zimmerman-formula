#!/usr/bin/env python3
"""OVL1, how far out do the lenses want the law? (FROZEN_CRITERIA_LIGHT.md section 10, part A; information only, no word on a theory)
    nice -n 5 python3 -W ignore -B ovl1_where.py -> ovl1_where.out, .json
Counted halos. Pull on light max(law(b), b + c) out to R_end; beyond it (i) back to b + c, (ii) the extra mass inside R_end stays. Lens code, halo set-ups and lines: ovl1_lens.py, library part executed unchanged. The edge is a smooth step of 5 per cent in radius; a run with 20 per cent shows that this does not matter.
Known answers: R_end = 0 must return 'no law' and R_end = 100 Mpc the first equation of ovl1_lens.out. kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, json, io, contextlib
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); sys.dont_write_bytecode = True; sys.argv = [sys.argv[0]]; OUT, RES, BAD = [], {}, []
import numpy as np; from scipy.special import erfc
def P(s=""): print(s, flush=True); OUT.append(str(s))
s = open(os.path.join(HERE, "ovl1_lens.py")).read(); G = {"__file__": os.path.join(HERE, "ovl1_lens.py"), "__name__": "lib"}
with contextlib.redirect_stdout(io.StringIO()): exec(compile(s[:s.index('P(f"OVL1 lenses')], "ovl1_lens.py", "exec"), G)
L, fun0 = G["L"], G["fun"]; SET = (("cut", None, False, 0.), ("long", None, False, 0.), ("soft", None, False, 0.), ("soft", "mock", False, 0.), ("soft", "mock", True, 0.), ("soft", "mock", True, -.1))
NAMES = ("cut at R200, nothing round it (the rows)", "carried on to 4 R200", "soft edge, nothing round it", "soft edge + simulated surroundings", "the same + scatter (most realistic)", "the same, lenses 0.1 dex lighter")
def arm(Re, stay, w=0.05):
    def fun(a, f, edge, scat, z=L.ZL):
        if a == "bc": return fun0("bc", f, edge, scat, z)
        F0, Fb = fun0("max", f, edge, scat, z), fun0("bc", f, edge, scat, z)
        def F(Mb, r):
            r = np.maximum(np.asarray(r, float), 1e-6); lo = Fb(Mb, r)
            if Re <= 0: return lo
            on = 0.5 * erfc(np.log(r / Re) / (w * 1.4142)); q = on * np.maximum(F0(Mb, r) - lo, 0)
            if stay: e = np.array([float(Re)]); q = q + (1 - on) * max(float((F0(Mb, e) - Fb(Mb, e))[0]), 0.)
            return lo + q
        return F
    return fun
def score(f, Re, stay, w=0.05):
    G["fun"] = arm(Re, stay, w); li = []
    for e, env, sc, d in SET: a, b = L.L.parts(G["fun"]("max", f, e, sc), dlg=d); li.append(float(L.L.chi2(a + b + (L.SLI[env] if env else 0.))))
    k = float(G["rows"]("max", f, SET[0][0], SET[0][1], SET[0][2], SET[0][3])[3]); G["fun"] = fun0; return li, k
P("OVL1, how far out do the lenses want the law? Counted halos, nothing tuned. Information only; footings never pooled; kappa = 1/2, 5.41 and L* FITTED\nLines: isolated lenses (Li et al.) 30.58 in six halo set-ups, row G11a (KRR) 73.68 in its own set-up\nSet-ups: " + "; ".join(f"{i + 1} {n}" for i, n in enumerate(NAMES)) + "\n")
old = json.load(open(os.path.join(HERE, "ovl1_lens.json")))
for f in L.FEET:
    for Re, tag, nm in ((0, "no law", "R_end 0"), (1e5, "first equation", "R_end 100 Mpc")):
        li, k = score(f, Re, False); ref = [old[f"{n}|{f}|{tag}"] for n in NAMES]; d = max([abs(a - b[0]) for a, b in zip(li, ref)] + [abs(k - ref[0][3])]); ok = d < 0.01; BAD += [] if ok else [f"{f} {nm}"]; P(f"{'PASS' if ok else 'FAIL'} known answer [{f}] {nm} = {tag} of ovl1_lens.out: largest difference {d:.4f}")
RE = (50, 75, 100, 150, 200, 300, 500, 700, 1000, 1500, 3000)
for f in L.FEET:
    P("")
    for stay, nm in ((False, "(i) back to b + c beyond R_end"), (True, "(ii) the extra mass inside R_end stays")):
        n = []
        for Re in RE: li, k = score(f, Re, stay); p = sum(q <= 30.58 for q in li); n.append(p); RES[f"{f}|{'ii' if stay else 'i'}|{Re}"] = dict(li=li, KRR=k, passes=p); P(f"[{f}] {nm}, R_end {Re:4d} kpc: isolated lenses " + ", ".join(f"{q:.1f}" for q in li) + f" ({p} of 6 pass); G11a {k:.0f}")
        a = {m: next((RE[i] for i in range(len(RE)) if all(q >= m for q in n[i:])), None) for m in (3, 6)}; RES[f"{f}|{'ii' if stay else 'i'}|need"] = a; P(f"[{f}] {nm}: from which R_end on do all six pass: {a[6]} kpc; at least three: {a[3]} kpc")
    li, k = score(f, 500, False, 0.2); r5 = RES[f"{f}|i|500"]; P(f"[{f}] softer edge (20 per cent) at 500 kpc, (i): " + ", ".join(f"{q:.1f}" for q in li) + f"; G11a {k:.0f} (with 5 per cent: " + ", ".join(f"{q:.1f}" for q in r5["li"]) + f"; {r5['KRR']:.0f})")
P(f"\nknown answers failed: {BAD}"); json.dump(RES, open(os.path.join(HERE, "ovl1_where.json"), "w"), indent=0, default=float); open(os.path.join(HERE, "ovl1_where.out"), "w").write("\n".join(OUT) + "\n"); sys.exit(1 if BAD else 0)
