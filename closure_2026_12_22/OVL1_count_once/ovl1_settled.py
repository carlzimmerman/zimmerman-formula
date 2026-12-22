#!/usr/bin/env python3
"""OVL1, fourth version: the first field energy fed by settled ordinary matter alone (stars and cold gas); thin gas is counted with cold dark energy (FROZEN_CRITERIA_LIGHT.md section 11). Everything but the shear, which is in ovl1_light.py (runs g1, g2, g4).
    nice -n 5 python3 -W ignore -B ovl1_settled.py [MUTATE] -> ovl1_settled[_MUTATE].out, .json
Share of settled matter in the web f_s = 0.0035 / 0.315 (Fukugita and Peebles 2004). Range term n 2, xi 1000. T3, T4, T5, T8, T9 with the lane's own solvers and lines (ovl1_reach.py, library part); T4 also with the share doubled and times four.
Then, information only: the isolated lenses if the web pulls on the galaxy with e, the law ending where law(b) = e (lens code of ovl1_where.py).
The rule that thin gas does not count is by hand. MUTATE: all ordinary matter counts (1 / 6.41); T4 must fail, exit 1. kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, json, math, io, contextlib
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); sys.dont_write_bytecode = True; MUT = "MUTATE" in sys.argv[1:]; sys.argv = [sys.argv[0]]; OUT, RES, BAD = [], {}, []
import numpy as np
def P(s=""): print(s, flush=True); OUT.append(str(s))
s = open(os.path.join(HERE, "ovl1_reach.py")).read(); G = {"__file__": os.path.join(HERE, "ovl1_reach.py"), "__name__": "lib"}
with contextlib.redirect_stdout(io.StringIO()): exec(compile(s[:s.index('P(f"OVL1 third version')], "ovl1_reach.py", "exec"), G)
Round, M200, t3, A0 = (G[k] for k in ("Round", "M200", "t3", "A0")); FS = 0.0035 / 0.315; XI, N = 1000.0, 2
def t4(f, share):
    s = open(os.path.join(HERE, "ovl1_growth.py")).read(); i, j, k = (s.index(q) for q in ('P("\\n== 1. The solver against known answers")', 'P("\\n== 2. Response tables")', 'if TAG:\n    P("\\n== 4.')); s = s[:i] + s[j:k]
    for a, b in (("NL = (2,) if TAG else (8, 10)", "NL = (2,)"), ("Om, h, fb = 0.315, 0.674, 1 / 6.41", f"Om, h, fb = 0.315, 0.674, {share!r}"), ('A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}; XI', 'A0 = {"%s": %s}; XI' % (f, A0[f]))): assert s.count(a) == 1, a; s = s.replace(a, b)
    g = {"__file__": os.path.join(HERE, "ovl1_growth.py"), "__name__": "lib"}
    with contextlib.redirect_stdout(io.StringIO()): exec(compile(s, "ovl1_growth.py", "exec"), g)
    return g["RES"]["T4"][f"{f}|2"]
P(f"OVL1 fourth version, only settled ordinary matter feeds the law{' MUTATE (all ordinary matter counts)' if MUT else ''}. Information only; footings never pooled; kappa = 1/2, 5.41 and L* FITTED; the rule about thin gas is by hand\nLines: T3 0.5 per cent; T4 total matter 2 per cent (k 0.05, 0.2), gas 5 per cent (k 3, z 3); T5 0.90 to 1.10 out to 0.5 Mpc; T8 0.90; T9 0.667\nShare of settled matter in the web {FS:.4f}: well mixed matter is left to Newton where the pull is at least {FS / (1 - FS):.4f} a0; with all ordinary matter counted (0.156) that would be {1 / 5.41:.3f} a0\n")
for f in A0:
    d3 = t3(XI, N); w = Round(f, N, 0.2, 1e11, 2e-3, M200(1e11), xi=XI).solve(); a = [w.at(q) for q in (0.03, 0.1, 0.2, 0.3, 0.5)]; w = Round(f, N, 0.2, 1e10, 2e-3, M200(1e10), xi=XI).solve(); a10 = [w.at(q) for q in (0.05, 0.1, 0.2, 0.3, 0.5, 1.0)]; t8 = Round(f, N, 2.5, 1e10, 2e-3, xi=XI).solve().at(0.01, "extra")
    t9 = max(Round(f, N, z, M, c, q, xi=XI).solve().crit() for M, c, z in ((1e11, 2e-3, 0.0), (1e11, 2e-3, 2.5), (1e14, 0.1, 1.0), (1e14, 0.1, 2.5)) for q in (0.0, M200(M) if M < 1e13 else 6.41 * M)); G4 = {m: t4(f, (1 / 6.41 if MUT else FS) * m) for m in ((1,) if MUT else (1, 2, 4))}; g = G4[1]; tb = g["table"]; rest = tb["3.0|3"][2]
    ok = dict(T3=abs(d3) < 0.5, T4=bool(g["ok"]) and abs(rest) < 5, T5=min(a) >= 0.9 and max(a) <= 1.1, T8=t8 >= 0.9, T9=t9 < 2 / 3); miss = [k for k, v in ok.items() if not v]; BAD += miss; RES[f] = dict(T3=d3, T4={str(k): v for k, v in G4.items()}, T5=a, T8=t8, T9=t9, small=a10, missed=miss)
    P(f"[{f}] n 2, xi 1000: T3 {d3:+.1e} per cent; T4 largest total {g['total']:.3f} per cent, gas line k 3 z 3: settled {g['gas']:+.3f}, everything else {rest:+.3f} per cent; T5 at 0.03 / 0.1 / 0.2 / 0.3 / 0.5 Mpc " + " / ".join(f"{q:.3f}" for q in a) + f"; T8 {t8:.3f}; T9 {t9:.3f} -> " + ("all five met" if not miss else "missed: " + ", ".join(miss)))
    P(f"      growth over standard today, per cent: " + "; ".join(f"k {k}: total {tb[f'{k}|0'][0]:+.2f}, settled {tb[f'{k}|0'][1]:+.1f}, everything else {tb[f'{k}|0'][2]:+.2f}" for k in (0.05, 0.2, 1.0, 3.0)) + "; round 1e10 Msun alone, total pull over the rule at 0.05 / 0.1 / 0.2 / 0.3 / 0.5 / 1 Mpc: " + " / ".join(f"{q:.2f}" for q in a10))
    for m in list(G4)[1:]: P(f"      share times {m}: T4 largest total {G4[m]['total']:.3f}, gas line {G4[m]['gas']:+.3f} -> {'meets' if G4[m]['ok'] else 'FAILS'}; settled matter today k 0.2 {G4[m]['table']['0.2|0'][1]:+.1f}, k 1 {G4[m]['table']['1.0|0'][1]:+.1f} per cent")
if not MUT:
    s = open(os.path.join(HERE, "ovl1_where.py")).read(); W = {"__file__": os.path.join(HERE, "ovl1_where.py"), "__name__": "lib"}
    with contextlib.redirect_stdout(io.StringIO()): exec(compile(s[:s.index('P("OVL1, how far out')], "ovl1_where.py", "exec"), W)
    P("\nThe outside pull, information only: isolated lenses (line 30.58) if the web pulls on the galaxy with e and the law ends where law(b) = e, reading (i); set-ups as in ovl1_where.out")
    for f in A0:
        a0 = float(A0[f])
        for e in (0.0, 0.004, 0.008, 0.016):
            Re = (lambda Mb: 1e5) if e == 0 else (lambda Mb: math.sqrt(6.6743e-11 * 1.98847e30 * Mb * (1 + e) / a0) / e / 3.0856775814913673e19); base = W["arm"]
            def fun(a, f_, edge, scat, z=W["L"].ZL): return (lambda Mb, r: base(Re(float(Mb)), False)(a, f_, edge, scat, z)(Mb, r))
            W["G"]["fun"] = fun; li = []
            for ed, env, sc, d in W["SET"]: q1, q2 = W["L"].L.parts(fun("max", f, ed, sc), dlg=d); li.append(float(W["L"].L.chi2(q1 + q2 + (W["L"].SLI[env] if env else 0.))))
            k = float(W["G"]["rows"]("max", f, *W["SET"][0])[3]); W["G"]["fun"] = W["fun0"]; RES[f].setdefault("outside", {})[str(e)] = dict(li=li, KRR=k); P(f"[{f}] e {e:.3f} a0 (law ends at " + ("no radius" if e == 0 else f"{Re(1e10):.0f} kpc round 1e10, {Re(1e11):.0f} kpc round 1e11 Msun") + "): " + ", ".join(f"{q:.1f}" for q in li) + f" ({sum(q <= 30.58 for q in li)} of 6 pass); G11a {k:.0f}")
P(f"\nlines missed: {BAD}"); s = "_MUTATE" if MUT else ""; json.dump(RES, open(os.path.join(HERE, f"ovl1_settled{s}.json"), "w"), indent=0, default=float); open(os.path.join(HERE, f"ovl1_settled{s}.out"), "w").write("\n".join(OUT) + "\n"); sys.exit(1 if BAD else 0)
