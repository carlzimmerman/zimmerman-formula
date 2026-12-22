#!/usr/bin/env python3
"""TTG1, gate G2 run for this action (DEPARTURES.md D8): wide binaries with the Galaxy's ORDINARY pull as the outside field, because the law and its key read ordinary matter only.
    TTG1_SCRATCH=... python3 -B ttg1_g2.py <canonical|alt> [MUTATE]  -> ttg1_g2_<foot>[_MUTATE].out, .json      (about 3 GB; MUTATE: the total pull 1.90e-10 put back; the word must change, exit 1)
Estimator, populations, bins and band: the record's own, through SHO31's reviewed copy (read, not changed; its output folder is redirected to scratch). Information only; footings never pooled. kappa = 1/2, 5.41 and L* FITTED."""
import os, sys, math, json
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); SCR = os.environ["TTG1_SCRATCH"]; REC = os.path.join(HERE, "../../closure_2026_12_21/SHO_shutoff_swing/SHO31_review_model_a"); F = sys.argv[1]; MUT = "MUTATE" in sys.argv
src = open(os.path.join(REC, "sho31_g2.py")).read(); g = {"__name__": "rec", "__file__": os.path.abspath(os.path.join(REC, "sho31_g2.py"))}; sys.argv = ["x", F]; exec(compile(src[:src.index('L={"canonical":6.978')], "sho31_g2.py", "exec"), g); g["HERE"] = SCR; g["TAG"] = f"ttg1_{F}{'_MUTATE' if MUT else ''}"
import numpy as np
run, own, A0, BAND, P, OUT = g["run"], g["own"], g["A0"], g["BAND"], g["P"], g["OUT"]; BAD = list(g["FAILS"]); LEN = {"canonical": 6.978, "alt": 7.234}[F]; REC_ = {"canonical": (12.404, 1.1631, 1.1670), "alt": (13.279, 1.2194, 1.1972)}[F]; t = {"canonical": "can", "alt": "alt"}[F]; MW = (1.262, 1.332, 1.401, 1.471, 1.541)
def check(n, ok, m):
    P(f"{'PASS' if ok else 'FAIL'} {n}: {m}")
    if not ok: BAD.append(n)
total = lambda b: (lambda y: A0 * (y / 2 + math.sqrt(y * y / 4 + y)))(b * 1e-10 / A0)                       # the total pull whose ordinary part is b; the record's program turns it back into b
inside = lambda r: BAND[0] <= np.mean(r["S4"]) <= BAND[1] and BAND[0] <= np.mean(r["EXT"]) <= BAND[1] and r["chi2"] <= 14.067
P(f"TTG1 G2 [{F}]{' MUTATE (the total pull 1.90e-10 put back)' if MUT else ''}: band {BAND[0]} to {BAND[1]}, bins line 14.067; * = inside. Outside field: the Galaxy's ordinary pull in the record's five Milky Way models. Information only; kappa = 1/2 FITTED"); s = ("S4", "EXT")
r = run("the record's own case", LEN, 1.9e-10, sets=s); check("known_answer", abs(r["chi2"] - REC_[0]) < 0.02 and abs(np.mean(r["S4"]) - REC_[1]) < 0.0013 and abs(np.mean(r["EXT"]) - REC_[2]) < 0.0013, f"SHO31's case returned: {np.mean(r['S4']):.4f}, {np.mean(r['EXT']):.4f}, bins {r['chi2']:.2f} (record {REC_})"); RES = {}
for b in MW:
    e = 1.9e-10 if MUT else total(b); q = run(f"ordinary pull {b:.3f}e-10", LEN, e, sets=s if MUT else s + ("N310001", "N310002")); RES[b] = dict(S4=float(np.mean(q["S4"])), EXT=float(np.mean(q["EXT"])), chi2=q["chi2"], total=e, inside=bool(inside(q)), all=q.get("all"))
n = sum(v["inside"] for v in RES.values()); w = "PASS" if n == 5 else "FAILS" if n == 0 else "NOT DECIDED"
P(f"\n[{F}] at the frozen length {LEN} kAU: both settings and the bins inside in {n} of the five Milky Way models ({', '.join(f'{b}' for b in MW if RES[b]['inside']) or 'none'}); central model (1.401): {RES[1.401]['S4']:.4f} and {RES[1.401]['EXT']:.4f} -> G2 {w}"); L_ = {}
if not MUT:
    P("\nBeside the word: near lengths that would pass G2 (both settings, bins), Q2 and Saturn together, by model"); XL = np.array([5.5, 6.0, 6.5, 7.0, 7.5, 8.0])
    for b in MW:
        e = total(b); q = [run(f"  length {l}, ordinary {b:.3f}", l, e, sets=s) for l in XL]; y = np.linspace(5.5, 8.0, 501); f = lambda k: np.polyval(np.polyfit(XL, [np.mean(v[k]) for v in q], 2), y); S4, EX = f("S4"), f("EXT"); c = np.polyval(np.polyfit(XL, [v["chi2"] for v in q], 2), y); so = [own.solar(t, l, e, "actual") for l in XL]; sat = np.interp(y, XL, [v["Saturn"] for v in so]); q2 = np.interp(y, XL, [v["Q2"] for v in so]) / 5.2e-27
        bi = (S4 >= BAND[0]) & (S4 <= BAND[1]) & (EX >= BAND[0]) & (EX <= BAND[1]) & (c <= 14.067); al = bi & (sat <= 1) & (q2 <= 1); sp = lambda m: f"{y[m].min():.2f} to {y[m].max():.2f}" if m.any() else "none"; L_[b] = [float(y[al].min()), float(y[al].max())] if al.any() else None; P(f"   [{F}] ordinary pull {b:.3f}e-10 (total by the law alone {e * 1e10:.3f}): binaries {sp(bi)} kAU; with Saturn and Q2 {sp(al)} kAU (Saturn's line sets at least {y[sat <= 1].min():.2f})")
if MUT: check("word_unchanged", w != "PASS", f"with the total pull put back the word reads {w}")
P(f"checks failed: {BAD}"); m = "_MUTATE" if MUT else ""; json.dump(dict(word=w, models=RES, lengths=L_), open(os.path.join(HERE, f"ttg1_g2_{F}{m}.json"), "w"), indent=1); open(os.path.join(HERE, f"ttg1_g2_{F}{m}.out"), "w").write("\n".join(OUT) + "\n"); sys.exit(1 if BAD else 0)
