#!/usr/bin/env python3
"""LDR1 addendum A4, the page: what a right sky area does to every number that rests on simulated halos in LDR1 and LDR2. python3 -B ldr1_a4_read.py -> ldr1_a4.out, ldr1_a4.json. kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing."""
import json, os; import numpy as np; L1 = os.path.dirname(os.path.abspath(__file__)); L2 = os.path.join(os.path.dirname(L1), "LDR2_central_speed_fresh_sky"); T = os.path.join(L1, "tmp"); O = []; P = lambda s="": (print(s), O.append(s)); FT = ("canonical", "alt"); f2 = lambda v: " ".join(f"{x:6.2f}" for x in v); J = lambda *p: json.load(open(os.path.join(*p))); D = lambda a: os.path.join(T, f"a4_{a}"); AR = ("3833", "3000", "2650"); out = {}; CL = ("slow", "middle", "fast")
P(__doc__.split("python3")[0]); P("CONTROL, old area again: "); old, new = J(L1, "ldr1.json"), J(D("3833"), "ldr1.json"); bad = [r for r in old if old[r] != new.get(r)]; P(f"  frozen rows that come back exactly: {len(old) - len(bad)} of {len(old)}" + (f"; not: {bad}" if bad else "")); worst = max([abs(np.log(np.array(old[r][f]["N"]) / new[r][f]["N"])).max() for r in bad for f in FT if f in old[r]] or [0.]); P(f"  largest change of a need among the others, in ln: {worst:.1e}"); P(f"  simulated ladder the same: {J(T, 'rival.json') == J(D('3833'), 'rival.json')}")
P(); P("LDR1, frozen ladder. log star mass 10.3-10.6 10.6-10.9 10.9-11.1 11.1-11.3 11.3-11.5 11.5-11.8")
for f in FT:
    P(f"[{f}] real need N               {f2(old['main'][f]['N'])}")
    for a in AR:
        R = J(D(a), "ldr1.json"); m = R["main"][f]; nm = [r for r in R if "no word" not in r and f in R[r]]; ch = {w: [r for r in nm if R[r][f][w] != m[w]] for w in ("word1", "word2", "word3")}; out[f"{f}|{a}"] = dict(NH=m["NH"], chi=m["chi"], bh=m["bh"], words=[m["word1"], m["word2"], m["word3"]], changes=ch)
        P(f"   area {a}: halos need        {f2(m['NH'])}   slope {m['bh']:.2f} | chi-square for 6: law {m['chi'][0]:.1f} (p {m['chi'][2]:.4f}), halos {m['chi'][1]:.1f} (p {m['chi'][3]:.4f}) | {m['word1']} | {m['word2']} | {m['word3']}"); P("      word 3 in the rows: " + "; ".join(f"{w} {sum(R[r][f]['word3'] == w for r in nm)}" for w in sorted({R[r][f]['word3'] for r in nm})) + (f". Differs: {', '.join(ch['word3'])}" if ch["word3"] else "")); P(f"      word 2 differs in: {', '.join(ch['word2']) or 'none'}; law less halos in chi-square, per row: " + ", ".join(f"{r} {R[r][f]['chi'][0] - R[r][f]['chi'][1]:+.0f}" for r in nm))
P(); P("LDR1 addendum A3, chosen and weighted alike (post hoc)")
for a in AR:
    A = J(L1, "ldr1_fair.json") if a == "3833" else J(D(a), "ldr1_fair.json"); P(f"   area {a}: {A['word']}"); out[f"A3|{a}"] = A["word"]
    for w in ("hosts", "pairs"):
        for f in FT:
            for t, l in (("fit", "as is"), ("fitnoveto", "no 300 kpc rule"), ("fit_n0.1", "0.1 dex more noise"), ("fit_n0.2", "0.2 dex more noise")): x = A[f"{w}|{f}|{t}"]; P(f"      {w} [{f}] {l:19s} N {f2(x['N'])}  law {x['chi'][0]:5.1f} (p {x['chi'][2]:.4f})  halos {x['chi'][1]:5.1f} (p {x['chi'][3]:.4f})  {x['word']}")
P(); P("LDR2, simulated halos in the shares of the real classes: q slow / middle / fast"); rl = {f: J(L2, "tmp", "real", f"fresh_{f}_main.json") for f in FT}
for f in FT: P(f"[{f}] real, fresh sky: " + " / ".join(f"{rl[f][c]['q'][0]:.2f}" for c in CL) + f"   fast over slow {rl[f]['fast']['q'][0] / rl[f]['slow']['q'][0]:.1f}")
for sd, l in (("_sdss", "SDSS depth"), ("", "DESI depth")):
    for f, h in (("canonical", "sorted"), ("canonical", "noisy"), ("canonical", "blind"), ("alt", "sorted")):
        for a in AR:
            x = J(os.path.join(L2, "tmp") if a == "3833" else D(a), f"halos_{f}_{h}{sd}.json"); q = np.array([x[c]["q"] for c in CL]); r = np.array([rl[f][c]["q"][0] for c in CL]); e = np.array([np.hypot(rl[f][c]["q"][1], x[c]["e"]) for c in CL]); y = np.log(q / r); w = 1 / e ** 2; m = (w * y).sum() / w.sum(); out[f"halos|{f}|{h}{sd}|{a}"] = dict(q=q.tolist(), over=float(np.exp(m)), e=float(w.sum() ** -.5), chi=float((w * (y - m) ** 2).sum()), chi0=float((w * y * y).sum()))
            P(f"   {l}, {f}, {h:6s} area {a}: " + " / ".join(f"{v:.2f}" for v in q) + f"   fast over slow {q[2] / q[0]:.1f}   over real {np.exp(m):.2f} +- {np.exp(m) * w.sum() ** -.5:.2f}; chi-square for 3 with no freedom {(w * y * y).sum():.0f}, for 2 with a free level {(w * (y - m) ** 2).sum():.1f}")
P(); P("LDR2, ever lonelier (DESI depth): q slow / middle / fast")
for i in ("0.5", "0.7", "1.0"):
    r = J(L2, "tmp", f"lone_canonical_both{i}.json"); P(f"   no neighbour within {i} dex, real        " + " / ".join(f"{r[c]['q']:.2f}" for c in CL))
    for a in AR:
        for h in ("sorted", "noisy"): x = J(os.path.join(L2, "tmp") if a == "3833" else D(a), f"sl_{i}_{h}.json"); P(f"      area {a}, {h:6s}                      " + " / ".join(f"{x[c]['q']:.2f}" for c in CL))
P(); P("LDR2, ever lonelier, by star mass 10.6-10.9, 10.9-11.1, 11.1-11.3, 11.3-11.8")
for i in ("0.5", "0.7", "1.0"):
    for f in FT:
        for a in AR:
            r, s = J(L2, "tmp", f"ls_{i}_real.json"), J(os.path.join(L2, "tmp") if a == "3833" else D(a), f"ls_{i}_sim.json"); y, e, z, ez = [np.array([x[k] for x in o[f]]) for o in (r, s) for k in ("l", "e")]; w = 1 / e ** 2; m = (w * y).sum() / w.sum(); d = y - z; wd = 1 / (e ** 2 + ez ** 2); md = (wd * d).sum() / wd.sum(); out[f"lonesize|{i}|{f}|{a}"] = dict(sim=np.exp(z).tolist(), chi0=float((wd * d * d).sum()), level=float(np.exp(md)), chi=float((wd * (d - md) ** 2).sum()), one=float(np.exp(m)), chi1=float((w * (y - m) ** 2).sum()), chilaw=float((w * y * y).sum()))
            P(f"   within {i} dex [{f}] area {a}: real {f2(np.exp(y))} | halos {f2(np.exp(z))} | chi-square for 4 with no freedom: law {(w * y * y).sum():.1f}, halos {(wd * d * d).sum():.1f}; for 3 with one free level: law {(w * (y - m) ** 2).sum():.1f} (at {np.exp(m):.2f}), halos {(wd * (d - md) ** 2).sum():.1f} (real over halos {np.exp(md):.2f})")
open(os.path.join(L1, "ldr1_a4.out"), "w").write("\n".join(O) + "\n"); json.dump(out, open(os.path.join(L1, "ldr1_a4.json"), "w"))
