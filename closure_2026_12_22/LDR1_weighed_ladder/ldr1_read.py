#!/usr/bin/env python3
"""LDR1 joins the rows and prints the words. python3 -B ldr1_read.py -> ldr1.out, ldr1.json"""
import glob, json, os; import numpy as np; H = os.path.dirname(os.path.abspath(__file__)); D = {}; O = []; P = lambda s="": (print(s), O.append(s)); FT = ("canonical", "alt"); f2 = lambda v: " ".join(f"{x:6.2f}" for x in v)
for f in glob.glob(os.path.join(H, "tmp", "real", "*.json")): r = json.load(open(f)); D[r["row"]] = r
m = D["main"]; P("LDR1: lone red galaxies, what the law needs against what they hold, in star masses. kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing"); P("log star mass            10.3-10.6 10.6-10.9 10.9-11.1 11.1-11.3 11.3-11.5 11.5-11.8"); P(f"hosts {m['hosts']}, pairs {m['pairs']}, mean mass {np.round(m['lm'], 2).tolist()}"); P("companions' speed, km/s: " + "  ".join(f"{a:.0f}+-{b:.0f}" for a, b in m["kms"])); P("companions' stars C      " + f2([x[0] for x in m["C"]]))
for f in FT:
    r = m[f]; P(f"[{f}]"); P("  need N                 " + "  ".join(f"{a:.2f} [{l:.2f}, {h:.2f}]" for a, l, h in zip(r["N"], r["lo"], r["hi"]))); P("  stars weighed W        " + "  ".join(f"{a:.2f}+-{b:.2f}" for a, b in zip(r["W"], r["eW"]))); P("  held H = W + C + gas   " + f2(r["H"])); P("  left for gas R         " + "  ".join(f"{a:.2f}+-{b:.2f}" for a, b in zip(r["R"], r["eR"])) + "   " + ", ".join(r["bins1"])); P("  ordinary halos need    " + f2(r["NH"])); P(f"  slope b {r['b']:.2f} +- {r['sb']:.2f} (law 1, ordinary halos {r['bh']:.2f}); level a {r['a']:+.2f} +- {r['sa']:.2f}"); P(f"  chi-square, 6 numbers: law {r['chi'][0]:.1f} (p {r['chi'][2]:.3f}), ordinary halos {r['chi'][1]:.1f} (p {r['chi'][3]:.4f})"); P(f"  WORD 1 {r['word1']} | WORD 2 {r['word2']} | WORD 3 {r['word3']}")
P(); P("rows: need N (canonical); slope; words 1 | 2 | 3, canonical // alt"); FR = {(f, w): [] for f in FT for w in ("word1", "word2", "word3")}
for n in sorted(D, key=lambda x: (x != "main", "no word" in x, x)):
    r = D[n]
    if "canonical" not in r: P(f"  {n}: not all bins measured, hosts {r['hosts']}"); continue
    P(f"  {n:46s} N {f2(r['canonical']['N'])}  b {r['canonical']['b']:.2f}+-{r['canonical']['sb']:.2f} D {r['canonical']['chi'][0] - r['canonical']['chi'][1]:+6.1f} {r['canonical']['word1']} | {r['canonical']['word2']} | {r['canonical']['word3']} // b {r['alt']['b']:.2f} {r['alt']['word1']} | {r['alt']['word2']} | {r['alt']['word3']}")
    if "no word" not in n: [FR[(f, w)].append(n) for f in FT for w in ("word1", "word2", "word3") if r[f][w] != m[f][w]]
for f in FT: P(f"[{f}] " + "; ".join(f"{w}: {m[f][w]}" + (f" [FRAGILE: {', '.join(FR[(f, w)])}]" if FR[(f, w)] else " [no row changes it]") for w in ("word1", "word2", "word3")))
open(os.path.join(H, "ldr1.out"), "w").write("\n".join(O) + "\n"); json.dump(D, open(os.path.join(H, "ldr1.json"), "w"))
