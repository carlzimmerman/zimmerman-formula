#!/usr/bin/env python3
"""MAS3 D1 word: combines the per-k files (mas3_d1_k5.json, mas3_d1_k3.json) by MAS3_D1.md's rule: the two k agree ->
that word; they differ -> DEPENDS ON THE GUARD. Reads only; prints the per-N graded steps beside. Adopts nothing."""
import os, json
HERE = os.path.dirname(os.path.abspath(__file__))
W = {}
for k in (5, 3):
    J = json.load(open(os.path.join(HERE, f"mas3_d1_k{k}.json")))
    b = J["best"][str(k)]; W[k] = b["word"]
    steps = ", ".join(f"N {n} {J['graded'][f'{k}|{n}']['step']:+.4f}" + ("" if J["graded"][f"{k}|{n}"]["evaluable"] else " (NE)")
                      for n in (3, 4, 6, 8))
    s2 = f", 2->3 {b['step2']:+.4f} (A3 {b['A3']:.4f})" if "step2" in b else " (depth 3 not run)"
    print(f"k {k}: K3 {'PASS' if J['K3']['pass'] else 'FAIL'}; overall best N {b['N']}: step 1->2 {b['step1']:+.4f}{s2} -> {b['word']}")
    print(f"       per-N graded steps: {steps}")
word = W[5] if W[5] == W[3] else "DEPENDS ON THE GUARD"
print(f"\nD1 WORD: {word}  (k 5: {W[5]}; k 3: {W[3]}; line 0.64 on both lambda 0.1 steps)")
json.dump({"word": word, "k5": W[5], "k3": W[3]}, open(os.path.join(HERE, "mas3_d1_word.json"), "w"), indent=1)
