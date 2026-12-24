"""How far do two judges agree? 100 rows drawn at random (second_judge_sample.txt), marked again by a judge who did not see the first marks. python3 -B agreement.py"""
import collections, glob, json
import numpy as np
A = {}; [A.update(json.load(open(p))) for p in sorted(glob.glob("marks/?.json"))]; B = json.load(open("second_judge.json")); C = json.load(open("marks/changes.json")); K = lambda v: v[0] in "FCN"
ids = [i for i in open("second_judge_sample.txt").read().split() if i in B]; a = np.array([K(A[i]) for i in ids]); b = np.array([K(B[i]) for i in ids]); e = np.array([K(C.get(i) or A[i]) for i in ids]); po = (a == b).mean(); pe = a.mean() * b.mean() + (1 - a.mean()) * (1 - b.mean())
print(f"{len(ids)} rows. Kept by the first judges {a.sum()}, by the second {b.sum()}; same answer (kept or not) {(a == b).sum()}; agreement beyond luck (Cohen's kappa, no relation to ours) {(po - pe) / (1 - pe):.2f}")
print(f"kept by the first, thrown out by the second {(a & ~b).sum()}; the other way round {(~a & b).sum()}. After merging with the record and the repeats {e.sum()} are kept, {(e & b).sum()} of them also by the second judge ({(e & b).sum() / e.sum():.0%})")
print("marks, first against second:", dict(collections.Counter((A[i][0], B[i][0]) for i in ids)))
print("kept in the end, but the second judge says:"); [print("  ", i, B[i][0], B[i][2][:150]) for i in ids if K(C.get(i) or A[i]) and not K(B[i])]
print("Adopts nothing. kappa = 1/2 FITTED; not theory closed.")
