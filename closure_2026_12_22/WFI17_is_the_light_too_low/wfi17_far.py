"""WFI17, a row of the criteria: far source bins alone (KiDS 5 and 6, DECADE 4; and KiDS 4 to 6, DECADE 3 and 4) against all.
python3 -W ignore -B wfi17_far.py -> wfi17_far.out, .json"""
from wfi17_bins import *; HERE = os.path.dirname(os.path.abspath(__file__)); S = [Survey("kids"), Survey("new")]; A = [s.amps() for s in S]; f0 = fit(S, A, 0); L = []
for lab, cut in (("KiDS 4 to 6, DECADE 3 and 4", (3, 2)), ("KiDS 5 and 6, DECADE 4", (4, 3))):
    keep = [s.cells for s in S]; B = []
    for s, a, c in zip(S, A, cut): i = [k for k, ce in enumerate(s.cells) if ce["b"] >= c]; B.append(a[i]); s.cells = [s.cells[k] for k in i]
    f = fit(S, B, 0)
    for s, k in zip(S, keep): s.cells = k
    e = math.sqrt(max(f["e"] ** 2 - f0["e"] ** 2, 0)); L.append(dict(lab=lab, ratio=f["f0"] / f0["f0"], e=e / f0["f0"], byclass=(f["f"] / f0["f"]).tolist(), f=f["f0"], ef=f["e"])); print(f"{lab}: {f['f0']:.3f} +- {f['e']:.3f} against all bins {f0['f0']:.3f} +- {f0['e']:.3f}: ratio {L[-1]['ratio']:.3f} +- {L[-1]['e']:.3f}; by class {np.round(f['f'], 2)} against {np.round(f0['f'], 2)}"); OUT.append(L[-1])
json.dump(L[0], open(os.path.join(HERE, "wfi17_far.json"), "w"), indent=0); open(os.path.join(HERE, "wfi17_far.out"), "w").write("\n".join(json.dumps(x) for x in L) + "\n")
