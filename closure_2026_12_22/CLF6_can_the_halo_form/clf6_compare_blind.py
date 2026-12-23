"""CLF6 control 7: main program against the blind second program, M_b 2e10, four cells. First as frozen (D within 0.05, same cell words), then with the blind program's own choices put into the main program: a disc-like enclosed mass and the background's constant term. python3 -B clf6_compare_blind.py -> .out"""
import re, sys
from clf6_grid import *; from clf6_grade import score, settles
L = []; P = lambda s: (L.append(s), print(s, flush=True)); M = 2e10; ok = True
B = {(f, m): [float(x) for x in re.findall(r"[+-]\d\.\d+", l)][:8] for l in open(os.path.join(HERE, "blind", "RESULT_BLIND.md")) for f in A0 for m in MU0 if l.startswith(f"| {f} {m:g} |")}
fm = lambda q: " ".join(f"{x:+.2f}" for x in q); a1, a2 = [], []
for (f, m), b in B.items():
    b = np.array(b); z = np.load(os.path.join(OUT, f"main_{M:.0e}_{f}_{m:g}.npz")); R, D_, sw = score(z, M, f, float(z["edge"])); a1.append(D_ - b); s = setup(M, f, m, "term", Re=float(z["edge"]), jset=np.array(JS), body=2, lam=True); D2, sw2 = run(s, R); a2.append(D2 - b)
    P(f"{f} {m:g}: main {fm(D_)} (swing {sw.max():.2f}); blind {fm(b)}; largest difference {np.abs(D_-b).max():.3f}, mean {np.abs(D_-b).mean():.3f}; both miss: {not settles(D_, sw) and np.abs(b).max() > .1}"); P(f"      with the blind program's choices {fm(D2)} (swing {sw2.max():.2f}); largest difference {np.abs(D2-b).max():.3f}, mean {np.abs(D2-b).mean():.3f}")
for n, a in (("as frozen", a1), ("with its choices", a2)): a = np.abs(np.array(a)); P(f"{'PASS' if a.max() <= .05 else 'MISSED'} {n}: D within 0.05 at {int((a <= .05).sum())} of {a.size} radii, largest {a.max():.3f}, mean {a.mean():.3f}")
open(os.path.join(HERE, "clf6_compare_blind.out"), "w").write("\n".join(L) + "\n")
