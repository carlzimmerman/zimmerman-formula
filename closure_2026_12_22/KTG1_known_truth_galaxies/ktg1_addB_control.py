"""KTG1 addendum B, after the fact: what is the settled control's real pull? The freer curves of addendum A on its whole ring. Carries no word.   python3 -B ktg1_addB_control.py DATA        kappa = 1/2, 5.41, L* FITTED; footings never pooled; adopts nothing."""
import sys, warnings
import numpy as np
import ktg1_core as C
warnings.simplefilter("ignore"); D = sys.argv[1]; src = open("ktg1_addA_after.py").read(); exec(src[src.index("def free("):src.index('if MODE == "kz":')])
S = C.load(D, "agama"); b = {a: S[a][S["old"]] for a in ("R", "z", "vR", "vp", "vz", "th")}; ts = C.tiltslope(b); L = []
for dr in (1., .5):
    k = np.abs(b["R"] - 8.2) < dr; c = {a: v[k] for a, v in b.items()}; q = (np.abs(c["z"]) > .5) & (np.abs(c["z"]) < 2); L.append(f"control, ring half-width {dr}: frozen curves {C.kz(c, ts):.1f}; freer curves, degree 2, 3, 4: " + " ".join(f"{free(c, None, ts, g):.1f}" for g in (2, 3, 4)) + f"; {k.sum()} stars, {np.mean(np.abs(c['vz'][q]) > 100):.1%} faster than 100 km/s up or down")
print("\n".join(L)); open("ktg1_addB_control.out", "w").write("\n".join(L) + "\n")
