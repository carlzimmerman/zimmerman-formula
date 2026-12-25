import twin_common as t, numpy as np, json
D = t.load_dwarfs(); C, miss = t.load_clusters()
print("dwarfs", len(D), "clusters", len(C), "clusters with 15+ stars not matched:", miss)
print("dwarfs with no ellipticity (taken round):", [q["name"] for q in D if q["noell"]])
print(f"room full {t.room(t.FULL):.4f} = x{np.exp(t.room(t.FULL)):.3f}; half {t.room(t.HALF):.4f} = x{np.exp(t.room(t.HALF)):.3f}")
print("\nDWARFS  name M_V logM r[pc] R[kpc] S err_ln")
for q in sorted(D, key=lambda q: q["M"]): print(f"{q['name']:18s} {q['MV']:7.2f} {np.log10(q['M']):6.2f} {q['r']:8.1f} {q['R']:7.1f} {q['S']:6.2f} {q['e']:.3f}")
print("\nCLUSTERS name logM r[pc] R[kpc] S err_ln N  (all; the 40 lightest-pull first by S)")
for q in sorted(C, key=lambda q: q["S"]): print(f"{q['name']:14s} {np.log10(q['M']):6.2f} {q['r']:7.2f} {q['R']:7.1f} {q['S']:6.2f} {q['e']:.3f} {q['N']:6.0f}")
