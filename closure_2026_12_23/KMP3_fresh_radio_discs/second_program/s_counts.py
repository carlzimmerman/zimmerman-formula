"""Step 1: counts only. No miss is looked at."""
from s_lib import *
d = discs(); t = big(); D = d.D.values; st = d.set.values
N = crowd(d, t, D); near = crowd(d, t, D-25); far = crowd(d, t, D+25); L = lone(d, t)
y = crowdedness(N, D, st)
okn, okf = D-25 >= 13, D+25 <= 132      # the 8 Mpc ball must lie inside 5 to 140
np.savez(HERE/"s_counts.npz", N=N, near=near, far=far, lone=L, y=y, yn=crowdedness(near, D-25, st, okn), yf=crowdedness(far, D+25, st, okf),
         okn=okn, okf=okf, cube=cubes(d.ra, d.dec, D))
print("big galaxies kept:", len(t)); print("apex check, ra dec:", np.degrees(np.arctan2(*apex()[[1, 0]])) % 360, np.degrees(np.arcsin(apex()[2])))
P = physics(d, A0["canonical"]); print("largest gap between my mb, x and the listed ones:", abs(P["mb"]-d.mb).max(), abs(P["x"]-d.x).max())
for s in SETS:
    i = st == s; side = (d.dec.values[i] > 32.375).sum()
    print(f"{s:5s} discs {i.sum()}  LONE {(L&i).sum()}  north of 32.375 {side}  N median {np.median(N[i]):.0f} mean {N[i].mean():.2f} zero {np.mean(N[i]==0):.3f}  y mean {y[i].mean():.3f} spread {y[i].std():.3f}  S mean {P['S'][i].mean():.3f}  steps {np.bincount(step(P['mb'][i]),minlength=10)}")
print("total", len(d), "LONE", L.sum(), " cubes", len(np.unique(cubes(d.ra, d.dec, D))))
