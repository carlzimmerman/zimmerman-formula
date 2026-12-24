"""LBG1 step 2: WLS1's stored sums per lens (lone star-forming galaxies, 45 to 300 kpc), calibrated and repaired by WLS1's own class, put into one small file. Prints counts only, no signal."""
import sys, os; H = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(H, "..", "..", "closure_2026_12_23", "WLS1_where_light_stops")); from wls1_lib import *
F = Field(reps=(("main", range(4), True),), forecasts=False); d = F.d; o = {}
for i, sk in enumerate(SKY): I, O, R = F.Q["main", sk]; k = d.lone.values[I]; o[f"I{i}"], o[f"O{i}"], o[f"R{i}"] = I[k], O[k].astype("f4"), R[k].astype("f4"); print(sk, k.sum(), O.shape, R.shape)
um = np.arange(9.4, 11.41, .02); np.savez(os.path.join(E_, "lbg1", "store.npz"), E=F.E.astype("f4"), row=d.row.values, z=d.z.values, lm=d.lm.values, ra=d.ra.values, old=d.old.values, strict=d.strict.values, um=um, uml=umlight(um), ED=ED, **o)
for ft in FT: np.save(os.path.join(E_, "lbg1", f"law_{ft}.npy"), lawlight(LG, ft))
print("LG", LG[0], LG[-1], len(LG), "A0", A0K)
