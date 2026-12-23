"""WFI14, worked out after the reading of step 1 (post hoc, no word): (1) the part shared against weighed masses by quality of the weighing; (2) how far simulated central galaxies of one halo mass scatter in star mass on DESI's scale with each set of errors, against published totals. python3 -W ignore -B wfi14_after.py -> wfi14_after.out
kappa = 1/2, 5.41 and L* are FITTED; adopts nothing; "cold" means cold dark energy, never a particle."""
import os, sys; sys.dont_write_bytecode = True
from wfi14_masses import *; import wfi14_masses as M; from wfi14_box import noisy, SC
np.seterr(all="ignore"); o = dict(np.load(os.path.join(ST, "masses.npz"))); Z = np.load(os.path.join(ST, "shapes.npz")); L = {(c, q): (np.array([Z["A"][i, q], Z["B"][i, q], Z["B"][i, q]]), None, None) for i, c in enumerate((True, False)) for q in range(3)}
for ql in (1, 2, 3):
    s = np.nan_to_num(o["Jq"]) >= ql; P(f"weighings of quality {ql} and better:"); H = shared(o, L, sel=s); d = o["J"] - o["J2"]
    for c in H: e = np.std(np.clip((d - np.nanmedian(d))[s & np.isfinite(d) & ((o["red"] == 1) == c)], -.5, .5)) / 2 ** .5; P(f"    {'red' if c else 'blue'}: shared part {np.sqrt(max(H[c][0] ** 2 - e ** 2, 0)):.3f}, core {np.sqrt(max(np.exp(2 * H[c][4][0]) - e ** 2, 0)):.3f} (weighing's own {e:.3f})")
g = np.load(os.path.join(X, "wfi4", "um.npy"), mmap_mode="r"); T = np.load(os.path.join(ST, "true4.npy"))[:, 0]; quiet = np.log10(np.maximum(g["obs_sfr"], 1e-6)) - np.log10(g["obs_sm"]) < -11; c = g["upid"] == -1; mh = np.log10(g["m"].astype(float) / .678)
for t in ("true mass, no error", "as it is (0.082 on its own scale)", "LOW", "MID", "HIGH"):
    from wfi14_box import scale; x = scale("G0.001")(T) if t.startswith("true") else np.interp(np.log10(g["obs_sm"].astype(float)), *SC) if t.startswith("as") else noisy(T, quiet, t, 3)
    P(f"scatter in star mass (DESI's scale) of central galaxies in halos of log mass 12.4 to 12.6, 12.9 to 13.1, 13.4 to 13.6, slope taken off: {t}: " + ", ".join(f"{np.std(np.clip(x[k] - np.polyval(np.polyfit(mh[k], x[k], 1), mh[k]), -1, 1)):.3f}" for k in [c & (mh > a) & (mh < b) for a, b in ((12.4, 12.6), (12.9, 13.1), (13.4, 13.6))]))
open(os.path.join(HERE, "wfi14_after.out"), "w").write("\n".join(OUT) + "\n")
