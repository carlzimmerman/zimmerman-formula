"""SMD2, step 2: the mended distances of every WALLABY disc in the lag tests. No rotation speed is read.
Rule: a distance measured from the disc's own stars, Cepheids or supernova if it is good to 0.30 mag; else (speed in the frame of the Local Group) / 68.4, the scale the judges of smd2_contest2.py give. Error 0.05 if measured (or the listed one if larger), 0.28 below 2000 km/s seen from the Sun, 0.14 beyond (the judges' own scatter).
nice python3 -W ignore -B smd2_table.py -> smd2_distances.csv      Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED"""
import sys; sys.dont_write_bytecode = True
from smd2_contest import *
SCALE = dict(lg=68.4, infall=73.3, map150=74.1); BY_HAND = {"WALLABY J130314-172514": (6.03, "TRGB", .10)}      # UGCA 320, Karachentsev and others 2017; only for the record, it is not read here (SPARC has it)
if __name__ == "__main__":
    F = Flow(); n, U, V, new = fields(); c = cf4(); u = M.unit(c["ra"], c["dec"]); sep = np.degrees(np.arccos(np.clip(U @ u.T, -1, 1))) * 60; d = {w: np.array(F(U, V, w)) * 100 / h for w, h in SCALE.items()}; w = csv.writer(open(os.path.join(H, "smd2_distances.csv"), "w")); w.writerow("name list v_sun D_table D_lg D_infall D_map150 D_measured kind error_mag D_used eD_used".split()); sh = []
    for i in range(len(n)):
        j = int(np.argmin(sep[i])); q = BY_HAND.get(n[i]) or ((c["D"][j], c["kind"][j], c["e"][j]) if sep[i, j] < 1. and c["e"][j] <= .30 else None); D = q[0] if q else d["lg"][i]; e = max(.05, .4605 * q[2]) if q else .28 if V[i] < 2000 else .14
        w.writerow([n[i], "SMD1" if new[i] else "store", "%.1f" % V[i], "%.4f" % (V[i] / 70)] + ["%.4f" % d[k][i] for k in ("lg", "infall", "map150")] + (["%.3f" % q[0], q[1], "%.2f" % q[2]] if q else ["", "", ""]) + ["%.4f" % D, "%.3f" % e]); sh.append(-.5 * math.log10(D / (V[i] / 70)))
    sh = np.array(sh)
    for lab, k in (("SMD1's", new), ("the ring store's", ~new)):
        for a, b in ((0, 1200), (1200, 2000), (2000, 99999)): q = k & (V >= a) & (V < b); print("%s discs, seen speed %d to %d: %d, shift of the miss, middle %+.3f, from %+.3f to %+.3f" % (lab, a, b, q.sum(), np.median(sh[q]), sh[q].min(), sh[q].max()))
