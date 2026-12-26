"""SMD2, step 1c: which discs of the lag tests have a measured distance of their own that does not lean on speeds? Position match with Cosmicflows-4 (on disk). No rotation speed is read.
nice python3 -W ignore -B smd2_own.py      Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED"""
import sys; sys.dont_write_bytecode = True
from smd2_contest import *
F = Flow(); n, U, V, new = fields(); c = cf4(); u = M.unit(c["ra"], c["dec"]); sep = np.degrees(np.arccos(np.clip(U @ u.T, -1, 1))) * 60
print("name set v_sun D_table(sun/70) D_lg/68 D_infall/72 D_map150/69 | measured kind error_mag sep_arcmin")
for i in range(len(n)):
    j = int(np.argmin(sep[i])); d = [float(F(U[i:i + 1], V[i:i + 1], w)[0]) * 100 / h for w, h in (("lg", 68.), ("infall", 72.), ("map150", 69.))]
    if sep[i, j] < 1.: print(n[i][8:], "new" if new[i] else "old", "%.0f %.1f %.1f %.1f %.1f | %.2f %s %.2f %.2f" % (V[i], V[i] / 70, *d, c["D"][j], c["kind"][j], c["e"][j], sep[i, j]))
