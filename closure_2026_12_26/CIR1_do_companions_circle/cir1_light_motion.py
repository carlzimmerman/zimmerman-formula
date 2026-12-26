"""CIR1, after the reading, no vote: what a big galaxy's own motion does to an older comparison of ours. WFI16 and WFI19 (closure_2026_12_22) set the pull that companions' speeds ask for against the pull that bent light shows, for lone galaxies in three classes of star mass, sky over simulated box (UniverseMachine).
Speeds are measured from the big galaxy, so its own motion adds to them: spread^2 = own^2 + companions^2. Two companions share the first part only. The share of pairs at right angles that move against each other, P, gives the common part of the spread, rho = sin(pi (1/2 - P)) for bell-shaped speeds.
Common motion of whole groups is in the box as well; what the box lacks is the difference. The pull from speeds, sky over box, is then too high by (1 - rho box) / (1 - rho sky), and light over motion too low by the same factor. python3 -B cir1_light_motion.py"""
from cir1 import *
from math import pi
T = table_a("wide"); U = np.vstack([np.load(os.path.join(S, "sky_um_%d.npz" % a))["wide"] for a in range(3)]); U = U[U[:, 6] == 0]; CL = ((10.6, 10.9), (10.9, 11.2), (11.2, 11.6)); g = np.random.default_rng(1)
rho = lambda p: np.sin(pi * (.5 - p)); out = []
for lo, hi in CL + ((10.6, 11.6),):
    k = (T[:, 1] >= 60) & (T[:, 1] < 120) & (T[:, 3] >= lo) & (T[:, 3] < hi); q = (U[:, 1] >= 60) & (U[:, 1] < 120) & (U[:, 3] >= lo) & (U[:, 3] < hi); a = share(T[:, 0], T[:, 5], T[:, 2] < 0, k)[:2]; b = share(U[:, 0], None, U[:, 2] < 0, q, nb=100)[:2]
    d = (1 - rho(g.normal(*b, 4000))) / (1 - rho(g.normal(*a, 4000))); f = (1 - rho(b[0])) / (1 - rho(a[0])); out.append((f, d.std())); print("star mass %.1f to %.1f: against at right angles, sky %.3f +- %.3f (%d pairs), box %.3f +- %.3f | common part of the spread squared: sky %.3f, box %.3f | light over motion rises by %.3f +- %.3f" % (lo, hi, *a, k.sum(), *b, rho(a[0]), rho(b[0]), f, d.std()), flush=True)
f, e = out[-1]; print("WFI16, sky over box: 0.67 +- 0.10 becomes %.2f +- %.2f; with WFI16's best shares of orphans 0.82 +- 0.12 becomes %.2f +- %.2f; WFI19, all causes, DESI's galaxies: 0.70 becomes %.2f" % (.67 * f, f * np.hypot(.10, .67 * e / f), .82 * f, f * np.hypot(.12, .82 * e / f), .70 * f)); print(END)
