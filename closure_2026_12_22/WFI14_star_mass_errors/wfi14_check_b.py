"""WFI14 check (b) for the fresh sky with six draws of each program: is the 0.043 in the numbers of light galaxies a fault or the luck of two draws? python3 -W ignore -B wfi14_check_b.py -> wfi14_check_b.out. kappa = 1/2, 5.41 and L* are FITTED; adopts nothing."""
from wfi14_fit import *
O = []; P2 = lambda s: (print(s), O.append(s)); W10 = os.environ["WFI10_STORE"]; v = {}
for nm, ps in (("this program", [os.path.join(S14, "chk", f"box_fresh_0.0_{d}.npz") for d in range(1, 7)]), ("WFI10's", [os.path.join(W10 if d < 3 else os.path.join(S14, "orig"), f"box_fresh_0.0_{d}.npz") for d in range(1, 7)])):
    r = []
    for p in ps: Z = np.load(p); B = {k: Z[k] for k in Z.files}; s = speeds("fresh", B); r.append(np.r_[ONE(s, "P"), ONE(s, "M")])
    v[nm] = np.array(r)
a, b = v["this program"], v["WFI10's"]; d = a.mean(0) - b.mean(0); e = np.sqrt(a.var(0, ddof=1) / 6 + b.var(0, ddof=1) / 6)
P2(f"one draw's scatter: pull {f(b.std(0, ddof=1)[:3], 3)}, numbers {f(b.std(0, ddof=1)[3:], 3)}"); P2(f"six draws each, difference in ln: pull {f(d[:3], 3)} (+- {f(e[:3], 3)}), numbers {f(d[3:], 3)} (+- {f(e[3:], 3)}): {'PASS' if np.abs(d).max() < .03 else 'FAIL'} (line 0.03)")
s1 = a.std(0, ddof=1); P2("WFI10's draws all use one and the same set of star mass errors (the catalogue's own column); here every draw has new ones. Scatter of one set of errors: pull " + f(s1[:3], 3) + ", numbers " + f(s1[3:], 3)); z = (a.mean(0) - b.mean(0)) / np.sqrt(s1 ** 2 * (1 + 1 / 6)); P2("WFI10's one set against that scatter, in errors: pull " + f(z[:3], 1) + ", numbers " + f(z[3:], 1) + f"; chi-square {(z ** 2).sum():.1f} for 6"); P2("numbers of light galaxies, each of the six draws less WFI10's: " + f(a[:, 3] - b[:, 3].mean(), 3))
x, y = (np.load(q) for q in (os.path.join(S14, "own", "box_fresh_0.0_1.npz"), os.path.join(W10, "box_fresh_0.0_1.npz"))); P2(f"this program fed with the catalogue's own column instead of new errors: largest difference from WFI10's stored box, speeds {np.nanmax(np.abs(x['Y'] - y['Y'])):.1e}, numbers {np.nanmax(np.abs(x['N'] - y['N'])):.1e}")
open(os.path.join(HERE14, "wfi14_check_b.out"), "w").write("\n".join(O) + "\n")
