"""WFI16: are there extra sources round the lenses that have companions? Sources over random points, light weighted by companions against every lens once; counts only, no shear. python3 -W ignore -B wfi16_sources.py -> wfi16_sources.out. kappa = 1/2, 5.41 and L* are FITTED; adopts nothing."""
from wfi16_checks import *; import wfi16_checks as CK
D, _ = skydata(); g = np.random.default_rng(1)
for a, nm in enumerate(("KiDS", "DECADE")):
    for c in range(3):
        k = cls(D, c, D["sky"] == a); q = lambda m: (m @ D["O"][k, 2]) / (m @ D["Rn"][k, 2]) * G7.NRD; lw = (D["num"] - D["b"])[k]; x, y = q(lw), q(np.ones(len(k))); e = np.std([(lambda n: q(lw * n) / q(1. * n))(np.bincount(g.integers(0, len(k), len(k)), minlength=len(k))) for _ in range(100)], 0); say(f"{nm} {NM[c]}: sources over random by ring to 300 kpc, every lens once {f3(y[:7])}; weighted by companions {f3(x[:7])}; ratio {f3((x / y)[:7])} +- {f3(e[:7])}")
open(os.path.join(ME, "wfi16_sources.out"), "w").write("\n".join(CK.OUT) + "\n")
