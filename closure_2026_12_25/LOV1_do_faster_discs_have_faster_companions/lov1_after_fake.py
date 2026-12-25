"""LOV1, AFTER THE FACT (no vote): if companions' gas at the beam's edge widened the disc's line only when the companion moves fast, how large a false slope b would a given MEAN widening make? python3 -B lov1_after_fake.py
Companions' speeds drawn from a bell curve that knows nothing of the disc; the faster half widens the line. Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import numpy as np
r = np.random.default_rng(1); n = 2_000_000; x = r.normal(size=n); out = []
for sd in (.040, .045):          # spread of the leftover as weighted in the fit
    z = r.normal(size=n) * sd
    for d in (.005, .01, .03): y = z + d * (abs(x) > .674); y -= y.mean(); out.append("leftover spread %.3f dex: mean widening %.4f dex makes b = %+.2f" % (sd, d / 2, (y * (x * x - 1)).mean() / (2 * np.log(10) * y.var())))
out.append("So b is about 90 to 120 times the mean widening. Measured at 3 to 5 arcmin (lov1_after_beam_canonical.out, W20): +0.0016 +- 0.0024, thus a false b of about +0.2 +- 0.2 in that ring, which holds about a third of the companions: about +0.05 +- 0.08 in all.")
print("\n".join(out)); open("lov1_after_fake.out", "w").write("\n".join(out) + "\n")
