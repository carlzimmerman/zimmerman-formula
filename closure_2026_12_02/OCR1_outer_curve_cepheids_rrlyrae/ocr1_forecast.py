#!/usr/bin/env python3
"""OCR1 forecast (amendment A1, before any DR4 row): sigma of the halo power-law slope s over the DR4-like mock halo.
Mocks as TW-H (ocr1.py), DR4-like: 1,444 BHB, 10,000 RRab (PM error 0.05 mas/yr at G = 19), beta errors DR4-like
(0.015, 0.025, 0.05, 0.10 with 55-80 measured). Truths: form B-like s = -0.088 and LCDM-like s = -0.15. 100 draws.
Parts: total (stars + density profile + beta) and stars only. kappa = 1/2 FITTED. Adopts nothing."""
import sys, json, os
__file__ = os.path.join(os.path.dirname(os.path.abspath(sys.argv[0])), "ocr1.py")
exec(open(__file__).read().split('if __name__')[0])
bt = [0.67, 0.69, 0.44, 0.44]; sbe = [0.015, 0.025, 0.05, 0.10]
res = {}
for strue in (-0.088, -0.15):
    for k in range(3):
        M = mock_halo(61300 + k + (50 if strue < -0.1 else 0), 185.0, strue, bt, nB=1444, nR=10000)
        for kind, nll in (("HB", hb_nll), ("HR", hr_nll)):
            tot = halo_estimate(nll, M[kind], bt, sbe, ndraw=100, seed=61303 + k)
            st = halo_estimate(nll, M[kind], bt, [0, 0, 0, 0], pcov=np.zeros((3, 3)), ndraw=100, seed=61303 + k)
            res.setdefault(f"{kind} {strue}", []).append((tot["q"][1], tot["sig_s"], st["sig_s"]))
            say(f"  truth s {strue:+.3f} seed {k} {kind}: s_hat {tot['q'][1]:+.4f}  sigma_s total {tot['sig_s']:.4f}  stars only {st['sig_s']:.4f}")
for k, v in res.items():
    v = np.array(v); say(f"{k}: mean s_hat {v[:, 0].mean():+.4f}, mean sigma_s total {v[:, 1].mean():.4f}, stars only {v[:, 2].mean():.4f}")
open(os.path.join(HERE, "ocr1_forecast.out"), "w").write("\n".join(LOG) + "\n")
