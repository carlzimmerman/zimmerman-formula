#!/usr/bin/env python3
"""OCR1 TW-H HR fail diagnostic (after the as-frozen twin run, before any amendment, any DR3 HR number or any DR4 row):
(a) fixed truth, stars-only error (no profile, no beta draws): is the star part calibrated?
(b) truth drawn per seed from the same profile covariance and beta errors the estimator draws from; full error.
HR only, 20 seeds each (61400 + k / 61450 + k), 300 draws. Mocks as TW-H. kappa = 1/2 FITTED. Adopts nothing."""
import sys, os
__file__ = os.path.join(os.path.dirname(os.path.abspath(sys.argv[0])), "ocr1.py")
exec(open(__file__).read().split('if __name__')[0])
bt = [0.67, 0.69, 0.44, 0.44]; sbe = [0.021, 0.038, 0.087, None]
truth = [185.0 * (r / 40.0) ** -0.08 for r in PTS]
for tag in ("a", "b"):
    pulls = []
    for k in range(20):
        rng = np.random.default_rng(61500 + k)
        if tag == "a":
            M = mock_halo(61400 + k, 185.0, -0.08, bt)
            est = halo_estimate(hr_nll, M["HR"], bt, [0, 0, 0, None], pcov=np.zeros((3, 3)), seed=61203 + k)
        else:
            pv = rng.multivariate_normal([PROF["ain"], PROF["aout"], PROF["rb"]], PCOV)
            pt = dict(ain=pv[0], aout=pv[1], rb=float(np.clip(pv[2], 25, 75)))
            b3 = bt[2] + rng.standard_normal() * sbe[2]
            btt = [bt[0] + rng.standard_normal() * sbe[0], bt[1] + rng.standard_normal() * sbe[1], b3, b3]
            M = mock_halo(61450 + k, 185.0, -0.08, btt, p=pt)
            est = halo_estimate(hr_nll, M["HR"], bt, sbe, seed=61203 + k)
        pl = [(est["V"][j] - truth[j]) / est["sig"][j] for j in range(4)]; pulls.append(pl)
        say(f"  ({tag}) seed {k}: V " + " ".join(f"{x:.1f}" for x in est["V"][:4]) + "  pulls " + " ".join(f"{x:+.2f}" for x in pl))
    P_ = np.array(pulls); m, sd = P_.mean(0), P_.std(0, ddof=1)
    say(f"({tag}) HR: pull mean " + " ".join(f"{x:+.2f}" for x in m) + "; pull sd " + " ".join(f"{x:.2f}" for x in sd)
        + f" -> {'within' if np.all(np.abs(m) <= 0.5) and np.all((sd >= 0.6) & (sd <= 1.5)) else 'outside'} the frozen TW-H thresholds")
open(os.path.join(HERE, "ocr1_twin_diag.out"), "w").write("\n".join(LOG) + "\n")
