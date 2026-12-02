#!/usr/bin/env python3
"""OCR1 DR3 rehearsal of the BHB route (NON-SCORING; DEPARTURES D3): DESI DR1 BHB with the file's own DR3 proper motions,
the full section-5 estimator (300 draws), the registered scorers and the A1/A2 slope rule printed as a code-path test.
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 stays ADOPTED. Adopts nothing."""
import sys, os
__file__ = os.path.join(os.path.dirname(os.path.abspath(sys.argv[0])), "ocr1.py")
exec(open(__file__).read().split('if __name__')[0])
fits_path = sys.argv[1]
say("OCR1 DR3 REHEARSAL, BHB route, NON-SCORING (DR3 numbers were partly seen before: A1 dev peek). Adopts nothing.")
say(f"  input {os.path.basename(fits_path)} sha256 {sha(fits_path)}")
S = hb_sample(fits_path); say(f"  RAW1 nominal sample {len(S['r'])}, PM-usable {int(S['pmok'].sum())}")
b, sb, _ = hb_betas(S)
Hd = dict(r=S["r"], sin2=S["sin2"], v=S["vgsr"], e=S["verr"])
est = halo_estimate(hb_nll, Hd, b, sb)
say(f"  HB V40 {est['q'][0]:.2f}, s {est['q'][1]:+.4f} +- {est['sig_s']:.4f} (A2-corrected {est['q'][1] - HB_BIAS:+.4f}); V30/40/50/60/mean "
    + " / ".join(f"{v:.1f} +- {e:.1f}" for v, e in zip(est["V"], est["sig"])))
SC = load_scorers()
A = mfile("OCR1 halo BHB (DR3 REHEARSAL)", "DR3", PTS, est["V"][:4], est["sig"][:4], 0.0,
          {"P5_mean_30_60": {"value": est["V"][4], "sigma_stat": est["sig"][4], "sigma_sys": 0.0}})
show_labels("HB DR3 REHEARSAL, NON-SCORING", A, labels(SC, A), SC)
MW, LF, S_, H = SC
ls = [math.log(np.interp(60.0, S_.Rc, c) / np.interp(30.0, S_.Rc, c)) / math.log(2) for i in H.tab for c in H.tab[i]]
for foot in ("canonical", "alt"):
    v30, v60 = np.array(S_.band("RMv", foot, "P5_V30")[2]), np.array(S_.band("RMv", foot, "P5_V60")[2])
    sbd = np.log(v60 / v30) / math.log(2)
    w = h_word(est["q"][1] - HB_BIAS, math.hypot(est["sig_s"], HB_BIAS_E), (sbd.min(), sbd.max()), (min(ls), max(ls)))
    say(f"  [{foot}] slope rule on HB (code path only, NON-SCORING): {w[0]} (d_B {w[1]:.2f}, d_L {w[2]:.2f})")
open(os.path.join(HERE, "ocr1_rehearsal_hb_dr3.out"), "w").write("\n".join(LOG) + "\n")
