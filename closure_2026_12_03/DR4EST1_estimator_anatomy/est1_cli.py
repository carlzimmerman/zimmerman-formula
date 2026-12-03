#!/usr/bin/env python3
"""DR4EST1 second path (FROZEN_CRITERIA.md section 6): the frozen pipeline's own command line, wrapped. The pipeline file is
imported read-only (sha256 checked) and never edited. The only replacement is the module's run_fit: for the two catalogue
fit labels ("catalog [a0 canonical]" and "catalog [a0 alt footing]") it calls the frozen bin_medians exactly as the original
(same rng consumption), runs the frozen fit_gamma, and also prints gamma-hat at the fit's normalisation fixed to 1 and to
k_common (read from est1_data_A.json), computed with this file's own chi2 (not est1_common's); every other call is unchanged.
  python3 -I -B closure_2026_12_03/DR4EST1_estimator_anatomy/est1_cli.py --catalog <csv>      (run from the repository root)
kappa = 1/2 and 5.41 FITTED; footings never pooled; adopts nothing. No line here says data confirm, support or rule out a theory."""
import sys, os
sys.dont_write_bytecode = True
import hashlib, json
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
PIPE = os.path.join(ROOT, "prep_2026/gaia_dr4_prep/wide_binary_pipeline.py")
SHA_PIPE = "7c884e0e0a4cb9cb5d6280d558cf64c829974ed14143a90261bd6a6fbf3007c9"
if hashlib.sha256(open(PIPE, "rb").read()).hexdigest() != SHA_PIPE:
    raise SystemExit("frozen pipeline hash mismatch (fail closed)")
sys.path.insert(0, os.path.dirname(PIPE))
import wide_binary_pipeline as wbp  # noqa: E402
sys.path.pop(0)
KC = json.load(open(os.path.join(HERE, "est1_data_A.json")))["k_common"]
_orig_run_fit = wbp.run_fit


def fixed_k(med_d, sig_d, mod, k):
    """the frozen fit_gamma chi2 with its normalisation held at k (DEPARTURES D-EST1-01), written out per grid row."""
    mod_med, mod_sig = mod
    s = np.sqrt(sig_d ** 2 + mod_sig ** 2)
    ok = np.isfinite(med_d) & np.isfinite(s) & np.all(np.isfinite(mod_med), 0)
    anc, dep = ok & wbp.ANCHOR, ok & ~wbp.ANCHOR
    if anc.sum() < 1 or dep.sum() < 2:
        anc, dep = ok, ok
    chi2 = []
    for row in mod_med:
        wa = row[anc] ** 2 / s[anc] ** 2
        kh = np.sum(row[anc] * med_d[anc] / s[anc] ** 2) / np.sum(wa)
        chi2.append(np.sum((med_d[dep] - k * row[dep]) ** 2 / s[dep] ** 2) + (k - kh) ** 2 * np.sum(wa))
    chi2 = np.array(chi2)
    i0 = int(np.argmin(chi2)); c = chi2 - chi2[i0]
    g = wbp.GRID
    return g[i0], max(0.5 * (g[c <= 1].max() - g[c <= 1].min()), 0.5 * (g[1] - g[0]))


def run_fit(data_logy, data_vt, mod, rng, label, kap_note=""):
    if label not in ("catalog [a0 canonical]", "catalog [a0 alt footing]"):
        return _orig_run_fit(data_logy, data_vt, mod, rng, label, kap_note)
    med_d, sig_d, cnt = wbp.bin_medians(data_logy, data_vt, boot=200, rng=rng)
    g, sg, chi2, nb, kap = wbp.fit_gamma(med_d, sig_d, mod, wbp.GRID)
    print(f"  {label:34s} gamma_inf = {g:.4f} +- {sg:.4f}  (chi2/bin={chi2/max(nb-2,1):.2f}, bins={nb}, kappa={kap:.4f}){kap_note}")
    foot = "canonical" if "canonical" in label else "alt"
    for nm, k in (("1", 1.0), ("kc", float(KC[foot]))):
        gk, sk = fixed_k(med_d, sig_d, mod, k)
        print(f"  EST1 FIXED-K {foot} {nm} k={k:.4f} gamma_inf = {gk:.4f} +- {sk:.4f}")
    wbp.report_7e(g, sg, kap, label)
    return g, sg, med_d, sig_d, cnt


wbp.run_fit = run_fit
if __name__ == "__main__":
    wbp.main()
