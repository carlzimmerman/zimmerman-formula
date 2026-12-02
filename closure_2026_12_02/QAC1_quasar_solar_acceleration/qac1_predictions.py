"""QAC1 step 1: the registered predictions for the Sun's Galactocentric acceleration, before any quasar data.

Reads only the record's frozen code and sealed files (sha-pinned by LFL1 / MWB1 themselves):
  form B = RM-v of CFG553 (MWB1 scores form B as RM-v), band P2_Vc_R0 per footing, five s values;
  LCDM = LFL1's halo predicted in advance (no parameter fitted to the Milky Way), band over five s and four masses.
g_R = V_c(R0)^2 / R0 (the radial potential gradient; the record's models are axisymmetric).
Glide amplitude A = g / c in microarcsec / yr. kappa = 1/2 FITTED. Footings never pooled. Adopts nothing.
"""
import json, os, sys, hashlib
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, os.path.join(ROOT, "closure_2026_11_28", "LFL1_like_for_like_milky_way"))
sys.path.insert(0, os.path.join(ROOT, "closure_2026_11_24", "MWB1_milky_way_dr4_scorer"))
import lfl1_score as L  # noqa: E402
MW = L.MW
KPC = 3.0856775814913673e19; C = 299792458.0; YR = 365.25 * 86400; UAS = 180 / np.pi * 3600e6
R0_SET = [8.122, 8.178, 8.275, 8.34]   # the record's R0 robustness set (MWB1 / LFL1)


def glide(V_kms, R0_kpc):
    g = (V_kms * 1e3) ** 2 / (R0_kpc * KPC)
    return g, g / C * YR * UAS


def main():
    S = MW.Sealed(MW.load_sealed()); H = L.Halo(S)
    out = {"lane": "QAC1", "R0_model_frame_kpc": 8.122, "R0_set": R0_SET,
           "kappa": "1/2 FITTED", "note": "V bands are in the model frame (R0 = 8.122); g is evaluated as V^2/R0 at each R0 of the set",
           "bands": {}}
    rows = [("formB_canonical", S.band("RMv", "canonical", "P2_Vc_R0")[:2]),
            ("formB_alt", S.band("RMv", "alt", "P2_Vc_R0")[:2]),
            ("LCDM_predicted_halo", H.band(8.122))]
    for name, (lo, hi) in rows:
        e = {"Vc_R0_kms": [float(lo), float(hi)], "by_R0": {}}
        for R0 in R0_SET:
            glo, alo = glide(lo, R0); ghi, ahi = glide(hi, R0)
            e["by_R0"][str(R0)] = {"g_R_m_s2": [glo, ghi], "A_uas_yr": [alo, ahi]}
        out["bands"][name] = e
        print(f"{name:22s} V_c(R0) {lo:7.2f}..{hi:7.2f} km/s;  " + "; ".join(
            f"R0 {R0}: g {e['by_R0'][str(R0)]['g_R_m_s2'][0]*1e10:.3f}..{e['by_R0'][str(R0)]['g_R_m_s2'][1]*1e10:.3f}e-10, A {e['by_R0'][str(R0)]['A_uas_yr'][0]:.3f}..{e['by_R0'][str(R0)]['A_uas_yr'][1]:.3f}"
            for R0 in R0_SET))
    json.dump(out, open(os.path.join(HERE, "qac1_predictions.json"), "w"), indent=1)
    sha = hashlib.sha256(open(os.path.join(HERE, "qac1_predictions.json"), "rb").read()).hexdigest()
    print("qac1_predictions.json sha256", sha)


if __name__ == "__main__":
    main()
