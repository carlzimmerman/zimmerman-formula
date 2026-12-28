"""The catalogue's cut on pairs that move too fast, put into the lanes' own programs in memory (no file of theirs is edited).
Rule: prep_2026/gaia_dr4_prep/catalog_builder/build_catalog.py: dmu < 0.44428 plx^1.5 / sqrt(theta) + 2 sigma, plx = the brighter star's parallax."""
import sys; sys.dont_write_bytecode = True
import os
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
BIG = os.path.join(ROOT, "_external_data", "wcn1")
TIA1 = os.path.join(ROOT, "closure_2026_12_05", "DR4TIA1_blind_triple_injection_audit"); RVV1 = os.path.join(ROOT, "closure_2026_12_05", "DR4RVV1_epoch_rv_stability_veto_prereg")
TD1 = os.path.join(ROOT, "closure_2026_12_04", "DR4TD1_distance_trend_and_companion_model")


def allowed(B, S, a, b):
    dmu, s = B.delta_mu_and_sigma(S["pmra"][a], S["pmdec"][a], S["pmra"][b], S["pmdec"][b], S["pmra_error"][a], S["pmdec_error"][a], S["pmra_error"][b], S["pmdec_error"][b])
    th = B.ang_sep_arcsec(S["ra"][a], S["dec"][a], S["ra"][b], S["dec"][b]); G = S["phot_g_mean_mag"]
    return dmu < 0.44428 * np.where(G[b] < G[a], S["parallax"][b], S["parallax"][a]) ** 1.5 * th ** -0.5 + 2 * s


def install(L, work):
    """L = DR4TIA1's tia1_lib as loaded; the cut joins its frozen cuts; its skies go to our own folder."""
    B = L.B; old = B.frozen_cuts; mods = L.models(); L.WORK = work; os.makedirs(work, exist_ok=True)
    def new(S, a, b, R, extra):
        k, f, t = old(S, a, b, R, extra); return k & allowed(B, S, a, b), f, t
    B.frozen_cuts = new; return mods
