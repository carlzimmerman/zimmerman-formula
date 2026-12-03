# OSK1 (criteria 518643e0df) section 3, transfer TB: H_m on the cluster path. Appended after zn3_def.py in ZN1's grader
# text (the worker's _d string), so it wraps the cold-mass function zn1_fn that ZN4's grade uses. Inside
# R_3 = rho3 r_ta the cold mass is unchanged; beyond it the added cold mass is multiplied by m (OSK1_M). Adopts nothing.
_OSK1_M = float(os.environ.get("OSK1_M", "1")); _OSK1_RHO3 = 0.0728
_osk1_zn1_fn = zn1_fn
def zn1_fn(foot, tag, pp, z):
    f0 = _osk1_zn1_fn(foot, tag, pp, z); r3 = _OSK1_RHO3 * pp["rta"]; c3 = float(np.asarray(f0(np.array([r3])), float)[0])
    def f(r):
        r = np.asarray(r, float); c = np.asarray(f0(r), float)
        return np.where(r <= r3, c, c + (_OSK1_M - 1.0) * (c - c3))   # = c3 + m (c - c3), exact at m = 1 (DEPARTURES D4)
    return f
