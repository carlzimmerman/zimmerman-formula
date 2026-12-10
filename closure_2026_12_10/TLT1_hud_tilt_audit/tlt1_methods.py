"""TLT1 inclination methods (FROZEN_CRITERIA.md section 1), each blind to the law (Delta never enters).
(a) outer HI isophote ellipse on moment 0, beam-deconvolved;  (b) RHC1 FM v1 with the tilt prior off, 3 starts.
RHC1's fm.py imported, never edited.  No network.  Adopts nothing; kappa = 1/2 and 5.41 FITTED."""
import math, os, sys
import numpy as np
from scipy import ndimage
HERE = os.path.dirname(os.path.abspath(__file__))
RHC1 = os.path.abspath(os.path.join(HERE, "..", "..", "closure_2026_12_09", "RHC1_resolved_hud_kinematics"))
sys.path.insert(0, RHC1)
import fm

LEVELS = (0.15, 0.25, 0.35)
STARTS = (20.0, 45.0, 70.0)

def incl_from_q(q, q0):
    c2 = (q * q - q0 * q0) / (1.0 - q0 * q0)
    return math.degrees(math.acos(math.sqrt(min(max(c2, 0.0), 1.0))))

def method_a(cube):
    """Outer-isophote ellipse.  Returns q_obs (median over levels), its error, per-level values."""
    rms = fm.robust_rms(cube["data"]); mask = fm.make_mask(cube, rms)
    mo = fm.morphology(cube, mask, rms); m0, _ = fm.moments(cube, mask)
    pix = cube["pix"]; sb = math.sqrt(cube["beam"][0] * cube["beam"][1]) / pix / 2.3548
    peak = float(ndimage.gaussian_filter(m0, sb).max())
    xc, yc = int(round(mo["xc"])), int(round(mo["yc"]))
    per = []
    for f in LEVELS:
        reg = m0 > f * peak
        lab, n = ndimage.label(reg)
        if n == 0: continue
        k = lab[yc, xc] if 0 <= yc < m0.shape[0] and 0 <= xc < m0.shape[1] else 0
        if k == 0: k = 1 + int(np.argmax(ndimage.sum(reg, lab, range(1, n + 1))))
        y, x = np.nonzero(lab == k)
        if x.size < 6: continue
        dx = x - x.mean(); dy = y - y.mean()
        C = np.array([[np.mean(dx * dx), np.mean(dx * dy)], [np.mean(dx * dy), np.mean(dy * dy)]])
        ev, evec = np.linalg.eigh(C)
        A2 = 4 * ev[1]; B2 = 4 * ev[0]; corr = 2 * math.log(1 / f) * sb * sb
        Ad2 = max(A2 - corr, 0.05 * A2); Bd2 = max(B2 - corr, 0.05 * Ad2)
        q = min(math.sqrt(Bd2 / Ad2), 1.0)
        vx, vy = evec[:, 1]
        per.append(dict(f=f, q=q, A_pix=math.sqrt(A2), B_pix=math.sqrt(B2), Ad_pix=math.sqrt(Ad2), npix=int(x.size),
                        pa=math.degrees(math.atan2(-vx, vy)) % 180.0))
    qs = np.array([p["q"] for p in per])
    q = float(np.median(qs)) if qs.size else float("nan")
    e = max(0.5 * float(qs.max() - qs.min()), 0.03) if qs.size else float("nan")
    return dict(q_obs=q, e_q=e, levels=per, beam_sigma_pix=sb)

def method_b(cube, D_Mpc):
    """FM v1 with the inclination prior off (sd 1000 deg), three starts; lowest cost kept."""
    runs = []
    for s in STARTS:
        try:
            f = fm.fit_cube(cube, s, 1000.0, D_Mpc)
            runs.append(dict(start=s, inc=float(f["inc"]), e_inc=float(f["e_inc"]), cost=float(f["cost"]), pa=float(f["pa"]),
                             sigma=float(f["sigma"]), nnodes=int(len(f["nodes_kpc"])), ok=bool(f["ok"])))
        except Exception as ex:                     # noqa: BLE001 - a failed start is recorded, not hidden
            runs.append(dict(start=s, inc=float("nan"), e_inc=float("nan"), cost=float("inf"), error=repr(ex)[:200]))
    best = min(runs, key=lambda r: r["cost"])
    return dict(inc=best["inc"], e_inc=best["e_inc"], start=best["start"], runs=runs)
