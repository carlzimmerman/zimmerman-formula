"""OPR6B: the criteria's lines and words (section 6). Used by the curve and the lensing programs. Adopts nothing."""
import numpy as np
from oprb_halo import GRID, FLOOR
GA = np.array(GRID, float)
def line(z):
    """one value of Z -> (word, tie). Within 0.05 of a line: the weaker word."""
    tie = abs(z - 3) <= 0.05 or abs(z - 5) <= 0.05
    if z >= 5: w = "STRAINED" if z <= 5.05 else "RULED OUT"
    elif z >= 3: w = "ALLOWED" if z <= 3.05 else "STRAINED"
    else: w = "ALLOWED"
    return w, tie
def allowed_range(Z, f):
    """parts of [floor, 10] with Z < 3, straight lines in Z between grid values"""
    x = GA[GA >= FLOOR[f] - 1e-9]; z = Z[GA >= FLOOR[f] - 1e-9]; xx = np.linspace(x[0], x[-1], 77201); ok = np.interp(xx, x, z) < 3; out = []; i = 0
    while i < len(xx):
        if ok[i]:
            j = i
            while j + 1 < len(xx) and ok[j + 1]: j += 1
            out.append((float(xx[i]), float(xx[j]))); i = j + 1
        else: i += 1
    return out
def word(T, Tf, f, p_best=None):
    """T, Tf on GRID (0 at mu_K = 0). p_best: function index -> p of the lensing profile, or None (curves alone)."""
    T = np.asarray(T, float); Tf = np.asarray(Tf, float); Z = np.sqrt(np.maximum(T - T.min(), 0)); Zf = np.sqrt(np.maximum(Tf - Tf.min(), 0))
    V = GA >= FLOOR[f] - 1e-9; gr = [line(z) for z in Z]; tie = any(gr[i][1] for i in np.where(V)[0]); ib = int(T.argmin()); p = None if p_best is None else float(p_best(ib)); tag = ""
    ws = [gr[i][0] for i in np.where(V)[0]]
    if np.all(Zf[V & (GA <= 6.3 + 1e-9)] < 3): w = "NO POWER"
    elif p is not None and p < 0.0027: w = "CANNOT TELL"
    elif all(x == "RULED OUT" for x in ws): w = "HEAVY GALAXIES SHUT IT"
    elif all(x != "ALLOWED" for x in ws): w = "STRAINED"
    else:
        w = "GAP LEFT"; al = [i for i in np.where(V)[0] if gr[i][0] == "ALLOWED"]
        if np.all(Zf[al] < 3): tag = "[NO TEST THERE]"
    return dict(word=w, tag=tag, tie=bool(tie), Z=Z, Zf=Zf, T=T, best=GRID[ib], p_best=p, grades=[g[0] for g in gr], allowed=allowed_range(Z, f))
