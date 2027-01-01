#!/usr/bin/env python3
"""LBL1: does anything in test A hang on known answer K2's row (push's depth on spheres 4.2 % too deep near the edge)? All snapshots of the graded cluster runs.
python3 -B k2_row.py      Depths of push scaled by F in both rules: in the local one (H = F Y - W) and in RULES.md's count over the whole, done again here on spheres."""
import glob, os, re
import numpy as np
RUN = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "_external_data", "lbl1", "runs"); G = 4.30197e-6
def whole(r, m, e, h):
    """RULES.md's 'held': start with all, take away those with e + phi + h >= 0 (phi from those still held, on spheres), again and again"""
    o = np.argsort(r); ri = np.sqrt(r[o]**2+.09); mi, ei, hi = m[o], e[o], h[o]; on = np.ones(len(r), bool)
    for _ in range(500):
        q = np.where(on, mi, 0); phi = -G*(np.cumsum(q)/ri+np.r_[np.cumsum((q/ri)[::-1])[::-1][1:], 0]); new = on & (ei+phi+hi < 0)
        if (new == on).all(): break
        on = new
    z = np.empty(len(r), bool); z[o] = on; return z
T = {}; rows = []
for f in sorted(glob.glob(RUN+"/P_*_t[1-5].npz")):
    g, orb, d, rule, t = re.match(r"P_(\w+?)_(\w+)_d(\d)_(orig|place_t|sph_t)_t(\d)\.npz", os.path.basename(f)).groups() if re.match(r"P_(\w+?)_(\w+)_d(\d)_(orig|place_t|sph_t)_t(\d)\.npz", os.path.basename(f)) else (None,)*5
    if orb not in ("o1000_150", "round500"): continue
    z = np.load(f); ns = len(z["st"])-len(z["hg"]); st = z["st"]; r = np.linalg.norm(z["x"], axis=1); e = .5*(z["v"].astype(float)**2).sum(1); m = z["m"].astype(float); h = np.zeros(len(st)); c = st == 1; cb = c[ns:]; near = r[ns:] < 100
    hg, yg = z["hg"].astype(float), z["yg"].astype(float); W = z["holds"][1] if "holds" in z.files else z["l_holds"][1]; held = z["held"][ns:] > 0; a = {}
    for F in (1., 1.04):
        h[ns:] = np.where(cb, hg+(F-1)*yg, 0); a[F] = whole(r, m, e, h)[ns:]
    n = near & cb; ro = (r[ns:] > 80) & (r[ns:] < 140)
    rows.append([n.sum(), near.sum(), (a[1.] != held)[near].sum(), (a[1.04] != a[1.])[near].sum(), (a[1.04] != a[1.])[n].sum(), (ro & cb).sum(), cb.sum(), np.median(np.abs(yg[ro & cb])) if (ro & cb).any() else 0, np.median(np.abs(hg[ro & cb])) if (ro & cb).any() else 0]); k = (rule,); T.setdefault(k, []).append(rows[-1])
    if rule != "orig" and rule[:3] != "sph": continue
    Y, H, P, w = (z["l_"+x].astype(float) for x in ("Y1", "H1", "P1", "w1")); l0 = .5*w*w+cb*H < P; l1 = .5*w*w+cb*(H+.04*Y) < P
    rows[-1] += [(l1 != l0)[near].sum(), (l1 != l0)[n].sum(), ((l0 == held) != (l1 == a[1.04]))[near].sum(), np.mean((l0 == held)[n]), np.mean((l1 == a[1.04])[n]), np.mean((l0 == held)[near]), np.mean((l1 == a[1.04])[near])]
A = np.array([r[:9] for r in rows], float); B = np.array([r[9:] for r in rows if len(r) > 9], float)
print(f"snapshots {len(A)}; calm bits inside 100 kpc {A[:,0].sum():.0f}, all cold bits there {A[:,1].sum():.0f}")
print(f"RULES.md's count over the whole, done again here, against the program's: differs for {A[:,2].sum():.0f} bits (a check of this script)")
print(f"its answer with the depth of push times 1.04: changes for {A[:,3].sum():.0f} of all, {A[:,4].sum():.0f} of the calm bits")
print(f"calm bits that sit between 80 and 140 kpc: {A[:,5].sum():.0f} of {A[:,6].sum():.0f} = {A[:,5].sum()/A[:,6].sum():.3f}; there |Y| is {np.median(A[:,7]):.0f} and |H| {np.median(A[:,8]):.0f} (km/s)^2 (middle of the snapshots)")
print(f"the local rule on spheres (runs orig and sph_t, {len(B)} snapshots): changes for {B[:,0].sum():.0f} of all, {B[:,1].sum():.0f} of the calm bits; agreement with RULES.md changes for {B[:,2].sum():.0f} bits")
print(f"lowest share that agrees, calm: {B[:,3].min():.4f} as run, {B[:,4].min():.4f} with both scaled; all: {B[:,5].min():.4f}, {B[:,6].min():.4f}")
