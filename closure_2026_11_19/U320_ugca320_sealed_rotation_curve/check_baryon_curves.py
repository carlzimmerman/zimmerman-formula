"""U320 post-seal red-team check (reported; does not change the word): read the paper's own gas (green) and stellar
(purple) velocity curves from Fig. 9a's vector paths and compare with this lane's Newtonian components (paper's
helium 1.36 and Upsilon 0.5 for like-for-like; thickness h = 0.1 and 0.3 kpc)."""
import sys, os, fitz, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import u320 as M
p = fitz.open(sys.argv[1])[0]; dr = p.get_drawings()
xs, ys = 65.2774, -4.0385   # from extract_rotation_curve.py (panel a)
x0 = [d["rect"].x0 for d in dr if d.get("type") == "fs" and d["rect"].width == 0 and round(d["rect"].height) == 8 and d["rect"].y1 < 340][0]
def line(col):
    d = [d for d in dr if d.get("type") == "s" and d.get("color") and tuple(round(v, 2) for v in d["color"]) == col and d["rect"].y1 < 340 and d["rect"].width > 700][0]
    pts = [it[1] for it in d["items"] if it[0] == "l"] + [d["items"][-1][2]]
    return np.array([(q.x - x0) / xs for q in pts]), np.array([(q.y - 310.08) / ys for q in pts])
Rg, Vg = line((0.0, 0.5, 0.0)); Rs, Vs = line((0.5, 0.0, 0.5))
R = np.array([1.0, 2.0, 3.0, 4.0, 6.0, 8.0, 9.5])
print(" R    paper gas  lane gas (h0.1 / h0.3) | paper stars  lane stars (h0.1 / h0.3) | paper baryons  lane (h0.3) | obs")
for h in (0.1, 0.3):
    gg, gs = M.gN_parts(R, 1.0, h)
    if h == 0.1: g1, s1 = gg, gs
    else: g3, s3 = gg, gs
v = lambda g: np.sqrt(np.maximum(g, 0) * R * M.KPC) / 1e3
import csv
ob = list(csv.DictReader(open(os.path.join(HERE, "observed_curve.csv")))); oR = np.array([float(r["R_kpc"]) for r in ob]); oV = np.array([float(r["V_kms"]) for r in ob])
for i, r in enumerate(R):
    pg = np.interp(r, Rg, Vg); ps = np.interp(r, Rs, Vs)
    print(f"{r:4.1f}   {pg:6.2f}     {v(1.36 * g1)[i]:6.2f} / {v(1.36 * g3)[i]:6.2f}      |   {ps:6.2f}      {v(0.5 * s1)[i]:6.2f} / {v(0.5 * s3)[i]:6.2f}      |   {np.hypot(pg, ps):6.2f}     {v(1.36 * g3 + 0.5 * s3)[i]:6.2f}   | {np.interp(r, oR, oV):6.2f}")

# reported: the law applied to the PAPER's own baryon curves (its helium 1.36, Upsilon 0.5, sech^2 0.1 / 0.2 kpc), outer window R >= 5 kpc
print("\nLaw on the paper's own baryon curves (reported; not the word):")
w = oR >= 5.0
pg = np.interp(oR, Rg, Vg); ps = np.interp(oR, Rs, Vs); gN = (pg ** 2 + ps ** 2) * 1e6 / (oR * M.KPC)
E = np.array([float(r["err_kms"]) for r in ob])
for ft in M.FOOTS:
    vl = np.sqrt(M.g_law(gN, M.A0[ft], M.invert(0.01)) * oR * M.KPC) / 1e3
    Q = oV[w].mean() / vl[w].mean(); sig = max(np.sqrt((1 / np.tan(np.radians(74)) * np.radians(4)) ** 2 + (np.hypot(E[w], 0.5).mean() / oV[w].mean()) ** 2 + 0.035 ** 2), 0.05)
    print(f"  {ft}: outer mean V_pred {vl[w].mean():.2f} vs V_obs {oV[w].mean():.2f}; lnQ {np.log(Q):+.3f}, z {np.log(Q) / sig:+.2f} (sigma_pred taken as 0.035, the lane's window value)")
    print("    inner (R 1-4 kpc) ln(V_obs/V_law):", " ".join(f"{np.log(np.interp(r, oR, oV) / np.interp(r, oR, vl)):+.2f}" for r in (1, 2, 3, 4)))
