"""LSB1 POST HOC (AMENDMENTS A1-A3; written after lsb1_run.py had printed KA2 FAIL and the T3 second-derivative
spread): (A1) where the law is recovered, measured against the SOLUTION's own Z/Z_b instead of the law's Z_S;
(A2) where the largest second derivative of ln(g/g_lawS) sits, Z/Z_b there, and how it moves with the grid;
(A3) a ratio profile table (s, ratio adopted, ratio raw, Z/Z_b). Adopts nothing. kappa = 1/2 and 5.41 FITTED.
Usage: nice -n 10 python3 -I -B lsb1_posthoc.py > lsb1_posthoc.out"""
import os, sys, json
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from lsb1_core import *                                                     # noqa
from lsb1_run_helpers import continuation_solve

RES = {}
for foot, (a0, Lpc) in FOOT.items():
    R_ = RES[foot] = {}
    print(f"== [{foot}]")
    sols = {}
    for npd in (1000, 2000, 4000):
        S = LoneSun(foot, npd=npd, s_out_pc=1e6); continuation_solve(S, 1.0); sols[npd] = S
    S = sols[4000]
    sn = S.s[1:]; m = (sn > 1) & (sn < S.s[-1] / 10)
    rr = S.ratio(sn[m], Y=S.Y[1:][m])
    Zn = np.interp(sn[m], S.smid, S.Zmv) / S.Zb
    # A1: beyond the last radius where the solution's own Z/Z_b >= 0.1
    for lev in (0.1, 0.01):
        j = np.where(Zn >= lev)[0]; s_from = float(sn[m][j[-1]]) if j.size else None
        dev = float(np.max(np.abs(rr[sn[m] > s_from] - 1))) if s_from else None
        R_[f"A1_Z_below_{lev}"] = dict(s_from=s_from, kpc=s_from * Lpc / 1e3, max_dev=dev)
        print(f"  A1: beyond s = {s_from:.0f} L* ({s_from * Lpc / 1e3:.1f} kpc), where the solution's Z/Z_b stays < {lev}: "
              f"max |ratio - 1| {dev:.1e}")
    ZS = np.interp(sn[m], S.smid, S.Zm(S.YS)) / S.Zb
    for x in (500, 713 if foot == "canonical" else 586, 1000):
        k = np.argmin(np.abs(sn[m] - x))
        print(f"    at s {sn[m][k]:.0f} L*: Z/Z_b {Zn[k]:.3f}, law's Z_S/Z_b {ZS[k]:.3f}, ratio {rr[k]:.4f}")
    # A2: second derivative location vs grid
    for npd, Sx in sols.items():
        sx = Sx.s[1:]; mx = (sx > 10) & (sx < Sx.s[-1] / 10)
        lr = np.log(Sx.ratio(sx[mx], Y=Sx.Y[1:][mx])); ls = np.log(sx[mx])
        d1 = np.gradient(lr, ls); d2 = np.gradient(d1, ls)
        k = int(np.argmax(np.abs(d2))); zq = float(np.interp(sx[mx][k], Sx.smid, Sx.Zmv) / Sx.Zb)
        # d2 smoothed over 0.05 in ln s (removes node-scale noise)
        w = max(1, int(0.05 * npd / np.log(10)))
        d2s = np.convolve(d2, np.ones(2 * w + 1) / (2 * w + 1), mode="same")
        ks = int(np.argmax(np.abs(d2s[w:-w]))) + w
        R_[f"A2_npd{npd}"] = dict(max_d2=float(np.abs(d2[k])), at=float(sx[mx][k]), Z_over_Zb=zq,
                                  max_d2_smoothed=float(np.abs(d2s[ks])), at_smoothed=float(sx[mx][ks]),
                                  Z_over_Zb_smoothed=float(np.interp(sx[mx][ks], Sx.smid, Sx.Zmv) / Sx.Zb),
                                  max_d1=float(np.max(np.abs(d1))))
        print(f"  A2 npd {npd}: max |d2| {abs(d2[k]):.1f} at s {sx[mx][k]:.1f} L* (Z/Z_b {zq:.4f}); smoothed over 0.05 in ln s: "
              f"{abs(d2s[ks]):.2f} at {sx[mx][ks]:.1f} L* (Z/Z_b {R_[f'A2_npd{npd}']['Z_over_Zb_smoothed']:.3f}); max |d1| {np.max(np.abs(d1)):.3f}")
    # A3: profile table
    Sr = LoneSun(foot, npd=2000, s_out_pc=1e6); continuation_solve(Sr, 0.0)
    rows = []
    for x in (10, 30, 50, 70, 100, 150, 200, 250, 300, 400, 500, 700, 1000, 1500, 2000, 3000, 1e4):
        ra = float(S.ratio(np.array([x]))[0]); rw = float(Sr.ratio(np.array([x]))[0])
        zq = float(np.interp(x, S.smid, S.Zmv) / S.Zb)
        rows.append((x, x * Lpc / 1e3, ra, rw, zq))
    R_["A3_profile"] = rows
    print("  A3: s/L*   r/kpc   adopted   raw     Z/Z_b(adopted)")
    for x, k, ra, rw, zq in rows:
        print(f"      {x:7.0f} {k:7.2f}  {ra:.5f}  {rw:.5f}  {zq:.4g}")
json.dump(RES, open(os.path.join(HERE, "lsb1_posthoc.json"), "w"), indent=1)
