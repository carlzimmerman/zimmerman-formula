"""KTG1 after the fact (written after ktg1.py's words were read; no frozen word): (a) how often a false step is also as even over 120 degrees as the Milky Way's Cepheids, (b) whether NCM1's streaming terms remove it, (c) which part of the disc makes it.
  python3 -B ktg1_after.py DATA"""
import json, sys, warnings
import numpy as np
from scipy.stats import ncx2, norm
import ktg1_core as C
warnings.simplefilter("ignore"); D = sys.argv[1]; O, LOG = {}, []; rms = lambda x: float(np.sqrt(np.mean(np.square(x)))); P0 = C.Pull(D + "/m12i_pull")
def say(s=""): print(s, flush=True); LOG.append(s)
G = json.load(open("../../closure_2026_12_21/GAX1_giant_distances/gax1_azimuth.json"))["canonical Cepheids 12-18"]; MWs = np.array(G["slices"]); SG = MWs[:, 1]; CHI = G["chi2"]; TH = np.arange(0, 360, 10); SL = np.arange(-50, 51, 20)
say("KTG1 after the fact. Information; no frozen word.\nMilky Way, Cepheids over form B canonical, 12-18 kpc, six slices of 20 degrees: " + " ".join(f"{a:+.1f}" for a in MWs[:, 0]) + f" (errors {SG.min():.1f} to {SG.max():.1f}); chi2 {CHI:.1f} for 5 about their mean")
def excess(P, t, true):          # slopes from the 120-degree window, speeds slice by slice, mean of V - V_true over 12 to 17
    q = C.take(P, C.near(P, t, 60)); R = q["R"]; k = R < 18; k &= R >= 7; c1, c2 = C.mlpar(R[k], np.ones(k.sum()), 7., 18., 1); r2 = np.histogram(R, C.E, weights=q["vR"] ** 2)[0]; n = np.histogram(R, C.E)[0]; g = n > 9; b = np.polyfit(C.EC[g], np.log(r2[g] / n[g]), 1, w=np.sqrt(n[g]))[0]; o = []
    d = (q["th"] - t + 180) % 360 - 180
    for a in SL:
        e = []
        for r in range(12, 17):
            m = (np.abs(d - a) < 10) & (R >= r) & (R < r + 1)
            if m.sum() > 9: x = R[m].mean(); e.append(np.sqrt(max(np.mean(q["vp"][m] ** 2) - np.mean(q["vR"][m] ** 2) * (1 + x * (c1 + 2 * c2 * x) + x * b), 0)) - true(x))
        o.append(np.mean(e) if len(e) > 2 else np.nan)
    return np.array(o)
def streaming(q, t, om):         # NCM1's terms: - R u du/dR - (V - Op R) du/dtheta - d(sigma_Rtheta)/dtheta, ring by ring; returns the change of the step in V
    d = np.radians((q["th"] - t + 180) % 360 - 180); r_ = np.floor(q["R"]).astype(int); Q = {}
    for r in range(7, 18):
        m = r_ == r
        if m.sum() < 30: Q[r] = [np.nan] * 5; continue
        u = q["vR"][m]; V = q["vp"][m].mean(); p = np.polyfit(d[m], u, 3); sl = (np.polyval(p, np.pi / 6) - np.polyval(p, -np.pi / 6)) / (np.pi / 3); c = np.polyfit(d[m], (u - np.polyval(p, d[m])) * (q["vp"][m] - V), 1)[0]; Q[r] = [q["R"][m].mean(), u.mean(), V, sl, c]
    A = np.array([Q[r] for r in range(7, 18)]); du = np.gradient(A[:, 1], A[:, 0]); dV = (-A[:, 0] * A[:, 1] * du - (A[:, 2] - om * A[:, 0]) * A[:, 3] - A[:, 4]) / (2 * A[:, 2]); return dV[[i - 7 for i in C.ROUT]].mean() - dV[[i - 7 for i in C.RIN]].mean()
for g in ("h277", "m12i"):
    S = C.load(D, g)
    for kind in ("young", "red"):
        P = C.pick(S, kind); Rm, V = C.speeds(P); true = (lambda R: P0.vc(R)[0]) if g == "m12i" else (lambda R, a=Rm, b=V: np.interp(R, a, b)); tv = P0.vc if g == "m12i" else true
        E = np.array([excess(P, t, true) for t in TH]); st = np.array([C.step(C.take(P, C.near(P, t, 30)), tv) for t in TH]); wd = np.array([C.step(C.take(P, C.near(P, t, 60)), tv) for t in TH]); mu = (E / SG ** 2).sum(1) / (1 / SG ** 2).sum(); lam = (((E - mu[:, None]) / SG) ** 2).sum(1); pe = ncx2.cdf(CHI, 5, np.maximum(lam, 1e-9)); pe5 = ncx2.cdf(11.07, 5, np.maximum(lam, 1e-9)); slope = np.array([np.polyfit(np.radians(SL), e, 1)[0] for e in E])
        big = (st > 8.2) & (wd > 8.0); p_like = norm.sf((11.1 - 1.5 * 1.0 - st) / 1.5)
        O[f"{g} {kind}"] = dict(step60=st.tolist(), step120=wd.tolist(), slices=E.tolist(), lam=lam.tolist(), p_even=pe.tolist(), slope=slope.tolist())
        say(f"\n(a) {g} {'old' if kind == 'red' else kind}, 36 directions: step over 60 degrees above 8.2 in {(st > 8.2).sum()}, over 120 degrees above 8.0 in {(wd > 8).sum()}, both in {big.sum()} (measured 11.1 and 10.7; lines two errors below)\n    slice-to-slice rms {np.nanmedian([np.nanstd(e) for e in E]):.1f} km/s (median); slope of the excess in azimuth, rms {rms(slope[np.isfinite(slope)]):.0f} km/s per radian (Milky Way +0.7 +- 1.5)")
        say(f"    directions as even as the Cepheids or better, at least 1 chance in 20: {(pe > .05).sum()}; and with both steps: {(big & (pe > .05)).sum()} (looser line, chi2 11.1: {(big & (pe5 > .05)).sum()})")
        for i in np.where(big)[0]: say(f"      at {TH[i]:3d} deg: steps {st[i]:+.0f} / {wd[i]:+.0f}; slices " + " ".join(f"{x:+.0f}" for x in E[i]) + f"; chance to look this even {pe[i]:.1e}")
        w = [C.take(P, C.near(P, t, 30)) for t in range(0, 360, 30)]; s0 = st[::3]; r = {}
        for om in (0, 10, 20, 30, 40): r[om] = s0 + np.array([streaming(x, t, om) for x, t in zip(w, range(0, 360, 30))])
        O[f"{g} {kind} streaming"] = {k: v.tolist() for k, v in r.items()}; say(f"(b) rms of the twelve steps: plain {rms(s0):.1f}; with NCM1's streaming terms, pattern speed " + ", ".join(f"{k}: {rms(v):.1f}" for k, v in r.items()) + " (km/s/kpc: km/s)")
json.dump(O, open("ktg1_after.json", "w"), indent=1); open("ktg1_after.out", "w").write("\n".join(LOG) + "\n")
