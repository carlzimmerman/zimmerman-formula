#!/usr/bin/env python3
"""BRC4 question 2: sigma from 0.02 to 0.16, both terms added. Which range passes Li et al., where is KRR lowest, does one sigma serve both rows and both footings; sigma set on one row and the other read as a forecast.
nice -n 10 python3 -W ignore -B brc4_scan.py FOOTING -> cache/scan_FOOTING.json ; then `report` -> brc4_scan.out, .json. Information only; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
from brc4_grade import *
SG = np.round(np.arange(.01, .1601, .005), 4); HOT = (.02, .03, .05, .08, .12, .16)
VAR = {"frozen": Opt(), "larger only": Opt(larger=True), "mean inside rho_s": Opt(inrho=True), "no push, H not solved": Opt(push=False, solved=False)}
os.makedirs(os.path.join(HERE, "cache"), exist_ok=True)
if sys.argv[1] in FEET:
    f = sys.argv[1]; R = {}
    for n, o in VAR.items():
        for s in SG:
            t = table(f, o.but(sig=s)); a = li(t, full=True); R[f"{n}|{s}"] = dict(krr=krr(t, f), li=a[0], level=a[1], li_env=li(t, True)); 
            if n == "frozen" and s in HOT: R[f"{n}|{s}"].update(xcop=xcop(f, o.but(sig=s)), groups=groups(f, o.but(sig=s)))
        print(n, "done", flush=True); json.dump(R, open(os.path.join(HERE, "cache", f"scan_{f}.json"), "w"), default=float)
    sys.exit()
P = Out("brc4_scan"); RES = {}; from scipy.interpolate import CubicSpline
P("BRC4 scan of sigma, 0.01 to 0.16 in steps of 0.005 (0.01 and 0.015 lie outside the range asked for). Lines: KRR 73.68, Li et al. 30.58. sigma is FITTED wherever it is chosen. Information only; footings never pooled; kappa = 1/2, 5.41 and L* FITTED")
fine = np.linspace(SG[0], SG[-1], 3001)
for f in FEET:
    R = json.load(open(os.path.join(HERE, "cache", f"scan_{f}.json"))); RES[f] = {}
    P(f"\n[{f}] frozen energy: sigma | KRR | Li (level) | Li with simulated surroundings | X-COP | groups R2500")
    for s in SG: v = R[f"frozen|{s}"]; P(f"  {s:.3f} | {v['krr']:6.1f} | {v['li']:6.1f}{ok(v['li'], 'li')} ({v['level']:.2f}) | {v['li_env']:6.1f}" + (f" | {v['xcop']:+.3f}{ok(abs(v['xcop']), 'xcop')} | {v['groups'][0]:+.3f} +- {v['groups'][1]:.3f} {v['groups'][2]}" if "xcop" in v else ""))
    for n in VAR:
        k, l, e = (CubicSpline(SG, [R[f"{n}|{s}"][q] for s in SG])(fine) for q in ("krr", "li", "li_env")); i, j = int(k.argmin()), int(l.argmin()); p = fine[l <= 30.58]; pe = fine[e <= 30.58]; d1 = fine[l <= l[j] + 1]; kk = fine[k <= k[i] + 1]
        RES[f][n] = dict(krr_min=(fine[i], k[i]), li_min=(fine[j], l[j]), li_range=(p.min(), p.max()) if len(p) else None, krr_at_li=k[j], li_at_krr=l[i], li_1s=(d1.min(), d1.max()), krr_1s=(kk.min(), kk.max()))
        P(f"[{f}] {n}: Li passes for sigma {f'{p.min():.3f} to {p.max():.3f}' if len(p) else 'nowhere'} (with simulated surroundings {f'{pe.min():.3f} to {pe.max():.3f}' if len(pe) else 'nowhere'}). KRR lowest {k[i]:.1f} at sigma {fine[i]:.4f} (chi2 + 1: {kk.min():.4f} to {kk.max():.4f}). Set on Li alone: sigma {fine[j]:.4f} ({d1.min():.4f} to {d1.max():.4f}), Li {l[j]:.1f}, forecast KRR {k[j]:.1f}. Set on KRR alone: forecast Li {l[i]:.1f}{ok(l[i], 'li')}")
P.end(RES)
