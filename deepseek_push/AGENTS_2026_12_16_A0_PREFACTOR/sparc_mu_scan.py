#!/usr/bin/env python3
"""SPARC mu(x) scan at the locked a0 (brief item 2b).
Data: qwen_4_push/QW_MONKEY_LAB/data/rar_sparc_a0units.json (3389 points, x = gbar/a0_can,
y = gobs/a0_can, Upsilon = 0.70; canonical a0 = 9.360324825027975e-11 m/s^2).
For each mu family: prediction y_pred = (a0/a0_can) * yb where yb solves yb mu(yb) = x * (a0_can/a0);
r = log10(y_obs/y_pred); report rms/mean at the locked a0, best-fit a0, and the same at 0.97e-10
and 1.20e-10. Output: sparc_mu_scan.out / sparc_mu_scan.json."""
import json, os
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
DATA = os.path.join(REPO, "qwen_4_push", "QW_MONKEY_LAB", "data", "rar_sparc_a0units.json")
A0C = 9.360324825027975e-11
LOG = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); LOG.append(s)

d = json.load(open(DATA)); xy = np.array(d["rows"], float)
x = xy[:, 0]; y = xy[:, 1]
P(f"SPARC RAR export: {len(x)} points; x=gbar/a0_can [{x.min():.4f}, {x.max():.1f}]; y=gobs/a0_can [{y.min():.4f}, {y.max():.1f}]")
P(f"a0_can = {A0C:.12e} m/s^2; the brief's 0.97e-10 = {0.97e-10/A0C:.4f} a0_can; 1.20e-10 = {1.20e-10/A0C:.4f} a0_can")


def mu_fam(name, u):
    if name == "mu1": return u / (1 + u)
    if name == "mu2": return 1 - (1 + u / 2) ** -2
    if name == "mu3": return 1 - (1 + u / 3) ** -3
    if name == "mu4": return 1 - (1 + u / 4) ** -4
    if name == "muinf": return 1 - np.exp(-u)
    if name == "std": return u / np.sqrt(1 + u ** 2)
    raise KeyError(name)


def solve_yb(name, xbar):
    """solve u*mu(u) = xbar for u>0 by Newton from a good start."""
    u = np.maximum(xbar, np.sqrt(xbar)) + 1e-12
    u = u.copy()
    for _ in range(200):
        if name == "mu1": mu = u / (1 + u); dmu = 1 / (1 + u) ** 2
        elif name == "mu2": mu = 1 - (1 + u / 2) ** -2; dmu = (1 + u / 2) ** -3
        elif name == "mu3": mu = 1 - (1 + u / 3) ** -3; dmu = (1 + u / 3) ** -4
        elif name == "mu4": mu = 1 - (1 + u / 4) ** -4; dmu = (1 + u / 4) ** -5
        elif name == "muinf": mu = 1 - np.exp(-u); dmu = np.exp(-u)
        elif name == "std": mu = u / np.sqrt(1 + u ** 2); dmu = (1 + u ** 2) ** -1.5
        f = u * mu - xbar
        step = f / (mu + u * dmu)
        u = u - step
        if np.max(np.abs(step) / np.maximum(u, 1e-30)) < 1e-14: break
    return u


FAMS = ["mu1", "mu2", "mu3", "mu4", "muinf", "std"]
res = {}
for nm in FAMS:
    # at locked a0 (s = 1): yb = g/a0 with xbar = x
    yb = solve_yb(nm, x)
    r = np.log10(y / yb)
    # best-fit scale s = a0_can/a0 : minimize rms of r
    ss = np.exp(np.linspace(-0.7, 0.7, 281))
    rr = []
    for s in ss:
        yb_s = solve_yb(nm, x * s) / s
        rr.append(np.std(np.log10(y / yb_s)))
    rr = np.array(rr); j = int(np.argmin(rr))
    s_best = float(ss[j]); a0_best = A0C * s_best
    yb_b = solve_yb(nm, x * s_best) / s_best
    rb = np.log10(y / yb_b)
    # rms at 0.97e-10 and 1.20e-10
    out = {}
    for tag, a0v in [("locked", A0C), ("0.97e-10", 0.97e-10), ("1.20e-10", 1.20e-10)]:
        s = A0C / a0v
        yb_ = solve_yb(nm, x * s) / s
        rt = np.log10(y / yb_)
        out[tag] = dict(a0=a0v, rms=float(np.std(rt)), mean=float(np.mean(rt)), med=float(np.median(rt)))
    out["best"] = dict(a0=a0_best, rms=float(rr[j]), mean=float(np.mean(rb)))
    out["shape_only"] = float(np.std(r - np.mean(r)))
    res[nm] = out
    P(f"{nm:<6} locked: rms {out['locked']['rms']:.5f} mean {out['locked']['mean']:+.5f} med {out['locked']['med']:+.5f} | "
      f"best a0 {a0_best:.4e} (rms {out['best']['rms']:.5f}) | 0.97e-10 rms {out['0.97e-10']['rms']:.5f} mean {out['0.97e-10']['mean']:+.5f} | "
      f"1.20e-10 rms {out['1.20e-10']['rms']:.5f} mean {out['1.20e-10']['mean']:+.5f}")

# ranking at the locked a0: smallest rms; tie <0.005 dex broken by |mean| (smallest offset)
rms_l = {nm: res[nm]["locked"]["rms"] for nm in FAMS}
best = min(FAMS, key=lambda nm: (rms_l[nm], abs(res[nm]["locked"]["mean"])))
P(f"\nranked by locked-a0 rms: " + ", ".join(f"{nm} {rms_l[nm]:.5f}" for nm in sorted(FAMS, key=lambda n: rms_l[n])))
P(f"tie band 0.005 dex: {[nm for nm in FAMS if rms_l[nm] <= rms_l[best] + 0.005]}")
P(f"recommended leader by (rms, |mean|): {best}")
# also: which family's best-fit a0 is closest to the locked a0 (the self-consistent choice)
near = min(FAMS, key=lambda nm: abs(np.log10(res[nm]["best"]["a0"] / A0C)))
P("closest best-fit a0 to the locked one: " + near + f" (a0_fit {res[near]['best']['a0']:.4e})")
json.dump(res, open(os.path.join(HERE, "sparc_mu_scan.json"), "w"), indent=1)
open(os.path.join(HERE, "sparc_mu_scan.out"), "w").write("\n".join(LOG) + "\n")
