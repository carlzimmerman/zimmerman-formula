"""XCP1 blind repeat on the new sky of amendment A1. blind_lib.py and blind_xcp1.py are used unchanged; only the input files are swapped.
nice -n 8 python3 -B -W ignore blind_new.py twins    zero points (writes blind_new_zero.json)
nice -n 8 python3 -B -W ignore blind_new.py sky      the new sky, once, and the join with the first blind reading"""
import json
import os
import sys
import numpy as np

_load = np.load
SWAP = {"clusters.npz": "clusters_sdss.npz", "shear_decade.npz": "shear_decade_sdss.npz",
        "twins_um_0.1_40_0.12_1.0.npz": "twins_sdss_um_0.1_40_0.12_1.0.npz", "twins_tng_0.1_40_0.12_1.0.npz": "twins_sdss_tng_0.1_40_0.12_1.0.npz"}


def swapped(f, *a, **k):
    d, n = os.path.split(str(f))
    if n == "shear_kids.npz":                                                     # no KiDS cluster in this sample
        return dict(O=np.zeros((0, 6, 5, 10)), Or=np.zeros((0, 6, 5, 10)), idx=np.zeros(0, int))
    return _load(os.path.join(d, SWAP[n]), *a, **k)


np.load = swapped
import blind_xcp1 as B
from blind_xcp1 import *

DROP = ("no third source bins", "no redshift from colours", "z below .15", "z above .15", "KiDS alone", "DECADE alone")
VAR = {k: v for k, v in variants().items() if k not in DROP}
rg = rings_of(.2, 1.5)
ZF = os.path.join(HERE, "blind_new_zero.json")
FIRST = dict(base=(.165, .093), held=(.058, .095), box=.022, var={                # first blind reading, from blind_sky.out and blind_choices.out
    "light from .35": (.174, .091), "light to 1.0": (.183, .102), "concentration free by .30": (.154, .095), "speeds inside .7": (.196, .104),
    "surplus of sources corrected": (.092, .094), "at least 15 galaxies": (.144, .100), "lighter half": (.107, .179), "heavier half": (.211, .133),
    "um": (.179, .093), "tng": (.151, .093)})


def twins():
    P(f"used clusters {(sky_n >= 8).sum()} of {NC}; no galaxy {(sky_n == 0).sum()}, 1 to 7 {((sky_n > 0) & (sky_n < 8)).sum()}")
    out = {}
    sd0 = light()["w"]
    for nm in ("um", "tng"):
        t = Twins(nm)
        q, e = t.zero(BASE)
        h, eh = t.zero(BASE, tau=.25)
        P(f"{nm}: thinning kept {np.round(t.keep[:3], 2)}, galaxies per used twin / wanted {np.round(t.have[:3] / t.want[:3], 3)}, used {(t.n >= 8).sum()} of {t.NT}")
        P("  zero point:", show(q, e), "\n  width held at .25:", show(h, eh))
        rng = np.random.default_rng(23)
        sd = np.where(sd0 > 0, 1 / np.sqrt(np.maximum(sd0, 1e-30)), 0)[t.src]
        a = []
        for k in range(30):
            s = t.stack(BASE, np.arange(t.NT) % 30 == k, t.Y / .7 + rng.normal(size=t.Y.shape) * sd)[0]
            a.append(read(s.sums(), s.PE, rg)["lnS"] - q["lnS"])
        P(f"  planted 0.7: read {np.exp(np.mean(a)):.3f} of S0, scatter of one sky {np.std(a, ddof=1):.3f}; {time.time() - T0:.0f} s")
        out[nm] = dict(lnS0=q["lnS"], e=e["lnS"], m=q["m"], s5=q["s5"], held=h["lnS"], var={n: float(t.zero(dict(BASE, **c), jk=False)[0]["lnS"]) for n, c in VAR.items()})
        P("  S0 under the variants:", {a: round(float(np.exp(b)), 3) for a, b in out[nm]["var"].items()})
    json.dump(out, open(ZF, "w"), indent=1)


def join(a, b, box):
    """two readings (value, chance), weights from the chance errors, common errors once"""
    w = np.array([1 / a[1] ** 2, 1 / b[1] ** 2])
    ln, ch = (w * [a[0], b[0]]).sum() / w.sum(), w.sum() ** -.5
    return (ln, ch) + words(ln, ch, box, a[0] * b[0] > 0)


def sky():
    from scipy.stats import chi2
    Z = json.load(open(ZF))
    u, t = Z["um"], Z["tng"]
    box = np.hypot((u["e"] + t["e"]) / 2 / 2 ** .5, abs(u["lnS0"] - t["lnS0"]) / 2)
    bj = (box + FIRST["box"]) / 2

    def one(ch, tau=None):
        o = dict(BASE, **ch)
        S, _ = sky_stack(o)
        q, e, _ = jack(S, rings_of(o["lo"], o["hi"]), sc=o["sc"], vr=o["vr"], reduced=True, tau=tau)
        return S, q, e

    def line(name, a, first):
        E, w, g = words(a[0], a[1], box)
        j = join(first, a, bj)
        P(f"  {name:30s} new sky {a[0]:+.3f} +- {a[1]:.3f}, E {E:.3f}, {w}, {g} | join {j[0]:+.3f} +- {j[1]:.3f}, E {j[2]:.3f}, {j[0] / j[2]:+.2f} E, {j[3]}, {j[4]}")

    S, q, e = one({})
    P(f"new sky: {S.N} clusters used; box error {box:.3f}, in the join {bj:.3f}\n  ", show(q, e))
    P("   light in rings", np.round(q["Y"], 1), "\n   error         ", np.round(q["eY"], 1), "\n   fit           ", np.round(q["mod"], 1))
    x, r, _ = S.sums()["ex"]
    cx = (x ** 2 / q["eY"] ** 2).sum()
    P(f"check 1 cross: chi2 {cx:.1f} for 10, p {chi2.sf(cx, 10):.3f}; check 2 random points {np.sqrt(np.mean((r / q['eY']) ** 2)):.3f} of the light's error; check 3 NFW chi2 {q['chi']:.1f} for {len(rg) - 1}, p {chi2.sf(q['chi'], len(rg) - 1):.4f}")
    P(f"light mass, sky over twins {q['m'] / np.sqrt(u['m'] * t['m']):.3f} +- {e['m'] / q['m']:.3f}; spread of speeds {q['s5'] / np.sqrt(u['s5'] * t['s5']):.3f} +- {e['s5'] / q['s5']:.3f}")
    a = (q["lnS"] - (u["lnS0"] + t["lnS0"]) / 2, e["lnS"])
    f = FIRST["base"]
    P(f"the two readings are {abs(a[0] - f[0]) / np.hypot(a[1], f[1]):.2f} chance errors apart")
    line("MAIN", a, f)
    _, h, eh = one({}, tau=.25)
    line("width held at .25", (h["lnS"] - (u["held"] + t["held"]) / 2, eh["lnS"]), FIRST["held"])
    for n, c in VAR.items():
        _, v, ev = one(c)
        line(n, (v["lnS"] - (u["var"][n] + t["var"][n]) / 2, ev["lnS"]), FIRST["var"][n])
    for n in ("um", "tng"):
        line(n + " alone", (q["lnS"] - Z[n]["lnS0"], e["lnS"]), FIRST["var"][n])
    P(f"{time.time() - T0:.0f} s")


twins() if sys.argv[1] == "twins" else sky()
