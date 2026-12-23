"""XCP1 blind repeat, main program.
nice -n 8 python3 -B blind_xcp1.py twins       zero points of both boxes and planted tests; the sky enters by its noise and its number of galaxies only
nice -n 8 python3 -B blind_xcp1.py sky         the sky, once, with checks and variants (needs blind_zero.json)"""
import json
import sys
import time
from blind_lib import *

T0 = time.time()
P = lambda *a: print(*a, flush=True)
NG = 40
C = np.load(os.path.join(DATA, "clusters.npz"))
z, M, kids = C["z"], C["M"], C["kids"]
typ = np.char.strip(C["type"])
photo = typ == "photo_z"
NC = len(z)
REACH = np.where(photo, 6000., 1500.)
V2 = V200(M, z)
SH = np.clip(np.searchsorted(SHELL, z, "right") - 1, 0, 4)
sky_mid, sky_n = middles(C["I"], C["R"], C["V"], NC, V2, REACH)
_light = {}


def light(low=True, boost=False):
    if (low, boost) not in _light:
        _light[low, boost] = load_light(z, M, low, boost)
    return _light[low, boost]


def rings_of(lo, hi):
    return np.flatnonzero((RMID > lo) & (RMID < hi))


BASE = dict(lo=.2, hi=1.5, sc=.15, vr=None, low=True, boost=False, nmin=8, sel=None)


def weights(n, L, ok):
    return np.where(ok, 1 / (L + 3 / np.maximum(n, 1) + .35 ** 2), 0.)


def sky_stack(o, seed=11):
    l = light(o["low"], o["boost"])
    sel = np.ones(NC, bool) if o["sel"] is None else o["sel"]
    W = weights(sky_n, light_noise(l["w"], rings_of(.2, 1.5)), sel & (sky_n >= o["nmin"]))
    g = np.random.default_rng(seed).permutation(NC) % NG
    return Stack(W, g, NG, l["y"], l["w"], l["b"], l["a"], C["I"], C["R"], (C["V"] - sky_mid[C["I"]]) / V2[C["I"]], sky_n,
                 extra=[l["x"], l["r"], l["rx"]]), W


class Twins:
    def __init__(s, nm):
        d = np.load(os.path.join(DATA, f"twins_{nm}_0.1_40_0.12_1.0.npz"))
        s.nm, s.src, s.Y, s.h, zb = nm, d["src"], d["Y"], d["h"], float(d["zb"])
        I, R, V = d["I"], d["R"].astype(float), d["V"].astype(float)
        s.NT = len(s.src)
        v2, rc = V200(d["MX"], zb), REACH[s.src]
        assert (s.src == np.repeat(np.arange(NC), 30)).all()
        rng = np.random.default_rng(5)
        u, keep = rng.random(len(I)), np.ones(5)
        want = np.array([sky_n[(SH == q) & (sky_n >= 8)].mean() for q in range(5)])
        for it in range(6):                                                       # thin until used twins hold as many galaxies as used clusters
            k = u < keep[SH[s.src[I]]]
            mid, n = middles(I[k], R[k], V[k], s.NT, v2, rc)
            have = np.array([n[(SH[s.src] == q) & (n >= 8)].mean() for q in range(5)])
            if np.abs(have / want - 1).max() < .01 or it == 5:
                break
            keep = np.minimum(1, keep * (want / have) ** 1.15)
        s.I, s.R, s.n, s.keep, s.have, s.want = I[k], R[k], n, keep, have, want
        s.v = (V[k] - mid[s.I]) / v2[s.I]
        hs, ih = np.unique(s.h, return_inverse=True)
        s.g = (np.random.default_rng(7).permutation(len(hs)) % NG)[ih]

    def stack(s, o, only=None, Y=None):
        l = light(o["low"], o["boost"])
        sel = np.ones(NC, bool) if o["sel"] is None else o["sel"]
        ok = sel[s.src] & (s.n >= o["nmin"])
        if only is not None:
            ok &= only
        W = weights(s.n, light_noise(l["w"], rings_of(.2, 1.5))[s.src], ok)
        S = Stack(W, s.g, NG, s.Y if Y is None else Y, l["w"][s.src], l["b"][s.src], np.zeros((s.NT, 10)), s.I, s.R, s.v, s.n)
        ns = (sel & (sky_n >= o["nmin"])).sum()
        return S, W, S.N / ns

    def zero(s, o, jk=True, tau=None):
        S, W, mult = s.stack(o)
        kw = dict(sc=o["sc"], nmul=mult, vr=o["vr"], tau=tau)
        rg = rings_of(o["lo"], o["hi"])
        if jk:
            return jack(S, rg, **kw)[:2]
        return read(S.sums(), S.PE, rg, **kw), None


def show(q, e=None):
    t = f"S {np.exp(q['lnS']):.3f}" + (f" +- {np.exp(q['lnS']) * e['lnS']:.3f}" if e else "")
    return t + f"; light mass / X-ray mass {q['m']:.3f}" + (f" +- {e['m']:.3f}" if e else "") + f"; spread at .5 R200X {q['s5']:.3f} V200X" + (f" +- {e['s5']:.3f}" if e else "") + f"; c {q['c']:.2f}, c of galaxies {q['cg']:.2f}, width {q['tau']:.2f}, floors {np.round(q['f'], 2)}"


def variants():
    ok = sky_n >= 8
    med = np.median(M[ok])
    return {"light from .35": dict(lo=.35), "light to 1.0": dict(hi=1.0), "concentration free by .30": dict(sc=.30),
            "speeds inside .7": dict(vr=.7), "no third source bins": dict(low=False), "surplus of sources corrected": dict(boost=True),
            "at least 15 galaxies": dict(nmin=15), "no redshift from colours": dict(sel=~photo), "lighter half": dict(sel=M < med),
            "heavier half": dict(sel=M >= med), "z below .15": dict(sel=z < .15), "z above .15": dict(sel=z >= .15),
            "KiDS alone": dict(sel=kids), "DECADE alone": dict(sel=~kids)}


def twins_stage():
    P(f"used sky clusters {(sky_n >= 8).sum()} of {NC} ({(kids & (sky_n >= 8)).sum()} KiDS); mean galaxies per shell {[round(float(sky_n[(SH == q) & (sky_n >= 8)].mean()), 1) for q in range(5)]}")
    out = {}
    for nm in ("um", "tng"):
        t = Twins(nm)
        P(f"\n{nm}: thinning kept {np.round(t.keep, 2)}, used {(t.n >= 8).sum()} of {t.NT}, galaxies per used twin / wanted {np.round(t.have / t.want, 3)}; {time.time() - T0:.0f} s")
        q, e = t.zero(BASE)
        P("  zero point:", show(q, e), f"; {time.time() - T0:.0f} s")
        o = out[nm] = dict(lnS0=q["lnS"], e=e["lnS"], m=q["m"], em=e["m"], s5=q["s5"], es5=e["s5"], tau=q["tau"], var={})
        qf, ef = t.zero(BASE, tau=.25)
        P("  width held at .25:", show(qf, ef))
        l = light()
        rng = np.random.default_rng(23)
        rg = rings_of(.2, 1.5)
        sd = np.where(l["w"] > 0, 1 / np.sqrt(np.maximum(l["w"], 1e-30)), 0)[t.src]
        for plant in (1., .7):
            a, b = [], []
            for k in range(30):
                only = np.arange(t.NT) % 30 == k
                S, W, _ = t.stack(BASE, only, t.Y / plant + rng.normal(size=t.Y.shape) * sd)
                s = S.sums()
                r = read(s, S.PE, rg)
                a.append(r["lnS"] - q["lnS"])
                b.append(read(s, S.PE, rg, tau=.25)["lnS"] - qf["lnS"])
            a, b = np.array(a), np.array(b)
            P(f"  planted {plant}: 30 skies as noisy as ours read {np.exp(a.mean()):.3f} +- {a.std(ddof=1) / 30 ** .5:.3f} of S0, scatter of one sky {a.std(ddof=1):.3f} in ln S; width held: {np.exp(b.mean()):.3f}, scatter {b.std(ddof=1):.3f}; {time.time() - T0:.0f} s")
            o[f"plant{plant}"] = [float(a.mean()), float(a.std(ddof=1))]
        for name, ch in variants().items():
            o["var"][name] = float(t.zero(dict(BASE, **ch), jk=False)[0]["lnS"])
        P("  S0 under the variants:", {a: round(float(np.exp(b)), 3) for a, b in o["var"].items()}, f"{time.time() - T0:.0f} s")
    u, t = out["um"], out["tng"]
    P(f"\nS0 = {np.exp((u['lnS0'] + t['lnS0']) / 2):.3f} (geometric mean)")
    json.dump(out, open(os.path.join(HERE, "blind_zero.json"), "w"), indent=1)


def words(ln, chance, box, same=True):
    E = np.sqrt(chance ** 2 + box ** 2 + .05 ** 2 + .07 ** 2 + .03 ** 2)
    a = abs(ln)
    w = "DIFFERENCE SEEN" if a >= 3 * E and same else "HINT" if a >= 2 * E else "NO DIFFERENCE" if E <= .12 else "CANNOT TELL"
    g = "GONE" if ln < .15 and w == "NO DIFFERENCE" else "STAYS" if ln >= .25 and ln >= 2 * E else "OPEN"
    return E, w, g


def sky_stage():
    from scipy.stats import chi2
    Z = json.load(open(os.path.join(HERE, "blind_zero.json")))
    u, t = Z["um"], Z["tng"]
    l0 = (u["lnS0"] + t["lnS0"]) / 2
    box = np.hypot((u["e"] + t["e"]) / 2 / 2 ** .5, abs(u["lnS0"] - t["lnS0"]) / 2)
    rg = rings_of(.2, 1.5)

    def one(ch):
        o = dict(BASE, **ch)
        S, W = sky_stack(o)
        q, e, _ = jack(S, rings_of(o["lo"], o["hi"]), sc=o["sc"], vr=o["vr"], reduced=True)
        return S, W, q, e

    S, W, q, e = one({})
    P(f"sky: {S.N} clusters used, box error {box:.3f}")
    P("  ", show(q, e))
    P("   light in rings", np.round(q["Y"], 1), "\n   error         ", np.round(q["eY"], 1), "\n   fit           ", np.round(q["mod"], 1))
    s = S.sums()
    x, r, rx = s["ex"]
    cx = (x ** 2 / q["eY"] ** 2).sum()
    px, pf = chi2.sf(cx, 10), chi2.sf(q["chi"], len(rg) - 2 + 1)
    P(f"check 1 cross signal: chi2 {cx:.1f} for 10, p {px:.3f}")
    P(f"check 2 random points: rms of signal / light error {np.sqrt(np.mean((r / q['eY']) ** 2)):.3f}")
    P(f"check 3 NFW fit: chi2 {q['chi']:.1f} for {len(rg) - 1} (mass free, concentration held softly), p {pf:.4f}")
    res = {}
    for name, ch in variants().items():
        _, _, a, b = one(ch)
        res[name] = (a["lnS"] - (u["var"][name] + t["var"][name]) / 2, b["lnS"], a, b)
    same = res["KiDS alone"][0] * res["DECADE alone"][0] > 0
    ln = q["lnS"] - l0
    E, w, g = words(ln, e["lnS"], box, same)
    P(f"\nln S' = {ln:+.3f} +- {e['lnS']:.3f} (chance), E {E:.3f}, {ln / E:+.2f} E; S' {np.exp(ln):.3f}; words: {w}, {g}")
    k, d = res["KiDS alone"], res["DECADE alone"]
    P(f"KiDS alone {k[0]:+.3f} +- {k[1]:.3f}; DECADE alone {d[0]:+.3f} +- {d[1]:.3f}; check 4: apart by {abs(k[0] - d[0]) / np.hypot(k[1], d[1]):.2f} errors")
    P(f"light mass, sky over twins: {q['m'] / np.sqrt(u['m'] * t['m']):.3f} +- {e['m'] / q['m']:.3f}; spread of speeds, sky over twins {q['s5'] / np.sqrt(u['s5'] * t['s5']):.3f} +- {e['s5'] / q['s5']:.3f}")
    for name, v in res.items():
        if "alone" not in name:
            P(f"  {name:32s} ln S' {v[0]:+.3f} +- {v[1]:.3f}, E {words(v[0], v[1], box, same)[0]:.3f}, {words(v[0], v[1], box, same)[1:]}")
    for nm, o in (("UniverseMachine alone", u), ("TNG300 alone", t)):
        v = q["lnS"] - o["lnS0"]
        P(f"  {nm:32s} ln S' {v:+.3f}, {words(v, e['lnS'], box, same)[1:]}")
    P(f"{time.time() - T0:.0f} s")


if __name__ == "__main__":
    twins_stage() if sys.argv[1] == "twins" else sky_stage()
