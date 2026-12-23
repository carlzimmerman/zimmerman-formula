#!/usr/bin/env python3
"""GSP2, blind second program: attacks on the result. AFTER THE FACT: written with the frozen numbers known. They change no word.
python3 -B attack.py share|scatter|words16|columns|dust|light|need|hdelta"""
from common import *

BOTH = ("fashi", "alfalfa")
CAN = A0["canonical"]
say = Say()


def share_():
    """T has no error from calibration in the rules. Move the zero of gas share by each entry and see T move"""
    B = json.load(open(os.path.join(HERE, "run_base.json")))
    for ft in FEET:
        for w in BOTH:
            o = B[f"{w}|{ft}"]
            b = o["b"]
            T = lambda x1, x2: (x1 - x2) / x1
            t0 = T(b[1], b[2])
            mv = {k: (T(b[1] + v[1], b[2] + v[2]), T(b[1] - v[1], b[2] - v[2])) for k, v in o["parts"].items()}
            up = math.sqrt(sum(max(max(a) - t0, 0) ** 2 for a in mv.values()))
            dn = math.sqrt(sum(min(min(a) - t0, 0) ** 2 for a in mv.values()))
            say(f"[{ft}] {w}: T {t0:+.2f}; chance {o['T_lo']:+.2f} to {o['T_hi']:+.2f}; calibration one error down to {t0 - dn:+.2f}, up to {t0 + up:+.2f}; B1 less B2 {b[1] - b[2]:+.3f}; largest: " + ", ".join(f"{k} {a[0]:+.2f}/{a[1]:+.2f}" for k, a in sorted(mv.items(), key=lambda q: -max(abs(q[1][0] - t0), abs(q[1][1] - t0)))[:3]))


def scatter():
    """random star-mass errors larger than 0.12: forecast and false trends made with the larger error"""
    for si, w in enumerate(BOTH):
        t = load(w)
        q = t["use"]
        for e in (0.08, 0.12, 0.16, 0.20, 0.24):
            rng = rng_for(40, si, int(100 * e))
            y = (t["v"] - fore(t, "law", CAN, e))[q]
            b = five(Design(t["mb"][q], cols_of(t, q)), y)
            base = drawn_in(t, e)
            f = []
            for _ in range(20):
                u = fake(base, "law", CAN, rng, es=e)
                k = u["use"]
                f.append(five(Design(u["mb"][k], cols_of(u, k)), (u["v"] - fore(u, "law", CAN, e))[k]))
            f = np.mean(f, 0)
            g = b - f
            say(f"{w}: star-mass error {e:.2f}: " + " ".join(f"{n} {g[i]:+.3f}" for i, n in enumerate(WANT)) + f"; T {(g[1] - g[2]) / g[1]:+.2f}; colour beside age {g[6]:+.3f}; false trend of A {f[3]:+.3f}")


def words16():
    """the whole judgement with larger random star-mass errors, false trends made with them too"""
    for e in (0.16, 0.20):
        ES[0] = e
        for fi, ft in enumerate(FEET):
            for si, w in enumerate(BOTH):
                t = load(w)
                rng = rng_for(46, si, fi, int(100 * e))
                say(f"star-mass error {e:.2f} [{ft:9s}] {w:7s} " + line(judge(t, "law", A0[ft], false_trend(t, "law", A0[ft], rng)[0], rng)))
    ES[0] = 0.12


def hdelta():
    """how good a clock is the listed H-delta for these discs?"""
    for w in BOTH:
        a, b = load(w), load(w, "r1")
        q = a["use"] & b["use"]
        st = np.floor((a["mb"][q] - 9) / 0.25).astype(int)
        m = lambda v: v - (np.bincount(st, v) / np.maximum(np.bincount(st), 1))[st]
        d, h = m(a["d"][q]), m(b["d"][q])
        say(f"{w}: inside mass steps, Dn4000 spreads by {d.std():.3f}, listed error {np.sqrt(np.mean(a['ed'][q] ** 2)):.3f}; H-delta by {h.std():.2f}, listed error {np.sqrt(np.mean(b['ed'][q] ** 2)):.2f}: noise makes {np.mean(a['ed'][q] ** 2) / d.var():.2f} and {np.mean(b['ed'][q] ** 2) / h.var():.2f} of the spread squared; like-with-like {np.corrcoef(d, h)[0, 1]:+.2f}; with gas share {np.corrcoef(d, m(a['x'][q]))[0, 1]:+.2f} and {np.corrcoef(h, m(a['x'][q]))[0, 1]:+.2f}")


def columns():
    """more columns beside gas share, size, age (and colour): anything that might stand behind age"""
    import csv as _c
    T = dict(np.load(S.B.OUT))
    for si, w in enumerate(BOTH):
        t = load(w)
        q = t["use"]
        y = (t["v"] - fore(t, "law", CAN))[q]
        f = false_trend(t, "law", CAN, rng_for(41, si))[0]
        n = int(q.sum())
        W = rng_for(42, si).integers(0, n, (100, n))
        base = [t[k][q] for k in ("x", "z_", "d", "c")]
        mb = t["mb"][q]
        rows = np.genfromtxt(LI.SGA, delimiter=",", skip_header=1, usecols=(2, 3, 7, 8, 16))
        C = np.load(CACHE)
        # atlas row by place and half-light axis
        if w == "fashi":
            key = {(round(float(a), 8), round(float(b), 8), round(float(c), 5)): i for i, (a, b, c) in enumerate(zip(T["msS"], T["mhi"] + S.HE, T["D"]))}
            j = np.array([key[(round(float(a), 8), round(float(b), 8), round(float(c), 5))] for a, b, c in zip(t["ms"], t["mg"], t["D"])])
            r = rows[T["sga"][j].astype(int)][q]
        else:
            fi = fibres()
            tr = cKDTree(unit(rows[:, 0], rows[:, 1]))
            d_, r_ = tr.query(unit(fi.ra.values[t["fib"][q]], fi.dec.values[t["fib"][q]]))
            r = rows[r_]
            say(f"  (ALFALFA atlas rows by the fibre's place: {np.mean(d_ * 206264.8 < 5):.3f} within 5 arcsec)")
        conc = L10(np.clip(r[:, 3] / (r[:, 2] * 30), 0.05, 1))             # half-light axis over the 26-mag axis: small = peaked
        ser = np.clip(np.where(np.isfinite(r[:, 4]) & (r[:, 4] > 0), r[:, 4], 1.0), 0.3, 6)
        more = {"as frozen": [], "distance": [L10(t["D"][q])], "tilt": [L10(np.sin(np.radians(t["tilt"][q])))], "how peaked the light is": [conc], "Sersic index": [ser], "mass squared": [(mb - 10.2) ** 2], "distance, tilt, peak, Sersic, mass squared": [L10(t["D"][q]), L10(np.sin(np.radians(t["tilt"][q]))), conc, ser, (mb - 10.2) ** 2]}
        for lab, m in more.items():
            D = Design(mb, {"b1": base[:2] + m, "b2": base[:3] + m, "a2": base + m})
            b1, b2, a2 = (D.one(k, y)[:5] for k in ("b1", "b2", "a2"))
            B2, A2 = D.one("b2", y, W), D.one("a2", y, W)
            g1, g2 = b1[0] - f[1], b2[0] - f[2]
            say(f"{w}: + {lab:44s} B1 {g1:+.3f} B2 {g2:+.3f} A {b2[2] - f[3]:+.3f}+-{B2[:, 2].std():.3f} A2 {a2[2] - f[4]:+.3f}+-{A2[:, 2].std():.3f} T {(g1 - g2) / g1:+.2f} (chance errors)")
        # finer steps; one source per galaxy
        D = Design(mb, cols_of(t, q), step=0.125)
        g = five(D, y) - f
        say(f"{w}: mass steps of 0.125: " + " ".join(f"{n_} {g[i]:+.3f}" for i, n_ in enumerate(WANT)))
        fb = t["fib"][q]
        u, c = np.unique(fb, return_counts=True)
        k = ~np.isin(fb, u[c > 1])
        if k.sum() < n:
            g = five(Design(mb[k], {a: [b[k] for b in v] for a, v in cols_of(t, q).items()}), y[k]) - f
            say(f"{w}: without the {n - int(k.sum())} discs that share a fibre: " + " ".join(f"{n_} {g[i]:+.3f}" for i, n_ in enumerate(WANT)))
        for lab, kw in (("W20 for W50", dict(w20=True)), ("hydrogen signal to noise at least 30", dict(snr=30))) if w == "fashi" else ():
            s_ = S.sample(**kw)
            kk = {(round(float(a), 8), round(float(b), 8), round(float(c), 5)): i for i, (a, b, c) in enumerate(zip(t["ms"], t["mg"], t["D"]))}
            i = np.array([kk.get((round(float(a), 8), round(float(b), 8), round(float(c), 5)), -1) for a, b, c in zip(s_["ms"], s_["mg"], s_["D"])])
            ok = i >= 0
            v = np.full(len(q), np.nan)
            v[i[ok]] = s_["v"][ok]
            p = q & np.isfinite(v)
            g = five(Design(t["mb"][p], cols_of(t, p)), (v - fore(t, "law", CAN))[p]) - f
            say(f"{w}: {lab} (n {int(p.sum())}): " + " ".join(f"{n_} {g[i]:+.3f}" for i, n_ in enumerate(WANT)))


def dust():
    """control 4 again, harder: stars are heavier with the colour a disc has WITHOUT dust; dust then blurs the colour we fit with"""
    for si, w in enumerate(BOTH):
        t = load(w)
        g = t["keep"]
        Z = np.stack([t[k][g] for k in ("d", "ms", "mg", "s")], 1)
        Z = (Z - Z.mean(0)) / Z.std(0)
        A = np.concatenate([np.ones((len(Z), 1)), Z, *[Z[:, [i]] * Z[:, [j]] for i in range(4) for j in range(i, 4)]], 1)
        b = np.linalg.lstsq(A, t["gra"][g], rcond=None)[0]
        r = t["gra"][g] - A @ b
        sc = 1.4826 * np.median(abs(r))
        for sd in (0.0, 0.04, 0.06):
            c0 = t["gra"].copy()
            c0[g] = A @ b + r * math.sqrt(max(1 - (sd / sc) ** 2, 0.0))
            rng = rng_for(43, si, int(100 * sd))
            o = []
            for _ in range(20):
                clean = dict(t, gra=c0)
                u = fake(clean, "law", CAN, rng, heavier=1.5)
                o.append(raw_slopes(u, "law", CAN) - false_trend(u, "law", CAN, rng, 5)[0])
            o = np.mean(o, 0)
            say(f"{w}: leftover colour spreads by {sc:.3f} mag, of it dust {sd:.2f}; stars heavier by 1.5 dex per mag of clean colour, the law true: " + " ".join(f"{n} {o[i]:+.3f}" for i, n in enumerate(WANT)) + f"; colour beside age {o[6]:+.3f}; T {(o[1] - o[2]) / o[1]:+.2f}")


def light():
    """star masses from 3.4 micron light (WISE), where dust and age matter least: 0.5 per unit of light for every disc"""
    J = json.load(open(os.path.join(UP, "APF1_apertif_fresh_outer_speeds", "apf1_light.json")))["fw"]
    rows = list(csv.DictReader(open(LI.SGA)))
    T = dict(np.load(S.B.OUT))
    t = load("fashi", "r3")
    t0 = load("fashi")
    key = {(round(float(a), 8), round(float(b), 8), round(float(c), 5)): i for i, (a, b, c) in enumerate(zip(T["msS"], T["mhi"] + S.HE, T["D"]))}
    j = np.array([key[(round(float(a), 8), round(float(b), 8), round(float(c), 5))] for a, b, c in zip(t["ms"], t["mg"], t["D"])])
    L = [LI.light(rows[i]) for i in T["sga"][j].astype(int)]
    fw, gr = np.array([a["fw"] for a in L]), np.array([a["gr"] for a in L])
    for lab, c1 in (("with its colour term", J["c1"]), ("no colour term", 0.0)):
        ms = L10(0.5 * np.where(fw > 0, fw, np.nan)) + 2 * L10(t["D"]) + J["c0"] + c1 * (gr - 0.6)
        u = dict(t, ms=np.where(np.isfinite(ms), ms, 0))
        ok = np.isfinite(ms)
        d = (ms - t["ms"])[t["keep"] & ok]
        u["ms"] = u["ms"] - np.median(d)                               # same middle as the frozen masses; only who is heavy changes
        u["mb"] = L10(10 ** u["ms"] + 10 ** u["mg"])
        u["x"] = share(u["ms"], u["mg"], u["mb"])
        u["v"] = t["v"] + S.J["lean"] * u["x"]
        u = finish(cutrows(u, ok & (u["mb"] >= 9) & (u["mb"] < 11.5)))
        for fi, ft in enumerate(FEET):
            f = false_trend(u, "law", A0[ft], rng_for(44, fi))[0]
            say(f"fashi [{ft}], star masses from 3.4 micron light, {lab} (colour slope {c1:+.3f}; {np.median(d):+.3f} above the frozen masses in the middle, taken off; spread {1.4826 * np.median(abs(d - np.median(d))):.3f}): " + line(judge(u, "law", A0[ft], f, rng_for(45, fi))))


def need():
    """how much heavier must old stars be AT ONE COLOUR to remove age's slope, and what do star-formation models say?"""
    B = json.load(open(os.path.join(HERE, "run_base.json")))
    for w in BOTH:
        o = B[f"{w}|canonical"]
        for i, n in ((3, "A"), (4, "A2")):
            per = o["parts"]["ages at one colour"][i]
            h = -0.10 * o["b"][i] / per
            say(f"{w}: {n} {o['b'][i]:+.3f} goes to zero if stars are heavier by {h:.3f} dex per standard deviation of age at one colour, that is {h / o['left']:.2f} dex per unit of Dn4000")
    E = os.path.join(REPO, "_external_data")
    fl = [os.path.join(E, "fjd1_fastspec", a) for a in ("bright400_v4.0.npy", "extra300_v4.0.npy", "bright100_v4.0.npy")] + [os.path.join(E, "desi_dr1_fastspecfit_iron", a) for a in ("lens_files_S_v4.0.npy", "control_files_v4.0.npy")]
    c = ("TARGETID", "Z", "FLUX_G", "FLUX_R", "FLUX_W1", "LOGMSTAR", "DN4000", "DN4000_IVAR", "ZWARN", "SNR_R")
    Q = {k: np.concatenate([np.load(f)[k] for f in fl]).astype(float) for k in c}
    _, i = np.unique(Q["TARGETID"], return_index=True)
    Q = {k: v[i] for k, v in Q.items()}
    ok = (Q["Z"] > 0.01) & (Q["Z"] < 0.09) & (Q["FLUX_G"] > 0) & (Q["FLUX_R"] > 0) & (Q["DN4000_IVAR"] > 400) & (Q["DN4000"] > 0.9) & (Q["DN4000"] < 2.3) & (Q["LOGMSTAR"] > 8.5)
    gr = np.where(ok, 2.5 * L10(np.maximum(Q["FLUX_R"], 1e-9) / np.maximum(Q["FLUX_G"], 1e-9)), 0)
    ok &= (gr > 0.2) & (gr < 1.1)
    D = 299792.458 * Q["Z"] / 70 * (1 + 0.75 * Q["Z"])
    for lab, fx in (("r", "FLUX_R"), ("3.4 micron", "FLUX_W1")):
        k = ok & (Q[fx] > 0)
        ml = Q["LOGMSTAR"][k] - L10(Q[fx][k]) - 2 * L10(D[k])
        for lab2, u in (("all", np.ones(k.sum(), bool)), ("coloured and aged like the discs (g - r 0.35 to 0.8, Dn4000 1.1 to 1.7)", (gr[k] > 0.35) & (gr[k] < 0.8) & (Q["DN4000"][k] > 1.1) & (Q["DN4000"][k] < 1.7))):
            for m in (True, False):
                A = np.stack([np.ones(u.sum()), gr[k][u] - 0.6, Q["DN4000"][k][u] - 1.4, Q["Z"][k][u]] + ([Q["LOGMSTAR"][k][u] - 10] if m else []), 1)
                y, ww = ml[u], np.ones(u.sum())
                for _ in range(20):
                    b = np.linalg.solve((A.T * ww) @ A, (A.T * ww) @ y)
                    r = y - A @ b
                    ww = np.minimum(1, 1.5 * 1.4826 * np.median(abs(r)) / np.maximum(abs(r), 1e-9))
                say(f"DESI galaxies below redshift 0.09, FastSpecFit star masses, {lab2}, n {int(u.sum())}: star mass per {lab} light {b[1]:+.2f} dex per mag of g - r, {b[2]:+.2f} dex per unit of Dn4000 at one colour{' and mass' if m else ''}; leftover {1.4826 * np.median(abs(r)):.2f}")


if __name__ == "__main__":
    k = sys.argv[1]
    say("AFTER THE FACT")
    dict(share=share_, scatter=scatter, columns=columns, dust=dust, light=light, need=need, words16=words16, hdelta=hdelta)[k]()
    say.save("attack_" + k)
