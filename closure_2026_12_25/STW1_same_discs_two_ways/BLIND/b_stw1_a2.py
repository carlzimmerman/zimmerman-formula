"""STW1 addendum A2, second program: the gas trend, line against line, built on LWT1's second program (its line builder, halo function, slope reader and way with mass errors) and on this folder's b_stw1_a1.py for the recipe.
    nice -n 5 python3 -B -W ignore b_stw1_a2.py check
    ...                            b_stw1_a2.py sky 0|-0.04 FIRST LAST
    ...                            b_stw1_a2.py read O|L|E found|mended|stars|weights PICTURE full|short [SNR]     PICTURE: canonical alt light light1 moster lightcold
    ...                            b_stw1_a2.py join
Parts are kept in the folder named by STW1_A1_WORK, outside the repository. No reading unless check and sky have passed.
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, json, glob, math
HERE = os.path.dirname(os.path.abspath(__file__)); TOP = os.path.normpath(os.path.join(HERE, "..", "..", "..")); LW = os.path.join(TOP, "closure_2026_12_24", "LWT1_line_width_reading", "second_program"); sys.path[:0] = [LW, HERE]; sys.dont_write_bytecode = True
import lwt1b_lib as B, lwt1b as M, lwt1b_after as AF
import numpy as np, pandas as pd
import b_stw1_a1 as A1
L10 = B.L10; WORK = os.path.join(A1.WORK, "a2"); os.makedirs(WORK, exist_ok=True); OUT = []; END = "Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."
LINE = dict(light=(11.786, .667), light1=(11.695, .641), lightcold=(11.786, .667)); XL = (10.366, 1.352)
def say(s=""): print(s, flush=True); OUT.append(s)

# ---------------------------------------------------------------- lines for halos of light: LWT1's builder with another halo
_built = B.built
def built(t, model="law", a0=None, own=9.0, side=1.0, s=0.0, sm=0.0, g=0.0, sz=0.0, szlean=0.0, dm=0.0, dc=0.0, **kw):
    """log of the built width. Halos of light: bare and squeezed, the middle of the two logs. The halo is set by the disc's own r-light star mass and does not follow a change of the star scale, for bent light weighed it"""
    if model not in LINE: return _built(t, model, a0, own, side, s, sm, g, sz, szlean, **(dict(kw, dm=dm, dc=dc) if model != "law" else kw))
    ms = t["ms"] + s + sm * (t["ms"] - 10.5); v, r = B.speeds(ms, t["mg"] + g, t["lre"] + sz + szlean * B.share(t["ms"], t["mg"]), t["n"], "law", 0.0, **kw); b = v * v          # the law with a0 = 0 is the ordinary matter alone
    a, c = LINE[model]; lM = a + c * (XL[0] + XL[1] * (t["ms"] + t.get("hoff", 0.) - 10.4) - 10.4) + dm; h = B.halo_v2(r, lM[:, None], dc) / (1. if model == "lightcold" else B.COLD); q = h * (.45 + .38 * (5.41 * b / h + 1.16) ** .53)
    return .5 * (L10(B.width(np.sqrt(b + h), t["sini"], own, side)) + L10(B.width(np.sqrt(b + q), t["sini"], own, side)))
B.built = built
def picture(p): return dict(a0=B.A0[p]) if p in B.A0 else dict(model=p)

# ---------------------------------------------------------------- the mending
def table():
    """LWT1's table with FASHI's listed share, noise and flux, and the change of star mass by redshift"""
    T = B.table(); F = pd.read_csv(os.path.join(A1.EXT, "fashi_dr2_2026_10_18", "fashi_dr2.csv"), usecols=["fashi_id", "completeness", "rms_beam"]).set_index("fashi_id").reindex(T["n"]); T["found"], T["noise"] = F.completeness.values, F.rms_beam.values; assert np.isfinite(T["found"]).all(); T["dk"] = A1.dstar(T["cz"] / A1.CL, T["gr"], A1.SR); return T
def mend(T, stars=True, **kw):
    """star masses corrected first, then LWT1's levelling, then the signal the line would have if 0.2 dex broader than usual for its masses and tilt"""
    T = dict(T, msS=T["msS"] + T["dk"]) if stars else T; P = B.put(T, **kw); r = B.put(T, level=kw.get("level", ("ms", "lre", "ln"))) if kw.get("ms", "msS") != "msS" else P; P["hoff"] = r["ms"] - P["ms"]
    a, b, y = r["ms"] - 10, r["mg"] - 9.7, P["lw"] - L10(2 * P["sini"]); X = np.c_[np.ones(len(a)), a, b, a * a, a * b, b * b]; k = (P["snr"] >= 8) & (P["i"] >= 30) & np.isfinite(y) & np.isfinite(a) & (B.tot(r["ms"], r["mg"]) > 9) & (B.tot(r["ms"], r["mg"]) < 11.5); u = X @ np.linalg.lstsq(X[k], y[k], rcond=None)[0] + L10(2 * P["sini"]) + A1.BROAD
    P["snb"] = P["snr"] * A1.sn_w(10 ** u) / A1.sn_w(P["W"]); P["wt"] = 1 / np.maximum(P["found"], A1.FLOOR); return P
STATE = dict(found=(False, False), mended=(True, True), stars=(True, False), weights=(False, True))
def discs(T, g, state, snr=15, **kw):
    st, wc = STATE[state]; t = B.pick(mend(T, st, **kw), g, snr=snr)
    if wc: k = t["snb"] >= snr; t = {a: b[k] for a, b in t.items()}
    else: t["wt"] = np.ones(len(t["lw"]))
    return t

# ---------------------------------------------------------------- the two readers, two ways with mass errors
SEALED = B.slope
def gsh1(y, x, mb, w0=None):
    k = np.isfinite(y) & np.isfinite(x) & (mb >= 9) & (mb < 11.5); k = k if w0 is None else k & (w0 > 0); return B.huber(y[k], x[k], mb[k], None if w0 is None else w0[k])
READ = dict(gsh1=gsh1, second=SEALED)
def undone(t, F, how, w0=None, **kw):
    B.slope = READ[how]
    try: return B.undone(t, t["lw"], F, w0=w0, **kw)
    finally: B.slope = SEALED
def crowd(t, F, how, w0=None, e=.12):
    """GSH1's way: each listed mass moved to its likely true value by the crowding of the listed ones"""
    a, b = B._dens(t["ms"], t["mg"]); f = 0; h, w = np.polynomial.hermite_e.hermegauss(5)
    for z, q in zip(h, w): f = f + q / w.sum() * np.einsum("in,jn,ijn->n", B.lagr(B.DS, np.clip(e * e * a + e * z, -.5, .5)), B.lagr(B.DG, np.clip(t["eg"] ** 2 * b, -.3, .3)), F)
    return READ[how](t["lw"] - f, B.share(t["ms"], t["mg"]), B.tot(t["ms"], t["mg"]), w0)

def reading(T, g, state, pic, full, snr=15, redraw=100):
    base = picture(pic); t = discs(T, g, state, snr); F = B.grid(t, **base); w = t["wt"]; N = len(w); o = dict(n=N, neff=float(w.sum() ** 2 / (w * w).sum()), group=g, state=state, picture=pic, snr=snr); R = tuple(READ)
    one = lambda t, F, **kw: np.array([undone(t, F, h, t["wt"], **dict(dict(reps=4), **kw)) for h in R]); b = one(t, F, reps=8); b4 = one(t, F); rng = np.random.default_rng(4242)
    D = []
    for i in range(redraw): m = np.bincount(rng.integers(0, N, N), minlength=N) * w; D.append([undone(t, F, h, m, reps=1, seed=100 + i) for h in R])
    D = np.array(D); o["slope"], o["chance"], o["crowd"] = b, D.std(0), np.array([crowd(t, F, h, w) for h in R]); o["draws"] = D; o["raw"] = np.array([READ[h](t["lw"] - F[2, 1], B.share(t["ms"], t["mg"]), B.tot(t["ms"], t["mg"]), w) for h in R])
    if not full: return o
    q = lambda **kw: one(t, B.grid(t, **dict(base, **kw))) - b4; two = lambda k, a: .5 * (q(**{k: a}) - q(**{k: -a})); E = {"chance": o["chance"], "builder": M.BUILDER, "star sizes": M.SIZES, "tilt lean": M.TILTLEAN[g]}
    E["own motion"] = .5 * (q(own=12.) - q(own=6.)); E["one side brighter"] = q(side=1.3); E["hydrogen radius"] = two("rh", .05); E["its lean"] = two("rhlean", .03); lay = np.array([q(layout=k) for k in ("apert", "ring", "lean")] + [[0, 0]]); E["gas layout"] = .5 * (lay.max(0) - lay.min(0))
    def again(**kw): u = discs(T, g, state, snr, **kw); return one(u, B.grid(u, **base))
    E["levelling"] = .5 * (again(level=("lre", "ln")) - b4); er = np.sqrt(sum(np.asarray(v, float) ** 2 * np.ones(2) for v in E.values()))
    X = {"star scale": q(s=.10), "its drift": q(sm=.03), "gas scale": q(g=.06), "star-mass error": .5 * (one(t, F, es=.16) - one(t, F, es=.08))}; v = np.array([b4, again(ms="z"), again(ms="w1")]); X["star masses"] = .5 * (v.max(0) - v.min(0)); o["bands"] = v
    if pic not in B.A0: X["halo mass"], X["concentration"] = q(dm=.10), q(dc=.05)
    o["reading_error"] = er; o["full_error"] = np.sqrt(er ** 2 + sum(a * a for a in X.values())); o["parts"] = {k: (np.asarray(v, float) * np.ones(2)) for k, v in {**E, **X}.items()}; return o

# ---------------------------------------------------------------- made-up surveys
def survey(T0, plant, rng, a0=B.A0["canonical"], more=2):
    """LWT1's made-up sky with FASHI's losses: parents are real discs drawn by one over the listed share, each given a new tilt, a width by the law (times ten to the planted slope times gas share), errors in every listed number; then a line is kept with the share FASHI's formula gives for its flux, width and noise. Star light is listed as seen in shifted bands"""
    P = mend(T0); mb = B.tot(P["ms"], P["mg"]); k = np.flatnonzero((P["snr"] > 9) & (P["i"] > 30) & np.isfinite(P["ms"]) & (mb > 8.3) & (mb < 12)); w = P["wt"][k]; k = rng.choice(k, more * len(k), p=w / w.sum()); P = {a: b[k] for a, b in P.items() if isinstance(b, np.ndarray) and len(b) == len(T0["W"])}; N = len(k); n = lambda s: rng.normal(size=N) * s
    m = P["ms"]; c = np.polyfit(P["mg"], m, 3); d = m - np.polyval(c, P["mg"]); v = (1.4826 * np.median(abs(d))) ** 2; ms = np.polyval(c, P["mg"]) + d * math.sqrt(max(1 - .12 ** 2 / v, .3)); mg, lre = P["mg"].copy(), P["lre"] + n(.05); ci = rng.uniform(0, 1, N); q0 = np.clip(.2 + n(.04), .1, .35); q = np.clip(np.sqrt(q0 ** 2 + (1 - q0 ** 2) * ci ** 2) * (1 - abs(n(.05)) * ci) + n(.01), .07, 1)
    V, _ = B.speeds(ms, mg, lre, P["n"], "law", a0, rh=n(.06)); V = V * 10 ** (n(.035) + plant * B.share(ms, mg))[:, None]; e = np.hypot(P["eW"] / P["W"], .02); W = B.width(V, np.sqrt(1 - ci ** 2)) * np.maximum(1 + n(1.) * e, .3); dd = n(.025); Tk = dict(T0, msS=T0["msS"] + T0["dk"]); fn = {a: B.drift(Tk, Tk[b], law_of=True) for a, b in (("ms", "msS"), ("lre", "lre"), ("ln", "ln"))}
    flux = n(1.) * P["eg"]; mhi = mg - L10(1.33) + flux + 2 * dd; S = P["Sb"] / 1000 * 10 ** (flux + mg - P["mg"]); t = {a: P[a] for a in ("seen", "eg", "noise", "dk", "gr", "cz")}
    t.update(W=W, eW=P["eW"] / P["W"] * W, snr=P["snr"] * A1.sn_w(W) / A1.sn_w(P["W"]) * 10 ** flux, D=P["D"] * 10 ** dd, sba=q, i=B.tilt(q), mhi=mhi, mg=mhi + L10(1.33), msS=ms + n(.12) + 2 * dd + fn["ms"](q, mhi) - P["dk"], lre=lre + dd + fn["lre"](q, mhi), ln=np.clip(P["ln"] + n(.03) + fn["ln"](q, mhi), L10(.5), L10(6)), found=A1.found(S, W, P["noise"])); t["z"] = t["w1"] = t["msS"]
    k = (rng.random(N) < t["found"]) & (t["snr"] >= 8) & np.isfinite(t["found"]); return {a: b[k] for a, b in t.items()}

# ---------------------------------------------------------------- stages
def save(name, o): json.dump(o, open(os.path.join(WORK, name + ".json"), "w"), default=lambda v: np.asarray(v).tolist()); open(os.path.join(WORK, name + ".txt"), "w").write("\n".join(OUT) + "\n")
def check():
    T = table(); good = True; o = {}
    for ft in B.A0:
        st = json.load(open(os.path.join(LW, "parts", f"lwt1b_run_O_{ft}.json")))["law"]; sm = json.load(open(os.path.join(LW, "lwt1b_same.json"))); t = discs(T, "O", "found"); F = B.grid(t, a0=B.A0[ft]); w = t["wt"]; ld = lambda how: AF.layon(t, F, how)
        r = undone(t, F, "second", w); pairs = [("its slope", r, st["beta"])] + [(f"{n}, {way}", fn(t, F, how), sm[f"real|O|{ft}|{how}"][key]) for n, how in (("biweight", "biweight"), ("Huber", 1.5)) for way, fn, key in (("undone", AF.layon, "built"), ("crowding", AF.bayes, "built_crowd"))] + [("crowding, this program", crowd(t, F, "second", w), sm[f"real|O|{ft}|biweight"]["built_crowd"])]
        for n, a, b in pairs: ok = abs(a - b) < 1e-4; good &= ok; say(f"   {'PASS' if ok else 'FAIL'} (a) O, {ft}, {len(w)} discs, {n}: {a:+.4f}, stored {b:+.4f}")
        say(f"        GSH1's own reader (huber, steps in mass), used below: undone {undone(t, F, 'gsh1', w):+.4f}, crowding {crowd(t, F, 'gsh1', w):+.4f}")
    p = reading(T, "O", "found", "canonical", True, redraw=100); st = json.load(open(os.path.join(LW, "parts", "lwt1b_run_O_canonical.json")))["law"]; ok = abs(p["full_error"][1] - st["full_error"]) < 1e-3; good &= ok; say(f"   {'PASS' if ok else 'FAIL'} (a) its full error, second reader, canonical: {p['full_error'][1]:.4f}, stored {st['full_error']:.4f}"); save("check", dict(ok=bool(good)))
def sky(plant, a, b):
    T = table(); plant = float(plant); o = []
    for s in range(int(a), int(b) + 1):
        U = survey(T, plant, np.random.default_rng(7700 + s)); r = []
        for st in ("found", "mended"): t = discs(U, "O", st); F = B.grid(t, a0=B.A0["canonical"]); r.append([undone(t, F, h, t["wt"], reps=4) for h in READ] + [crowd(t, F, h, t["wt"]) for h in READ] + [len(t["wt"])])
        o.append(r); say(f"   planted {plant:+.2f}, survey {s}: as found {r[0][4]} discs, GSH1's reader {r[0][0]:+.4f}, second {r[0][1]:+.4f}; mended {r[1][4]}, {r[1][0]:+.4f}, {r[1][1]:+.4f}")
    save(f"sky_{plant}_{a}", dict(plant=plant, r=o))
def skies():
    good, L_ = True, []
    for p in (0.0, -.04):
        r = np.concatenate([json.load(open(f))["r"] for f in sorted(glob.glob(os.path.join(WORK, f"sky_{p}_*.json")))]); m, e = r.mean(0), r.std(0, ddof=1) / len(r) ** .5
        for i, h in enumerate(READ): ok = abs(m[1, i] - p) < .010; good &= ok; L_.append(f"   {'PASS' if ok else 'FAIL'} (b) planted {p:+.2f}, {len(r)} surveys, {'GSH1s reader' if h == 'gsh1' else 'second reader'}: as found {m[0, i]:+.4f} +- {e[0, i]:.4f}, mended {m[1, i]:+.4f} +- {e[1, i]:.4f} (by crowding {m[0, i + 2]:+.4f}, {m[1, i + 2]:+.4f}); discs {m[0, 4]:.0f}, {m[1, 4]:.0f}")
    return good, L_
def read(g, state, pic, full, snr=15):
    assert json.load(open(os.path.join(WORK, "check.json")))["ok"] and skies()[0], "a known answer failed: no reading"; o = reading(table(), g, state, pic, full == "full", float(snr)); e = o.get("full_error"); say(f"{g} {state} {pic} snr {snr}: n {o['n']} slope {o['slope']} chance {o['chance']} crowd {o['crowd']} full {e}"); save(f"read_{g}_{state}_{pic}_{float(snr):.0f}", o)
def word(b, e): a = abs(b) / e; return "HOLDS" if a <= 2 else "STRAINED" if a <= 3 else "BREAKS"
NAME = dict(canonical="law, canonical", alt="law, alt", light="halos of light, three times the light", light1="halos of light, as frozen", lightcold="halos of light, 5.41/6.41 of the mass", moster="Moster's halos")
def join():
    say("STW1 addendum A2, second program. Slope of log width seen less log width built on gas share, at one ordinary mass."); say(); say("(a) LWT1's second program's stored numbers"); [say(l.rstrip()) for l in open(os.path.join(WORK, "check.txt"))]; say("(b) made-up surveys with FASHI's losses"); [say(l) for l in skies()[1]]; say()
    A = {os.path.basename(f)[5:-5]: json.load(open(f)) for f in sorted(glob.glob(os.path.join(WORK, "read_*.json")))}; key = lambda g, s, p, n=15: f"{g}_{s}_{p}_{n}"
    say("Readings: slope +- chance (full error) [mass errors undone by crowding instead; mass errors left in]")
    for g in "OLE":
        for s, n in (("found", 15), ("mended", 15), ("mended", 25), ("stars", 15), ("weights", 15)):
            for p in NAME:
                o = A.get(key(g, s, p, n))
                if o is None: continue
                say(f"{g}, {dict(found='as found', mended='mended', stars='star masses alone', weights='weights and cut alone')[s]}, S/N {n}, {o['n']} discs (worth {o['neff']:.0f}), {NAME[p]}"); 
                for i, h in enumerate(READ): f = o.get("full_error"); say(f"     {'GSH1s reader ' if h == 'gsh1' else 'second reader'} {o['slope'][i]:+.4f} +- {o['chance'][i]:.4f}" + (f" ({f[i]:.4f}) {word(o['slope'][i], f[i])}, {abs(o['slope'][i]) / f[i]:.2f}" if f else "") + f"  [{o['crowd'][i]:+.4f}; {o['raw'][i]:+.4f}]")
    say(); say("Full error in parts, group O, mended (GSH1's reader, second reader)")
    for p in ("canonical", "light"): say(f"   {NAME[p]}: " + "; ".join(f"{k} {v[0]:+.3f} {v[1]:+.3f}" for k, v in A[key('O', 'mended', p)]["parts"].items()))
    say(); say("Which is nearer to zero: |law| less |halos of light| (above +0.010 halos nearer, below -0.010 the law nearer), and halos less law with its chance from the same redraws")
    for g in "OLE":
        for s in ("found", "mended"):
            for l in ("canonical", "alt"):
                for q in ("light", "light1"):
                    a, b = A.get(key(g, s, l)), A.get(key(g, s, q))
                    if a is None or b is None: continue
                    d = np.abs(a["slope"]) - np.abs(b["slope"]); e = (np.array(b["draws"]) - np.array(a["draws"])).std(0); c = np.subtract(b["slope"], a["slope"]); w = "HALOS NEARER" if (d > .01).all() else "LAW NEARER" if (d < -.01).all() else "LINE WIDTHS DO NOT CHOOSE"; say(f"   {g}, {s}, {l} against {NAME[q]}: {d[0]:+.4f}, {d[1]:+.4f}: {w}; halos less law {c[0]:+.4f} +- {e[0]:.4f}, {c[1]:+.4f} +- {e[1]:.4f}")
    say(); say("Mended, star masses from another band (r as above; z; W1; the shift for redshift worked out for r is used for all three): GSH1's reader, second reader")
    for g in "OLE":
        for p in ("canonical", "alt", "light"): v = A[key(g, "mended", p)]["bands"]; say(f"   {g}, {NAME[p]}: " + "; ".join(f"{b} {a[0]:+.3f} {a[1]:+.3f}" for b, a in zip(("r", "z", "W1"), v)))
    say(); say(END); open(os.path.join(HERE, "b_stw1_a2.out"), "w").write("\n".join(OUT) + "\n")
if __name__ == "__main__": globals()[sys.argv[1]](*sys.argv[2:])
