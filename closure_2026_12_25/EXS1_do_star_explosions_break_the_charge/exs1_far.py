"""EXS1, far out: the same broken charge (B = beta x star mass, four places) asked of two other witnesses. Companions of 6,893 discs (CGS1: slope of their speed on gas share) say how much is WANTED; bent light of 70,299 lone galaxies (CIG2: light over the law's light on stars weighed by motion) says how much is ALLOWED.
python3 -W ignore -B exs1_far.py part NAME | forecast | run      part (canonical, alt: companions; light): what beta does, no measured speed or light; forecast: prints the parts; run: beside the published readings
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, json, math, subprocess; sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); D24 = os.path.join(HERE, "..", "..", "closure_2026_12_24"); sys.path.insert(0, HERE); import exs1_size as E, numpy as np; OUT = []; G, L10, A0, PLACES = E.G, E.L10, E.A0, E.PLACES
STORE = os.path.join(E.EXT, "exs1_far_%s.json"); BB = np.r_[0, np.geomspace(.01, 60, 57)]; HALF = 2.24      # half-light sphere of a disc in disc lengths (1.68 x 1.33)
def P(s=""): print(s, flush=True); OUT.append(s)
def share(t, r, Rd, Rp):
    """share of the broken charge inside r; r, Rd, Rp may be arrays"""
    return np.interp(r / Rd, E._x, E._near) if t == "NEAR" else E.ball(r / (Rp if t == "PUSH" else float(t[1:]) * Rd))
def lengths():
    D = E.O.get(); m = E.Z.mx(D)[0]; return np.polyfit(m - 10.3, L10(D["Rd"]), 1)          # disc length against ordinary mass, 354 discs
def companions(ft):
    """slope of the companions' log speed on gas share that each beta makes, as CGS1's program would read it, with the error of the reading"""
    sys.path.insert(0, os.path.join(D24, "CGS1_companions_by_gas_share")); import cgs1_models as M, cgs1_lib as Q; PL = json.load(open(os.path.join(D24, "CGS1_companions_by_gas_share", "cgs1_plant.json"))); cf = lengths(); old = M.v2
    def v2(model, ms, mg, ft="canonical", place=None, beta=0., **k):
        if model != "broken": return old(model, ms, mg, ft=ft, **k)
        s = 10 ** ms; b = s + 10 ** mg; Rd = 10 ** np.polyval(cf, L10(b) - 10.3); a0 = A0[ft]; g = G * (b[:, None] + beta * s[:, None] * share(place, Q.RR[None], Rd[:, None], E.reach(b, a0)[:, None])) / Q.RR ** 2; return Q.RR * (g / 2 + np.sqrt(g * g / 4 + a0 * g))
    M.v2 = v2; H, C, _ = Q.sample(); H["dens"] = M.dens(H); K = Q.kernel(); K2, K3 = Q.kernel(2.6), Q.kernel(2.2, 600.); x, mb = H["x"][C["i"]], H["mb"][C["i"]]; R = {}
    for t in PLACES:
            o = []
            for b in (0, .1, .3, .6, 1, 2, 4, 8, 16, 60):
                f = lambda K_=K, **k: M.lsq(M.logsig(H, C, "broken", K_, ft=ft, place=t, beta=b, **k), x, mb); y = f(); e = math.sqrt(sum((f(**q) - y) ** 2 for q in (dict(e=.16), dict(s=.1), dict(sm=.03), dict(g=.06), dict(glean=.025))) + (f(K2) - y) ** 2 + (f(K3) - y) ** 2 + (PL["shift"] / 2) ** 2 + PL["left"] ** 2); o.append((b, y, PL["share"] * y + PL["shift"], e))
            R[f"{ft}|{t}"] = o
    return R
def bent(Mb, Ms, beta, t, a0, R, Rd):
    """excess surface density at R (kpc) of the law's pull round Mb + broken charge, the pull cut at 1000 kpc"""
    r = np.geomspace(1, 1000, 500); g = G * (Mb + beta * Ms * share(t, r, Rd, E.reach(np.array([Mb]), a0)[0])) / r ** 2; m = r * r * (g / 2 + np.sqrt(g * g / 4 + a0 * g)) / G; dm = np.diff(m); rm = np.sqrt(r[1:] * r[:-1]); u = np.sqrt(np.maximum(1 - (R[:, None] / rm) ** 2, 0)); cyl = m[0] + (dm * (1 - u)).sum(1); h = .02
    f = lambda x: m[0] + (dm * (1 - np.sqrt(np.maximum(1 - (x[:, None] / rm) ** 2, 0)))).sum(1); return cyl / (math.pi * R ** 2) - (f(R * (1 + h)) - f(R * (1 - h))) / (4 * math.pi * R ** 2 * h)
def light():
    """factor by which each beta raises the law's light, for the middle lens of each colour, rings weighted as CIG2 does. Its stars were weighed inside the half-light sphere, so broken charge in there was counted as stars and is taken off"""
    sys.path.insert(0, os.path.join(D24, "CIG2_light_on_weighed_stars")); import cig2_run as C; D = C.manga(); Rr = C.W.RM[:2 * C.NR]; R = {}
    for ft in A0:
        a, a0 = C.FEET[ft], A0[ft]
        for c in C.COLS:
            s = C.LENS[c]; B = C.line(D, C.weigh(D, a), s.red)[0][0]; mw = np.concatenate([C.cols("both", s.old[n], s.new[n], s.wis[n]) @ B for n in C.SKIES]); new = np.concatenate([s.new[n] for n in C.SKIES]); gs = 10 ** new * C.gas(new, s.red); Mw, Mg = 10 ** np.median(mw), np.median(gs); T = C.stack(s, B, a, once=True)[0]; v = np.concatenate([s.v[n] for n in C.SKIES]); w = (T * T / v).reshape(len(C.SKIES), -1).sum(0); w = w / w.sum(); rh = float(np.median(D["r4"][D["red"] == s.red])); Rd = rh / HALF; base = None
            for t in PLACES:
                o = []
                for b in BB:
                    Ms = Mw / (1 + 2 * b * float(share(t, np.array([rh]), Rd, E.reach(np.array([Mw + Mg]), a0)[0])[0])); y = bent(Ms + Mg, Ms, b, t, a0, Rr, Rd).reshape(-1, 2).mean(1); base = y if base is None else base; o.append(float(L10((w * y / base).sum())))
                R[f"{ft}|{c}|{t}"] = o
            R[f"{ft}|{c}|lens"] = dict(stars=float(np.log10(Mw)), gas=float(np.log10(Mg)), half=rh, weights=w.tolist())
    return R
def stored(): return dict(companions={**json.load(open(STORE % "canonical")), **json.load(open(STORE % "alt"))}, light=json.load(open(STORE % "light")))
def part(n): json.dump(light() if n == "light" else companions(n), open(STORE % n, "w"))
u = lambda b: np.log1p(np.asarray(b, float) * 3)
def forecast():
    J = stored(); P("What broken charge does far out; no measured speed or light. beta = broken charge over star mass")
    for ft in A0:
        P(f"\n{ft}: slope of the companions' log speed on gas share, true -> as CGS1 would read it; and log10 of the factor on the light of blue / red lone galaxies")
        for t in PLACES:
            c = J["companions"][f"{ft}|{t}"]; P(f"   {t}: " + "; ".join(f"beta {b:g}: {y:+.3f} -> {q:+.3f} +- {e:.3f}, light " + " / ".join(f"{np.interp(u(b), u(BB), J['light'][f'{ft}|{k}|{t}']):+.3f}" for k in ("blue", "red")) for b, y, q, e in c))
        for k in ("blue", "red"): v = J["light"][f"{ft}|{k}|lens"]; P(f"   middle {k} lens: stars {v['stars']:.2f}, gas {v['gas']:.2f}, half-light sphere {v['half']:.1f} kpc")
    P(E_); open(os.path.join(HERE, "exs1_far_forecast.out"), "w").write("\n".join(OUT) + "\n")
E_ = "EXS1; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"
GRID = np.r_[0, np.geomspace(.01, 60, 400)]
def wanted(J, ft, t, seen, es):
    """companions: places of GRID within 2 errors of the slope seen"""
    c = np.array(J["companions"][f"{ft}|{t}"]); q, e = (np.interp(u(GRID), u(c[:, 0]), c[:, k]) for k in (2, 3)); return abs(seen - q) <= 2 * np.hypot(es, e)
def allowed(J, ft, t, la, sl):
    """light: places of GRID with a misfit at most 4 above the best"""
    x = sum(((la[k] - np.interp(u(GRID), u(BB), J["light"][f"{ft}|{k}|{t}"])) / sl[k]) ** 2 for k in la); return x <= x.min() + 4
def discs(v): return (GRID >= v["least"] * .999) & (GRID <= v["most"] * 1.001)
say = lambda m: "none" if not m.any() else f"{GRID[m][0]:.2g} to {GRID[m][-1]:.2g}"
def run(name="exs1_far", edges="exs1.json"):
    q_ = lambda *a: subprocess.run(["git", *a], cwd=HERE, capture_output=True, text=True); st = q_("status", "--porcelain", "--", "FROZEN_CRITERIA.md", "exs1_far.py", "exs1_size.py")
    if st.returncode or st.stdout.strip() or not q_("log", "-1", "--format=%h", "--", "FROZEN_CRITERIA.md").stdout.strip(): sys.exit("rules or program not committed: nothing is read")
    J, Lk, X = stored(), json.load(open(os.path.join(D24, "CIG2_light_on_weighed_stars", "cig2_final.json"))), json.load(open(os.path.join(HERE, edges))); O = {}; P("One number for three witnesses. beta wanted by companions: within 2 errors of the slope seen (CGS1). beta allowed by light: misfit at most 4 above its best (CIG2, blue and red). beta allowed by the discs: 95 per cent, beside a free loss by gas share (exs1.out)")
    for ft in A0:
        v = Lk[ft]; lt = lambda q: (dict(blue=q["blue"][0], red=q["red"][0]), dict(blue=q["blue"][1], red=q["red"][1])); L0 = ({k: v[k]["la"] for k in ("blue", "red")}, {k: v[k]["s"] for k in ("blue", "red")}); O[ft] = dict(places={}, turn=[]); P(f"\n== {ft}: light over law {L0[0]['blue']:+.3f} +- {L0[1]['blue']:.3f}, {L0[0]['red']:+.3f} +- {L0[1]['red']:.3f}")
        for t in PLACES:
            w, a, d = wanted(J, ft, t, *SEEN), allowed(J, ft, t, *L0), discs(X[ft]["ALL"]["each"][t]); ok = w & a & d; O[ft]["places"][t] = dict(wanted=say(w), light=say(a), discs=say(d), all=say(ok)); P(f"   {t:4s}: companions want {say(w):12s} | light allows {say(a):12s} | discs allow {say(d):12s} | all three: {say(ok)}")
            rows = {f"companions, second program": wanted(J, ft, t, *SEEN2) & a & d, **{f"light, {n}": w & allowed(J, ft, t, *lt(q)) & d for n, q in v["rows"].items()}, **{f"discs, {n}": w & a & discs(q["each"][t]) for n, q in X[ft].items() if n != "ALL"}}; O[ft]["turn"] += [f"{t}: {n} ({say(m)})" for n, m in rows.items() if m.any() != ok.any()]; O[ft]["places"][t]["two"] = {k: say(m) for k, m in dict(companions_light=w & a, companions_discs=w & d, light_discs=a & d).items()}
        got = [t for t in PLACES if O[ft]["places"][t]["all"] != "none"]; O[ft]["word"] = "ONE NUMBER SERVES ALL THREE (" + ", ".join(got) + ")" if got else "NO NUMBER SERVES ALL THREE"; P(f"   WORD, ONE NUMBER, {ft}: {O[ft]['word']}" + (f", FRAGILE ({'; '.join(O[ft]['turn'])})" if O[ft]["turn"] else ", no row changes it"))
        e = X[ft]["ALL"]["word"]; O[ft]["lane"] = "DO NOT" if e == "DO NOT" or not got else "DO IT" if e == "DO IT" and got else "CANNOT TELL"; P(f"   EDGES {e}. LANE, {ft}: EXPLODING STARS {O[ft]['lane']}")
    json.dump(O, open(os.path.join(HERE, name + ".json"), "w"), indent=1); P(E_); open(os.path.join(HERE, name + ".out"), "w").write("\n".join(OUT) + "\n")
SEEN, SEEN2 = (-.0586, .0166), (-.051, .018)          # CGS1's first and blind program
if __name__ == "__main__": part(sys.argv[2]) if sys.argv[1] == "part" else dict(forecast=forecast, run=run)[sys.argv[1]]()
