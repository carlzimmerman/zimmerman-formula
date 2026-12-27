"""SMD3, second program (blind twin): do gas-rich discs turn slower at their edge, in the 54 heavy WALLABY pilot discs? Written from FROZEN_CRITERIA.md, the images and the public tables, without the first program or its reading.
  smd3b.py dist         own distances of the 57 (SMD2's rule), smd3b_distances.csv; no first table is opened
  smd3b.py discs        masses, sizes, last ring, own pull and the full equation's small step, smd3b_discs.csv; no speed is read
  smd3b.py compare      own light, distances and discs beside the first program's tables (no speed is read)
  smd3b.py count        discs in N, K and A, and in each counted way (no speed is read)
  smd3b.py fake N|K|A canonical|alt      made-up speeds: law true, lag put in, gas shares shuffled (no real speed is read)
  smd3b.py read N|K|A canonical|alt      the one reading and its counted ways, in stretches of about a minute; "left" in the last line says how many are to come
  smd3b.py after canonical|alt           after the fact, labelled so, not counted
  smd3b.py report       all stored readings
The line, the made-up skies and the words are smd1b.py's (imported, not edited); the distance rule and the older discs on mended distances are smd2b.py's (imported, not edited).
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import csv, json, os, sys, time
for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[k] = "1"
sys.dont_write_bytecode = True
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); LANE = os.path.dirname(HERE); REPO = os.path.dirname(os.path.dirname(LANE)); OUT = os.path.dirname(REPO)
for p in (("closure_2026_12_26", "SMD2_wallaby_distances_mended", "second_program"), ("closure_2026_12_26", "SMD1_the_lag_in_small_discs", "second_program")): sys.path.insert(0, os.path.join(REPO, *p))
import smd2b as S2, smd1b as S1
C, F0, H_LG = 299792.458, 1420405751.768, 68.4
SAID = {"WALLABY J123407+023905": (14.1, "Cepheids, Saha and others 2001, given in the rules"), "WALLABY J124508-002747": (14.68, "SNIa, Shappee and others 2016, given in the rules")}      # NGC 4527, NGC 4666
LIGHT = json.load(open(os.path.join(REPO, "closure_2026_12_22", "APF1_apertif_fresh_outer_speeds", "apf1_light.json")))
rows = lambda *p: list(csv.DictReader(open(os.path.join(*p))))
num = lambda s: np.array([float(x) for x in s.strip("[] ").split(",") if x.strip()])
f_ = lambda x: float(x) if x not in ("", None) else np.nan
def sources(): return {x["name"]: x for x in rows(OUT, "_external_data", "wallaby_dr2", "wallaby_dr2_source_catalogue.csv")}      # the last row counts
def models(): return {x["name"]: x for x in rows(OUT, "_external_data", "wallaby_dr2", "wallaby_dr2_kinematic_catalogue.csv")}
def lines(path, O):
    with open(path, "w") as f: w = csv.DictWriter(f, O[0].keys()); w.writeheader(); w.writerows([{k: ("%.6g" % x if isinstance(x, (float, np.floating)) else x) for k, x in o.items()} for o in O])

# ---------- distances: a measured one good to 0.30 mag within 1 arcmin (or named in the rules), else speed in the Local Group's frame over 68.4
def dist():
    src, c4, O = sources(), S2.cf4(), []; good = np.where(c4["eDM"] <= .30)[0]
    for t in rows(LANE, "smd3_targets.csv"):
        n = t["name"]; s = src[n]; ra, dec = float(s["ra"]), float(s["dec"]); v = C * (F0 / float(s["freq"]) - 1); l, b = S2.galactic(ra, dec); vl = float(S2.v_lg(v, l, b)); sep = S2.apart(ra, dec, c4["ra"][good], c4["dec"][good]); k = int(np.argmin(sep)); g = good[k]; near = sep[k] * 60 < 1.
        dm, how, e = (float(10 ** ((c4["DM"][g] - 25) / 5)), str(c4["how"][g]) + ", Cosmicflows-4", float(c4["eDM"][g])) if near else (np.nan, "", np.nan)
        if n in SAID and not near: dm, how = SAID[n]
        vm, held = S2.v_mould(np.array([v]), np.array([ra]), np.array([dec])); Dv, ev = vl / H_LG, .28 if vl < 2000 else .14; seen = dm == dm
        O.append(dict(name=n, ra=ra, dec=dec, v_sun=v, v_listed=float(s["dist_h"]) * 70, v_lg=vl, D_speed=Dv, eD_speed=ev, D_measured=dm, how=how, e_mag=e, D=dm if seen else Dv, eD=.05 if seen else ev, D_mould=float(vm[0]) / S2.H_MOULD, in_cluster_cone=int(held[0]), nearest_cf4_arcmin=float(sep[k] * 60), D_vsys70=float(t["D_vsys70"])))
    lines(os.path.join(HERE, "smd3b_distances.csv"), O); a = lambda k: np.array([o[k] for o in O])
    print("%d discs; speed from the line's frequency less listed distance x 70: extremes %+.2f %+.2f km/s" % (len(O), (a("v_sun") - a("v_listed")).min(), (a("v_sun") - a("v_listed")).max())); q = np.log10(a("D") / a("D_vsys70")); print("own distance over speed from the Sun over 70, dex: median %+.3f, extremes %+.3f %+.3f; below 2,000 km/s in the Local Group's frame: %d" % (np.median(q), q.min(), q.max(), (a("v_lg") < 2000).sum()))
    for o in O:
        if o["how"]: print("  measured: %-24s %.2f Mpc (%s), by speed %.2f, match %.2f arcmin" % (o["name"], o["D"], o["how"], o["D_speed"], o["nearest_cf4_arcmin"]))
    print("  next nearest in Cosmicflows-4, 1 to 4 arcmin:", [(o["name"], round(o["nearest_cf4_arcmin"], 2)) for o in O if 1 <= o["nearest_cf4_arcmin"] < 4], "| in a cluster's cone:", [o["name"] for o in O if o["in_cluster_cone"]])

# ---------- the discs
def star_mass(fr, gr, D, c1=None): return np.log10(.5 * fr * D * D) + LIGHT["fr"]["c0"] + (LIGHT["fr"]["c1"] if c1 is None else c1) * (gr - .6)
class Step:
    """the full field equation's small step at the last ring: log speed of the solved disc less log speed of the simple form used ring by ring. DGT1's solver (tested there), its quasi-linear form, as in SMD1's table; exact=True solves the equation of record itself"""
    def __init__(self):
        sys.path.insert(0, os.path.join(REPO, "closure_2026_12_24", "DGT1_disc_geometry_under_the_full_equation")); import dgt1; self.DG = dgt1; self.F = dgt1.Field(out=50., dr=.03, dz=.006, qr=1.1, qz=1.12, nr=50, nz=5)
    def __call__(self, ms, mg, Rd, r, foot, exact=False):
        DG, F = self.DG, self.F; u = S1.G / S1.A0[foot]; sg, _ = S1.hi_profile(10 ** mg / 1.33)
        ss = DG.cell_mean(F, lambda t: 10 ** ms / (2 * np.pi * Rd ** 2) * np.exp(-t * r / Rd)) * u; gg = DG.cell_mean(F, lambda t: 1.33 * sg(t * r)) * u
        thin = np.maximum(F.newton(DG.layer(F, ss + gg, .05 / r))[4][:, 0], 1e-12); simple = .5 * thin + np.sqrt(.25 * thin ** 2 + thin)
        rho = DG.layer(F, ss, Rd / 8 / r) + DG.layer(F, gg, .2 / r); full = (F.aqual if exact else F.qumond)(rho)[4][:, 0]
        return float(np.interp(1., F.r, .5 * np.log10(np.maximum(full, 1e-12) / simple)))

def discs():
    L = {x["name"]: x for x in rows(HERE, "smd3b_light.csv")}; P = {x["name"]: x for x in rows(HERE, "smd3b_distances.csv")}; src, cat, st, O = sources(), models(), Step(), []
    for x in rows(LANE, "smd3_targets.csv"):
        n = x["name"]; g = L[n]
        if g["out"]: continue
        D = float(P[n]["D"]); kpc = D * 1e3 / 206264.806; s, k = src[n], cat[n]; lm = f_(s["log_m_hi_corr"]); lm = lm if lm == lm else float(s["log_m_hi"]); mg = lm + 2 * np.log10(D / float(s["dist_h"])) + np.log10(1.33); ms = float(star_mass(float(g["fr"]), float(g["gr"]), D)); Rd = LIGHT["size"]["k"] * float(g["a50"]) * kpc; r = num(k["Rad"])[-1] * kpc
        gs, short = S1.wallaby_gas(k, D, 10 ** mg, r); v2s = float(S1.freeman(10 ** ms, Rd, r)); m = np.log10(10 ** ms + 10 ** mg)
        O.append(dict(name=n, log_m=float(m), log_ms=ms, e_ms=.15, log_mg=float(mg), log_gas_over_stars=float(mg - ms), gr=float(g["gr"]), D=D, eD=float(P[n]["eD"]), inc=float(k["Inc_model"]), ei=max(float(k["e_Inc_model"]), 4.), Rd=float(Rd), r_last=float(r), rings=len(num(k["Rad"])), beam=30 * kpc, v2_stars=v2s, v2_gas=float(gs), gas_in_profile_less_listed=float(short), image_ba=float(g["ba"]), shape_canonical=st(ms, mg, Rd, r, "canonical"), shape_alt=st(ms, mg, Rd, r, "alt")))
    lines(os.path.join(HERE, "smd3b_discs.csv"), O); a = lambda k: np.array([o[k] for o in O])
    print("%d discs; log mass %.2f to %.2f; gas over stars %.2f to %.2f, more gas than stars in %d; last ring over disc length %.1f to %.1f; step canonical %+.4f to %+.4f" % (len(O), a("log_m").min(), a("log_m").max(), a("log_gas_over_stars").min(), a("log_gas_over_stars").max(), (a("log_gas_over_stars") > 0).sum(), (a("r_last") / a("Rd")).min(), (a("r_last") / a("Rd")).max(), a("shape_canonical").min(), a("shape_canonical").max()))
    x, m = a("log_gas_over_stars"), a("log_m"); c = np.polyfit(m, x, 1); print("gas share falls by %.2f per dex of mass; spread at like mass %.2f dex" % (-c[0], np.std(x - np.polyval(c, m)) * np.sqrt(len(m) / (len(m) - 2))))
    print("the step from the equation of record itself less the quasi-linear one, 6 discs (canonical, alt):", ", ".join("%+.4f %+.4f" % tuple(st(O[i]["log_ms"], O[i]["log_mg"], O[i]["Rd"], O[i]["r_last"], f, True) - O[i]["shape_" + f] for f in S1.A0) for i in range(0, len(O), 10)))
    t = [x for x in rows(REPO, "closure_2026_12_26", "SMD1_the_lag_in_small_discs", "smd1_discs.csv") if x["set"] == "W"][::7]; q = [st(float(x["log_ms"]), float(x["log_mg"]), float(x["Rd"]), float(x["r_last"]), f) - float(x["shape_" + f]) for x in t for f in S1.A0]; print("my step less the one in SMD1's table, %d of its WALLABY discs: extremes %+.4f %+.4f" % (len(t), min(q), max(q)))

# ---------- beside the first program's tables (opened only after my own light, distances and discs were on disk; no speed in any of them)
def compare():
    M = {x["name"]: x for x in rows(HERE, "smd3b_light.csv")}; T = {x["name"]: x for x in rows(LANE, "smd3_light.csv")}; k = [n for n in M if not M[n]["out"] and n in T]; idx = {t["name"]: i for i, t in enumerate(rows(LANE, "smd3_targets.csv"))}
    a = lambda X, c: np.array([f_(X[n][c]) for n in k]); rs = lambda q: 1.4826 * np.median(abs(q - np.median(q))); sound = np.array([M[n]["sound_r"] == "1" for n in k]); far = lambda q, h: ", ".join("%d %s %+.3f" % (idx[k[i]], k[i][8:], q[i]) for i in np.argsort(-abs(q - np.median(q)))[:h])
    print("LIGHT: %d discs in both; left out by me %d, by the table %d; r called unsound by one only: %s" % (len(k), sum(1 for x in M.values() if x["out"]), sum(1 for x in T.values() if x["out"]), [n[8:] for n in k if (M[n]["sound_r"] == "1") != (T[n]["has_r"] == "1")] or "none"))
    lf, dg, la, db = np.log10(a(M, "fr") / a(T, "fr")), a(M, "gr") - a(T, "gr"), np.log10(a(M, "a50") / a(T, "a50")), a(M, "ba") - a(T, "ba"); lm = lf + LIGHT["fr"]["c1"] * dg; dp = (a(M, "pa") - a(T, "pa") + 90) % 180 - 90
    for tag, q, u in (("light in r", lf, "dex"), ("g - r", dg, "mag"), ("star mass", lm, "dex"), ("half-light axis", la, "dex"), ("axis ratio", db, "")):
        print("  %-16s mine less the table's: middle %+.4f, robust scatter %.4f, plain scatter %.4f %s; r sound %+.4f, not sound %+.4f; worst: %s" % (tag, np.median(q), rs(q), np.std(q), u, np.median(q[sound]), np.median(q[~sound]), far(q, 6)))
    print("  direction of the long axis (axis ratio below 0.8): middle %+.1f, worst %s degrees" % (np.median(dp[a(M, "ba") < .8]), far(np.where(a(M, "ba") < .8, dp, 0), 3))); print("  dust E(B-V): extremes %+.4f %+.4f" % ((a(M, "ebv") - a(T, "ebv")).min(), (a(M, "ebv") - a(T, "ebv")).max()))
    P = {x["name"]: x for x in rows(HERE, "smd3b_distances.csv")}; Q = {x["name"]: x for x in rows(LANE, "smd3_distances.csv")}; n2 = [n for n in P if n in Q]; print("DISTANCES: %d in both" % len(n2))
    for m, t in (("v_sun", "v_sun"), ("D_speed", "D_lg"), ("D_measured", "D_measured"), ("D_mould", "D_infall"), ("D", "D_used"), ("eD", "eD_used")):
        q = np.log10(np.array([f_(P[n][m]) for n in n2]) / np.array([f_(Q[n][t]) for n in n2])); ok = np.isfinite(q); w = [(n2[i][8:], P[n2[i]][m], Q[n2[i]][t]) for i in np.where(ok & (abs(q) > .003))[0]]; print("  %-10s mine over the table's, dex: middle %+.5f, extremes %+.5f %+.5f (%d discs); apart by more than 0.003: %d %s" % (m, np.median(q[ok]), q[ok].min(), q[ok].max(), ok.sum(), len(w), w[:6]))
    print("  one has a measured distance, the other not:", [n[8:] for n in n2 if (P[n]["how"] != "") != (f_(Q[n]["D_measured"]) == f_(Q[n]["D_measured"]))] or "none")
    A = {x["name"]: x for x in rows(HERE, "smd3b_discs.csv")}; B = {x["name"]: x for x in rows(LANE, "smd3_discs.csv")}; n3 = [n for n in A if n in B]; print("DISCS: mine %d, the table's %d, in both %d" % (len(A), len(B), len(n3)))
    for c in ("log_m", "log_ms", "log_mg", "log_gas_over_stars", "Rd", "r_last", "inc", "ei", "v2_stars", "v2_gas", "shape_canonical", "shape_alt"):
        x, y = np.array([f_(A[n][c]) for n in n3]), np.array([f_(B[n][c]) for n in n3]); q = np.log10(x / y) if c in ("Rd", "r_last", "v2_stars", "v2_gas") else x - y; i = np.argmax(abs(q)); print("  %-20s mine less the table's%s: middle %+.4f, robust scatter %.4f, extremes %+.4f %+.4f (largest: %s)" % (c, " (dex)" if c in ("Rd", "r_last", "v2_stars", "v2_gas") else "", np.median(q), rs(q), q.min(), q.max(), n3[i][8:]))
    x, y = (np.array([f_(X[n]["log_gas_over_stars"]) for n in n3]) for X in (A, B)); m = np.array([f_(A[n]["log_m"]) for n in n3]); d = x - y; print("  star mass difference against gas share: slope %+.3f per dex; against mass %+.3f" % (np.polyfit(y, -d, 1)[0], np.polyfit(m, -d, 1)[0]))

# ---------- the three tables
KEYS = ("name", "grp", "old", "new", "log_ms", "log_mg", "e_ms", "D", "eD", "inc", "ei", "Rd", "r_last", "beam", "st", "gs", "shape_canonical", "shape_alt", "image_ba", "gr", "q")
WAYD = ("distances by the infall model", "distances by the 2M++ streams", "speed alone, no measured distance"); WAYC = {"stars by a steeper colour line, 1.10": 1.10, "stars by a flatter colour line, 0.40": .40}
def moved(o, D, e, D0):
    f = D / D0; n = dict(o, D=D, eD=e)
    for k in ("log_ms", "log_mg"): n[k] = o[k] + 2 * np.log10(f)
    for k in ("Rd", "r_last", "beam", "st", "gs"): n[k] = o[k] * f
    return n
def passes(x): return np.log10(10 ** x["log_ms"] + 10 ** x["log_mg"]) >= 8 and 30 <= x["inc"] <= 85 and x["r_last"] >= 2 * x["Rd"]
def pilot(way=None, theirs=False):
    """the 54, in the same group as SMD1's WALLABY discs (one telescope, one list, one way of weighing). theirs=True: the first program's light and sizes (extra, not counted)"""
    P = {x["name"]: x for x in rows(HERE, "smd3b_distances.csv")}; T = {x["name"]: x for x in rows(LANE, "smd3_distances.csv")} if way == WAYD[1] else {}; cat = models() if theirs else None; O = []
    for x in rows(LANE, "smd3_discs.csv") if theirs else rows(HERE, "smd3b_discs.csv"):
        o = {k: float(x[k]) for k in ("log_ms", "log_mg", "e_ms", "D", "eD", "inc", "ei", "Rd", "r_last", "beam", "shape_canonical", "shape_alt", "image_ba", "gr")}; n = x["name"]; o.update(name=n, grp=0, old=False, new=True, q=np.nan)
        if theirs: o["st"], o["gs"] = float(S1.freeman(10 ** o["log_ms"], o["Rd"], o["r_last"])), float(S1.wallaby_gas(cat[n], o["D"], 10 ** o["log_mg"], o["r_last"])[0])
        else: o["st"], o["gs"] = float(x["v2_stars"]), float(x["v2_gas"])
        p = P[n]; D, e = o["D"], o["eD"]
        if way == WAYD[0] and not p["how"]: D = float(p["D_mould"])
        if way == WAYD[1] and not p["how"]: D = float(T[n]["D_map150"])
        if way == WAYD[2]: D, e = float(p["D_speed"]), float(p["eD_speed"])
        O.append(moved(o, D, e, o["D"]))
    return O
def older(which, way=None):
    """SMD2's 93 (K), and with them the ring store (A), each WALLABY disc at its mended distance, as in smd2b.py but without an upper mass"""
    P = {x["name"]: x for x in rows(REPO, "closure_2026_12_26", "SMD2_wallaby_distances_mended", "second_program", "smd2b_distances.csv")}; T = {x["name"]: x for x in rows(REPO, "closure_2026_12_26", "SMD2_wallaby_distances_mended", "smd2_distances.csv")} if way == WAYD[1] else {}; col = {x["name"]: f_(x["gr"]) for x in rows(REPO, "closure_2026_12_26", "SMD1_the_lag_in_small_discs", "smd1_light.csv")}; O = []
    for o in S2.smd1_discs("J" if which == "A" else "Q2"):
        n = o["name"]; o = dict(o, new=False, gr=col.get(n, np.nan) if o["grp"] == 0 else np.nan)
        if n in P:
            p = P[n]; seen = p["how"] != ""; D, e = float(p["D"]), float(p["eD"])
            if way == WAYD[0] and not seen: D = float(p["D_mould"])
            if way == WAYD[1] and not seen: D = float(T[n]["D_map150"])
            if way == WAYD[2]: D, e = float(p["D_speed"]), float(p["eD_speed"])
            o = moved(o, D, e, float(p["D_old"]))
        O.append(o)
    return O
def table(which, way=None, theirs=False):
    O = [o for o in pilot(way if way in WAYD else None, theirs) + (older(which, way if way in WAYD else None) if which != "N" else []) if passes(o)]; d = {k: np.array([o.get(k, np.nan) for o in O]) for k in KEYS}
    if way in WAYC: s = np.where((d["grp"] == 0) & np.isfinite(d["gr"]), (WAYC[way] - LIGHT["fr"]["c1"]) * (d["gr"] - .6), 0.); d["log_ms"] = d["log_ms"] + s; d["st"] = d["st"] * 10 ** s      # only discs weighed by this line, turned about g - r = 0.6
    d["m"] = np.log10(10 ** d["log_ms"] + 10 ** d["log_mg"]); return d
def speeds(d):
    """last ring's speed: the pilot discs from WALLABY's own table, the others as smd1b.py takes them"""
    cat = models(); V, e = np.zeros(len(d["m"])), np.zeros(len(d["m"])); w = d["new"].astype(bool)
    for i in np.where(w)[0]: k = cat[d["name"][i]]; V[i] = num(k["Vrot_model"])[-1]; e[i] = max(np.hypot(num(k["e_Vrot_model"])[-1], num(k["e_Vrot_model_inc"])[-1]), .05 * V[i], 3.3)
    if (~w).any(): V[~w], e[~w] = S1.speeds({k: v[~w] for k, v in d.items()})
    return V, e
GROUPS = ["WALLABY (new discs and SMD1's)", "S", "LKT", "A", "SPARC", "old Apertif", "old WALLABY"]
def ways(which, d):
    """the counted ways of the rules: name, table, discs kept, settings of the line"""
    n = np.ones(len(d["m"]), bool); q = d["image_ba"].astype(float); it = np.degrees(np.arccos(np.sqrt(np.where(np.isfinite(q), np.clip((q ** 2 - .04) / .96, 0, 1), .5))))
    if which != "N":
        for g in np.unique(d["grp"]): yield "without " + GROUPS[g], None, d["grp"] != g, {}
        yield "one level for all", None, n, dict(one=True)
    yield "tilt from 40", None, d["inc"] >= 40, {}
    yield "last ring from 3 disc lengths", None, d["r_last"] >= 3 * d["Rd"], {}
    yield "last ring from 3 beams", None, d["r_last"] >= 3 * d["beam"], {}
    yield "image and gas tilt within 15", None, ~np.isfinite(q) | (abs(it - d["inc"]) <= 15), {}
    yield "every disc the same", None, n, dict(equal=True)
    yield "simple form", None, n, dict(simple=True)
    yield "stars 0.15 lighter", None, n, dict(stars=-.15)
    yield "stars 0.15 heavier", None, n, dict(stars=.15)
    for w in tuple(WAYC) + WAYD: yield w, w, None, {}

def count():
    for w in ("N", "K", "A"):
        d = table(w); print("%s: %d discs %s; new %d; log mass %.2f to %.2f" % (w, len(d["m"]), {GROUPS[g]: int((d["grp"] == g).sum()) for g in np.unique(d["grp"])}, int(d["new"].sum()), d["m"].min(), d["m"].max()))
        for k, t, keep, kw in ways(w, d): print("    %-36s %d" % (k, len(table(w, t)["m"]) if t else int(keep.sum())))
    a, b = older("K"), S2.mended("Q2"); a = [o for o in a if passes(o)]; print("SMD2's 93 as smd2b.py has them: same names %s, largest difference in log star mass %.1e, in pull %.1e" % ([o["name"] for o in a] == list(b["name"]), max(abs(np.array([o["log_ms"] for o in a]) - b["log_ms"])), max(abs(np.log10(np.array([o["st"] + o["gs"] for o in a]) / (b["st"] + b["gs"]))))))

def fake(which, foot, S=300):
    """made-up speeds only"""
    d = table(which); n = len(d["m"]); L = S1.law(d["st"] + d["gs"], d["r_last"], S1.A0[foot]) + d["shape_" + foot]; eV = np.maximum(3.3, .05 * 10 ** L); R = S1.Reading(d, None, eV, foot, seed=S1.seed("smd3b", which, foot, "fake")); b = R.fit((10 ** L)[None], R.ms[None], R.mg[None])[0][0]; print("%s %-9s %d discs; law's speeds, no errors: %+.4f" % (which, foot, n, b), flush=True); e = {}
    x = R.mg - R.ms; b = R.fit((10 ** (L + S1.LAG * (x - x.mean())))[None], R.ms[None], R.mg[None])[0][0]; print("%s %-9s lag of -0.045 put in, no errors: %+.4f" % (which, foot, b), flush=True)
    for sl in (0., S1.LAG): e[sl] = R.fit(*R.sky(S, sl, .05))[0]; print("%s %-9s %d made-up skies, true slope %+.3f: read %+.4f +- %.4f" % (which, foot, S, sl, e[sl].mean(), e[sl].std()), flush=True)
    E = {k: (e[k].mean(), S1.WIDER * e[k].std()) for k in e}; W = ("LAG SHOWS", "LAG ABSENT", "CANNOT TELL", "STEEPER THAN THE LAG", "NEITHER")
    for k in e: z = [S2.word(dict(from_law=a, from_lag=g, word=S1.word(a, g))) for a, g in (((q - E[0.][0]) / E[0.][1], (q - E[S1.LAG][0]) / E[S1.LAG][1]) for q in e[k])]; print("%s %-9s words if the %s is true: %s" % (which, foot, "law" if k == 0 else "lag", {q: round(z.count(q) / len(z), 2) for q in W if q in z}), flush=True)
    V, ms, mg, D = R.sky(S, S1.LAG, .05); L = S1.law(R.st * 10 ** (ms - R.ms) + R.gs * 10 ** (mg - R.mg), d["r_last"], R.a0) + R.sh + .5 * D; x = mg - ms; xs = x.copy(); M = np.log10(10 ** ms + 10 ** mg) + 2 * D
    for g in np.unique(d["grp"]):
        k = np.where(d["grp"] == g)[0]
        for j in range(S): xs[j, k] = x[j, R.rng.permutation(k)]
    q = S1.line(np.log10(V) - L, M, xs, d["grp"], R.errors(ms, mg, L))[0]; print("%s %-9s lag put in, gas shares shuffled inside each group: %+.4f +- %.4f" % (which, foot, q.mean(), q.std()), flush=True)

# ---------- the reading
ASK = [w + "_" + f for w in ("N", "K", "A") for f in S1.A0]; SKIES = dict(N=(1500, 500), K=(1000, 500), A=(300, 300))
def part(key): return os.path.join(os.environ.get("SMD3B_PARTS", HERE), "smd3b_part_%s.json" % key)      # SMD3B_PARTS may name a temporary folder
def odds(o): return float(np.exp(np.clip((o["from_law"] ** 2 - o["from_lag"] ** 2) / 2, -50, 50)))      # above 1: leans to the lag
def one(d, V, eV, foot, S, tag, **kw): o = S1.Reading(d, V, eV, foot, seed=S1.seed("smd3b", foot, tag), **kw).read(S); o["word"] = S2.word(o); o["odds_lag_over_law"] = odds(o); return o
def read(which, foot, budget=65.):
    key = which + "_" + foot; p = part(key); h = json.load(open(p)) if os.path.exists(p) else {}; W, X = h.get("ways", {}), h.get("not_counted", {}); t0 = time.time(); d = table(which); V, eV = speeds(d); S, SW = SKIES[which]
    def save(): h.update(ways=W, not_counted=X); json.dump(h, open(p + ".new", "w"), indent=1); os.replace(p + ".new", p)
    if "word" not in h: h.update(one(d, V, eV, foot, S, which + " main")); save()
    todo = [(k, t, keep, kw) for k, t, keep, kw in ways(which, d) if k not in W]
    for k, t, keep, kw in todo:
        if time.time() - t0 > budget: break
        if t: e = table(which, t); W[k] = one(e, *speeds(e), foot, SW, which + k)
        else: W[k] = one(*S1.cut(d, V, eV, keep), foot, SW, which + k, **kw)
        save()
    k = "the first program's light and sizes"
    if k not in X and time.time() - t0 < budget: e = table(which, theirs=True); X[k] = one(e, *speeds(e), foot, SW, which + k); save()
    print(key, "left", sum(k not in W for k, _, _, _ in ways(which, d)) + (not X), "%.0f s" % (time.time() - t0), flush=True)

def show(k, o, base=None): return "  %-42s %3d  slope %+.4f (law reads %+.4f, lag %+.4f) +- %.4f  from law %+.2f  from lag %+.2f  odds lag:law %.3g  own scatter %.3f  %s%s" % (k, o["n"], o["slope"], o["law_reads"][0], o["lag_reads"][0], o["error"], o["from_law"], o["from_lag"], o["odds_lag_over_law"], o["own_scatter"], o["word"], "  <- CHANGES" if base and o["word"] != base else "")
def report():
    J = os.path.join(HERE, "smd3b.json"); A = json.load(open(J)) if os.path.exists(J) else {}
    for key in ASK:
        if os.path.exists(part(key)): A[key] = json.load(open(part(key)))
        if key not in A: print(key, "NOT READ"); continue
        h = A[key]; h["changed_by"] = [k for k, o in h["ways"].items() if o["word"] != h["word"]]; h["fragile"] = bool(h["changed_by"]); print(key); print(show("ALL COUNTED DISCS", h), " slope less what the law reads %+.4f" % h["slope_corrected"])
        for k, o in h["ways"].items(): print(show(k, o, h["word"]))
        for k, o in h["not_counted"].items(): print(show("[not counted] " + k, o))
        print("  WORD: %s, %s; %d counted ways; changed by: %s" % (h["word"], "FRAGILE" if h["fragile"] else "not fragile", len(h["ways"]), ", ".join("%s (%s)" % (k, h["ways"][k]["word"]) for k in h["changed_by"]) or "none"))
    A["note"] = "Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled. from_law and from_lag are in errors; N's odds number is odds_lag_over_law"; json.dump(A, open(J, "w"), indent=1); print(A["note"])

def after(foot):
    """after the fact, not counted: how firm the words are"""
    for w in ("N", "K", "A"):
        d = table(w); V, eV = speeds(d); z = [one(d, V, eV, foot, 300 if w == "A" else 500, "after %s %d" % (w, j)) for j in range(5)]; q = [o["word"] for o in z]; print("%s %-9s five other sets of random numbers: from law %s; from lag %s; words %s" % (w, foot, " ".join("%+.2f" % o["from_law"] for o in z), " ".join("%+.2f" % o["from_lag"] for o in z), {x: q.count(x) for x in sorted(set(q))}), flush=True)
        if w != "N": e = dict(d, grp=np.where(d["new"].astype(bool), 9, d["grp"])); print(show("%s %s: the 54 on a level of their own" % (w, foot), one(e, V, eV, foot, 300, "after own level " + w)), flush=True)
    d = table("N"); V, eV = speeds(d); R = S1.Reading(d, V, eV, foot, seed=1); f = lambda k: S1.Reading(*S1.cut(d, V, eV, k), foot, seed=1); b = R.fit(V[None], R.ms[None], R.mg[None]); n = len(V); q = []
    for i in range(n): r = f(np.arange(n) != i); q.append(r.fit(r.V[None], r.ms[None], r.mg[None])[0][0])
    q = np.array(q) - b[0][0]; print("N %-9s one disc left out at a time, slope moves by at most: %s" % (foot, ", ".join("%s %+.4f" % (d["name"][i][8:], q[i]) for i in np.argsort(-abs(q))[:5])))
    x = R.mg - R.ms; m = d["m"]; H = S1.line((np.log10(V) - R.L0)[None], m, x[None], np.zeros(n, int), R.errors(R.ms[None], R.mg[None], R.L0[None]))[2][0]; miss = np.log10(V) - R.L0; print("N %-9s level: middle miss of the 54 %+.4f dex; largest leftovers: %s" % (foot, np.median(miss), ", ".join("%s %+.3f" % (d["name"][i][8:], H[i]) for i in np.argsort(-abs(H))[:5])))

if __name__ == "__main__":
    a = sys.argv[1:]
    {"dist": dist, "discs": discs, "compare": compare, "count": count, "fake": fake, "read": read, "report": report, "after": after}[a[0]](*a[1:])
