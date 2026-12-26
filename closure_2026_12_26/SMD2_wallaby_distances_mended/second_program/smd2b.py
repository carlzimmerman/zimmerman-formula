"""SMD2, second program (blind twin): WALLABY's distances mended by another hand, then SMD1's blind second program (smd1b.py) read on the mended table.
Written from FROZEN_CRITERIA.md and the public tables, without the first program, its table maker, its contest of frames or its readings.
  smd2b.py dist         own distances for every WALLABY disc (set W and the ring store), written to smd2b_distances.csv; the first table is not opened
  smd2b.py judges       own check: which frame misses least below 2,000 km/s, against galaxies with directly measured distances
  smd2b.py compare      own distances beside smd2_distances.csv
  smd2b.py count        the discs left after the cuts, and the mending tried two ways (no real speed is read)
  smd2b.py fake Q1|Q2|J canonical|alt      made-up speeds with the law true at the mended distances (no real speed is read)
  smd2b.py read Q1|Q2|J canonical|alt      the reading and its counted ways, in stretches of about a minute
  smd2b.py doubt canonical|alt      after the fact, not counted: how firm Q2's word is, and what moved the slopes
  smd2b.py report       all stored readings
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import csv, json, os, sys, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); LANE = os.path.dirname(HERE); REPO = os.path.dirname(os.path.dirname(LANE)); OUT = os.path.dirname(REPO)
sys.path.insert(0, os.path.join(REPO, "closure_2026_12_26", "SMD1_the_lag_in_small_discs", "second_program"))
import smd1b as S1                                                # imported, not edited; its own store of results is never written
C, F0, H_LG, H_OLD, H_MOULD = 299792.458, 1420405751.768, 68.4, 70., 73.3
SKIP = "WALLABY J130314-172514"                                   # UGCA 320, read before
rows = lambda *p: list(csv.DictReader(open(os.path.join(*p))))

# ---------- the sky
def unit(a, b): a, b = np.radians(a), np.radians(b); return np.stack([np.cos(b) * np.cos(a), np.cos(b) * np.sin(a), np.sin(b)], -1)
def galactic(ra, dec):
    d, r = np.radians(dec), np.radians(ra); d0, r0, l0 = np.radians([27.12825, 192.85948, 122.93192])
    b = np.arcsin(np.sin(d) * np.sin(d0) + np.cos(d) * np.cos(d0) * np.cos(r - r0))
    l = l0 - np.arctan2(np.cos(d) * np.sin(r - r0), np.sin(d) * np.cos(d0) - np.cos(d) * np.sin(d0) * np.cos(r - r0))
    return np.degrees(l) % 360, np.degrees(b)
def apart(a1, d1, a2, d2): return np.degrees(2 * np.arcsin(np.clip(np.linalg.norm(unit(a1, d1) - unit(a2, d2), axis=-1) / 2, 0, 1)))
def towards(l, b, l0, b0): return np.sum(unit(l, b) * unit(l0, b0), -1)

# ---------- speeds in other frames
def v_lg(v, l, b): return v + 316. * towards(l, b, 93., -4.)      # Karachentsev & Makarov 1996
def v_cmb(v, l, b): return v + 369.82 * towards(l, b, 264.021, 48.253)
PULLS = (("Virgo", 15 * (12 + 28 / 60 + 19 / 3600), 12 + 40 / 60, 957., 200., 10., 600., 2300.), ("Great Attractor", 200., -44., 4380., 400., 10., 2600., 6600.), ("Shapley", 202.5, -31., 13600., 85., 12., 10000., 16000.))
def v_mould(v, ra, dec):
    """Mould and others 2000, appendix A: Yahil's Local Group motion, then three infalls with density falling as the distance to the power -2"""
    l, b = galactic(ra, dec); L, B = np.radians(l), np.radians(b)
    vo = v - 79 * np.cos(L) * np.cos(B) + 296 * np.sin(L) * np.cos(B) - 36 * np.sin(B); out = vo.copy(); held = np.zeros(len(vo), bool)
    for _, a, d, va, vf, rad, lo, hi in PULLS:                     # a galaxy inside a cluster's cone and speeds gets the cluster's speed
        k = (apart(ra, dec, a, d) < rad) & (v > lo) & (v < hi) & ~held; out[k] = va; held |= k
    base = out.copy()
    for _, a, d, va, vf, rad, lo, hi in PULLS:
        th = np.cos(np.radians(apart(ra, dec, a, d))); r = np.sqrt(np.maximum(base ** 2 + va ** 2 - 2 * base * va * th, 1.)); own = (base - va * th) / r * va / r
        inside = (apart(ra, dec, a, d) < rad) & (v > lo) & (v < hi); out = out + vf * np.where(inside, 1., th + own)
    return out, held

# ---------- directly measured distances in Cosmicflows-4
def cf4():
    f = {"pgc": (0, 7), "grp": (8, 15), "Vcmb": (22, 27), "sn": (41, 47), "esn": (48, 52), "sbf": (77, 83), "esbf": (84, 89), "tr": (102, 107), "etr": (108, 112), "cep": (113, 119), "ecep": (120, 125), "mas": (126, 131), "emas": (132, 136), "ra": (137, 145), "dec": (146, 154), "l": (155, 163), "b": (164, 172)}
    L = open(os.path.join(OUT, "_external_data", "cosmicflows4", "table2.dat")).read().splitlines()
    d = {k: np.array([float(x[a:z]) if x[a:z].strip() else np.nan for x in L]) for k, (a, z) in f.items()}
    m = np.stack([d[k] for k in ("tr", "cep", "mas", "sbf", "sn")]); e = np.stack([d["e" + k] for k in ("tr", "cep", "mas", "sbf", "sn")]); e = np.where(np.isfinite(m) & np.isfinite(e), e, 99.)
    j = np.argmin(e, 0); i = np.arange(len(L)); d["DM"], d["eDM"] = np.where(e[j, i] < 99, m[j, i], np.nan), e[j, i]; d["how"] = np.array(["TRGB", "Cepheid", "maser", "SBF", "SNIa"])[j]; return d

def catalogue():
    """name: ra, dec, speed from the Sun, freq (nan if none), listed distance. The newest list counts first; all lists kept for the check of the store's distance"""
    o = {}
    for x in rows(OUT, "_external_data", "wallaby_dr2", "wallaby_dr2_source_catalogue.csv"): o.setdefault(x["name"], []).append((float(x["ra"]), float(x["dec"]), float(x["dist_h"]), float(x["freq"]), "DR2"))
    fr = {}
    for f in ("AS102.wallaby_pdr2_kinematic_models_v01.csv", "AS102.wallaby_pilot_dr1_kinmodel_cat_v01.csv"):
        for x in rows(REPO, "_external_data", "wrb1", f): fr.setdefault(x["name"], []).append(float(x["freq"]))
    for f in ("AS102.wallaby_pdr2_sourcecatalogue_v01.csv", "AS102.wallaby_pilot_dr1_sourcefind_cat_v01.csv"):
        for x in rows(REPO, "_external_data", "wrb1", f): o.setdefault(x["name"], []).append((float(x["ra"]), float(x["dec"]), float(x["dist_h"]), fr.get(x["name"], [np.nan])[0], f[14:18]))
    return o

def dist():
    cat = catalogue(); c4 = cf4(); good = np.where(c4["eDM"] <= .30)[0]; O = []
    W = [("W", x["name"], float(x["D"]), float(x["eD"])) for x in rows(REPO, "closure_2026_12_26", "SMD1_the_lag_in_small_discs", "smd1_discs.csv") if x["set"] == "W"]
    z = np.load(os.path.join(REPO, "_external_data", "rgo1_rings.npz"), allow_pickle=True)
    W += [("store", str(z["name"][j]), float(z["beam"][j]) * 206.264806 / 30., float(z["eD"][j])) for j in np.where(z["src"] == 2)[0]]         # the store keeps no distance; its beam is 30 seconds of arc at it
    print("discs: set W %d, ring store %d; in both: %d" % (sum(w[0] == "W" for w in W), sum(w[0] == "store" for w in W), len({w[1] for w in W if w[0] == "W"} & {w[1] for w in W if w[0] == "store"})))
    for s, n, D0, e0 in W:
        c = min(cat[n], key=lambda q: abs(np.log(q[2] / D0))); ra, dec, dh, fq, src = c; v = dh * H_OLD; vf = C * (F0 / fq - 1); l, b = galactic(ra, dec); vl = v_lg(v, l, b)
        sep = apart(ra, dec, c4["ra"][good], c4["dec"][good]); k = np.argmin(sep); near = sep[k] * 60 < 1.; g = good[k]
        vm, held = v_mould(np.array([v]), np.array([ra]), np.array([dec]))
        Dv = vl / H_LG; ev = .28 if vl < 2000 else .14; dm = (10 ** ((c4["DM"][g] - 25) / 5), .05) if near else (np.nan, np.nan)
        O.append(dict(set=s, name=n, ra=ra, dec=dec, l=l, b=b, D_old=D0, D_list=dh, v_sun=v, v_freq=vf, v_lg=vl, D_speed=Dv, eD_speed=ev, D_measured=dm[0], how=c4["how"][g] if near else "", D=dm[0] if near else Dv, eD=.05 if near else ev, D_mould=vm[0] / H_MOULD, in_cluster_cone=int(held[0]), nearest_cf4_arcmin=sep[k] * 60))
    with open(os.path.join(HERE, "smd2b_distances.csv"), "w") as f:
        w = csv.DictWriter(f, O[0].keys()); w.writeheader(); w.writerows([{k: ("%.5g" % x if isinstance(x, float) and k not in ("ra", "dec") else "%.5f" % x if isinstance(x, float) else x) for k, x in o.items()} for o in O])
    a = lambda k, s=None: np.array([o[k] for o in O if s is None or o["set"] == s])
    dv = a("v_freq") - a("v_sun"); f = np.isfinite(dv); print("listed distance x 70 against the line's frequency (c(f0/f - 1)): %d discs, median %+.2f km/s, extremes %+.2f %+.2f; %d without a frequency" % (f.sum(), np.median(dv[f]), dv[f].min(), dv[f].max(), (~f).sum()))
    r = np.log10(a("D_old") / a("D_list")); print("distance used by SMD1 or the store over the listed one, dex: extremes %+.4f %+.4f" % (r.min(), r.max()))
    for s in ("W", "store"):
        q = np.log10(a("D", s) / a("D_old", s)); print("%-5s mended over old, dex: median %+.4f, 10 to 90 per cent %+.4f %+.4f, extremes %+.4f %+.4f; below 2,000 km/s (Local Group) %d of %d, (Sun) %d; between the two lines: %s" % (s, np.median(q), *np.percentile(q, [10, 90]), q.min(), q.max(), (a("v_lg", s) < 2000).sum(), len(q), (a("v_sun", s) < 2000).sum(), ", ".join(o["name"][8:] for o in O if o["set"] == s and (o["v_lg"] < 2000) != (o["v_sun"] < 2000)) or "none"))
    print("measured distances taken:"); [print("  %-5s %-24s %s %.2f Mpc (by speed %.2f, listed %.2f), match %.2f arcmin" % (o["set"], o["name"], o["how"], o["D_measured"], o["D_speed"], o["D_old"], o["nearest_cf4_arcmin"])) for o in O if o["how"]]
    print("next nearest misses of the match, 1 to 3 arcmin:", [(o["name"], round(o["nearest_cf4_arcmin"], 2)) for o in O if 1 <= o["nearest_cf4_arcmin"] < 3])
    print("in a cluster's cone of the infall model:", {s: int(a("in_cluster_cone", s).sum()) for s in ("W", "store")})

# ---------- own check of the choice of frame
def judges():
    c4 = cf4(); T = rows(HERE, "smd2b_distances.csv"); ra, dec = np.array([[float(t["ra"]), float(t["dec"])] for t in T]).T
    print("own galactic coordinates against Cosmicflows-4's: 99.9 in 100 within %.4f deg" % np.percentile(apart(*galactic(c4["ra"], c4["dec"]), c4["l"], c4["b"]), 99.9)); print("Lean: log speed/H less log distance; above zero = set too far. H as in use: Sun 70, Local Group 68.4, microwave background 70, infall 73.3.")
    vs = c4["Vcmb"] - 371. * towards(c4["l"], c4["b"], 264.14, 48.26); gv = {}
    for i, g in enumerate(c4["grp"]): gv.setdefault(g, []).append(i)
    ok = np.where(c4["eDM"] <= .30)[0]; lo = np.full(len(c4["ra"]), 180.); un = unit(ra, dec)
    np.seterr(all="ignore")                                        # the Mac's matrix product warns for no reason
    lo[ok] = np.degrees(np.arccos(np.clip((unit(c4["ra"][ok], c4["dec"][ok]) @ un.T).max(1), -1, 1)))
    frames = ("Sun", "Local Group", "microwave background", "infall (Mould)"); fixed = {}
    def table(tag, rad, per, sel, vlim=2000., far=6000., quiet=False):
        k = ok[(lo[ok] <= rad) & sel[ok]]
        if per == "groups":
            U = {}
            for i in k: U.setdefault(c4["grp"][i], []).append(i)
            I = [np.array(q) for q in U.values()]; w = [1 / c4["eDM"][q] ** 2 for q in I]; mean = lambda x: np.array([np.sum(x[q] * p) / p.sum() for q, p in zip(I, w)])
            DM, R, De = mean(c4["DM"]), mean(c4["ra"]), mean(c4["dec"]); V = np.array([np.median(vs[gv[g]]) for g in U]); e = np.array([p.sum() ** -.5 for p in w])
        else: DM, R, De, V, e = c4["DM"][k], c4["ra"][k], c4["dec"][k], vs[k], c4["eDM"][k]
        l, b = galactic(R, De); vl = v_lg(V, l, b); keep = (vl > 200) & (V > 200) & (V < far); D = 10 ** ((DM - 25) / 5); near = keep & (vl < vlim)
        VV = {"Sun": V, "Local Group": vl, "microwave background": v_cmb(V, l, b), "infall (Mould)": v_mould(V, R, De)[0]}; o = []
        for f in frames:
            q = np.log10(np.maximum(VV[f], 1.) / D); h = np.median(q[keep]); hf = np.median(q[keep & ~near]) if (keep & ~near).sum() > 5 else np.nan; a, z = q[near] - h, q[near] - hf
            m = np.sqrt(np.mean(a ** 2)), np.mean(a), 1.4826 * np.median(abs(a - np.median(a))), np.sqrt(np.mean(z ** 2)); fixed.setdefault(f, h); y = q[near] - fixed[f]; w = q[near] - np.log10({"Sun": H_OLD, "Local Group": H_LG, "infall (Mould)": H_MOULD}.get(f, H_OLD)); o.append((f, 10 ** h, *m, np.sqrt(np.mean(y ** 2)), np.mean(y), np.sqrt(np.mean(w ** 2)), np.mean(w), a))
        if not quiet:
            print("\n%s: %d judges, %d below 2,000 km/s" % (tag, keep.sum(), near.sum())); print("  %-22s %7s | %9s %7s %9s | %18s | %21s %7s | %16s %7s" % ("way", "own H", "rms below", "lean", "rob scat", "rms, H from beyond", "rms, H of first table", "lean", "rms, H as in use", "lean"))
            for f, h, r, mn, sc, rz, ry, my, rw, mw, _ in o: print("  %-22s %7.1f | %9.3f %+7.3f %9.3f | %18.3f | %21.3f %+7.3f | %16.3f %+7.3f" % (f, h, r, mn, sc, rz, ry, my, rw, mw))
            s, lg = o[0][-1], o[1][-1]; rng = np.random.default_rng(7); n = len(s); j = rng.integers(0, n, (4000, n)); B = {x[0]: np.sqrt(np.mean(x[-1][j] ** 2, 1)) for x in o}
            print("  drawn again 4,000 times, Local Group is least in %.0f in 100; less than the Sun's frame in %.0f in 100" % (100 * np.mean(np.all([B["Local Group"] <= B[f] for f in frames], 0)), 100 * np.mean(B["Local Group"] < B["Sun"])))
            print("  largest misses, Local Group:", ", ".join("%+.2f" % x for x in sorted(lg, key=abs)[::-1][:6]))
        return o
    a = np.ones(len(lo), bool); tr = c4["how"] == "TRGB"; nth = c4["dec"] > -10
    table("groups within 20 degrees of a WALLABY disc", 20, "groups", a); table("galaxies one by one, 20 degrees", 20, "galaxies", a); table("groups within 10 degrees", 10, "groups", a); table("groups within 30 degrees", 30, "groups", a)
    table("groups, 20 degrees, red giants alone", 20, "groups", tr); table("groups, 20 degrees, without red giants", 20, "groups", ~tr); table("groups, 20 degrees, north of -10", 20, "groups", nth); table("groups, 20 degrees, south of -10", 20, "groups", ~nth)
    v = c4["Vcmb"]; table("groups, 20 degrees, without the Virgo cone (10 degrees)", 20, "groups", apart(c4["ra"], c4["dec"], PULLS[0][1], PULLS[0][2]) > 10)

# ---------- own distances beside the first table's (opened only after smd2b_distances.csv was written)
def compare():
    T = {t["name"]: t for t in rows(LANE, "smd2_distances.csv")}; M = rows(HERE, "smd2b_distances.csv"); print("discs: mine %d, the table's %d, in both %d" % (len(M), len(T), sum(m["name"] in T for m in M)))
    f = lambda x: float(x) if x not in ("", None) else np.nan; M = [m for m in M if m["name"] in T]
    for k, t in (("v_sun", "v_sun"), ("D_old", "D_table"), ("D_speed", "D_lg"), ("D_mould", "D_infall"), ("D_measured", "D_measured"), ("D", "D_used"), ("eD", "eD_used")):
        a, b = np.array([f(m[k]) for m in M]), np.array([f(T[m["name"]][t]) for m in M]); q = np.log10(a / b); ok = np.isfinite(q); far = np.where(ok & (abs(q) > .003))[0]
        print("  %-11s mine over the table's, dex: median %+.5f, extremes %+.5f %+.5f, %d discs; apart by more than 0.003: %d %s; only one has it: %s" % (k, np.median(q[ok]), q[ok].min(), q[ok].max(), ok.sum(), len(far), [(M[i]["name"][8:], round(a[i], 2), round(b[i], 2)) for i in far][:12], [M[i]["name"][8:] for i in np.where(np.isfinite(a) != np.isfinite(b))[0]]))

# ---------- the mended tables
WAYS5 = ("distances by the infall model", "distances by the 2M++ streams", "speed alone, no measured distance", "measured distances in the other surveys too", "the same discs as before")
KEPT = {}
def smd1_discs(which):
    """smd1b's own discs, worked out once; SMD2B_KEEP may name a temporary file that carries them from one piece of the run to the next"""
    p = os.environ.get("SMD2B_KEEP", "")
    if "fresh" not in KEPT and p and os.path.exists(p): KEPT["fresh"] = json.load(open(p))
    if "fresh" not in KEPT:
        KEPT["fresh"] = [q for q in S1.fresh() if q["name"] != SKIP]
        if p: json.dump(KEPT["fresh"], open(p + str(os.getpid()), "w")); os.replace(p + str(os.getpid()), p)
    if which == "J" and "store" not in KEPT: KEPT["store"] = S1.store()
    return KEPT["fresh"] + (KEPT["store"] if which == "J" else [])
def mended(which, way=None, back=False):
    """smd1b's discs, each moved to its mended distance before the cuts: masses by D^2, lengths and squared speeds by D. back=True keeps the mended discs but puts the old distances back (for a check only)"""
    P = {t["name"]: t for t in rows(HERE, "smd2b_distances.csv")}; T = {t["name"]: t for t in rows(LANE, "smd2_distances.csv")} if way == WAYS5[1] else {}
    other = {t["name"]: float(t["D_measured"]) for t in rows(LANE, "smd2_others.csv")} if way == WAYS5[3] else {}; keep = []
    for o in smd1_discs(which):
        n = o["name"]; new = dict(o); f = 1.
        if n in P:
            p = P[n]; seen = p["how"] != ""; D, e = float(p["D"]), float(p["eD"])
            if way == WAYS5[0] and not seen: D = float(p["D_mould"])
            if way == WAYS5[1] and not seen: D = float(T[n]["D_map150"])
            if way == WAYS5[2]: D, e = float(p["D_speed"]), float(p["eD_speed"])
            f = D / float(p["D_old"]); new["D"], new["eD"] = D, e
        elif n in other and not o["old"]: f = other[n] / o["D"]; new["D"], new["eD"] = other[n], .05
        for k in ("log_ms", "log_mg"): new[k] = o[k] + 2 * np.log10(f)
        for k in ("Rd", "r_last", "beam", "st", "gs"): new[k] = o[k] * f
        def passes(x):
            m = np.log10(10 ** x["log_ms"] + 10 ** x["log_mg"]); return m >= 8 and (which == "Q2" or m <= np.log10(5e9)) and 30 <= x["inc"] <= 85 and (x["old"] or x["r_last"] >= 2 * x["Rd"])
        if passes(o if way == WAYS5[4] else new): keep.append(o if back else new)
    d = {k: np.array([o.get(k, np.nan) for o in keep]) for k in ("name", "grp", "old", "log_ms", "log_mg", "e_ms", "D", "eD", "inc", "ei", "Rd", "r_last", "beam", "st", "gs", "shape_canonical", "shape_alt", "image_ba", "q")}
    d["m"] = np.log10(10 ** d["log_ms"] + 10 ** d["log_mg"]); return d

def direct(d):
    """the discs' own pull at the mended distance worked out anew from the profiles, not by scaling"""
    cat, st, gs = S1.wallaby(), d["st"].copy(), d["gs"].copy()
    for i in np.where(d["grp"] == 0)[0]:
        st[i] = S1.freeman(10 ** d["log_ms"][i], d["Rd"][i], d["r_last"][i]); gs[i] = S1.wallaby_gas(cat[d["name"][i]], d["D"][i], 10 ** d["log_mg"][i], d["r_last"][i])[0]
    return st, gs

def count():
    for w in ("Q1", "Q2", "J"):
        d = mended(w); o = mended(w, WAYS5[4]); a, b = set(d["name"]), set(o["name"]); print("%s: %d discs %s; before %d; come in: %s; go out: %s" % (w, len(d["m"]), {S1.GROUPS[g]: int((d["grp"] == g).sum()) for g in np.unique(d["grp"])}, len(b), ", ".join(sorted(a - b)) or "none", ", ".join(sorted(b - a)) or "none"))
        print("    the other ways of distance:", {k: len(mended(w, k)["m"]) for k in WAYS5[:4]})
        if w != "J": st, gs = direct(d); print("    pull at the new distance, by profile over by scaling, dex: stars %+.5f %+.5f, gas %+.5f %+.5f (extremes)" % (*(lambda q: (q.min(), q.max()))(np.log10(st / d["st"])), *(lambda q: (q.min(), q.max()))(np.log10(gs / d["gs"]))))
    c4 = cf4(); print("distances in smd2_others.csv found in Cosmicflows-4 (same value, good to 0.30):", sum(np.any((c4["eDM"] <= .3) & (abs(10 ** ((c4["DM"] - 25) / 5) / float(t["D_measured"]) - 1) < .002)) for t in rows(LANE, "smd2_others.csv")), "of 22")

def fake(which, foot):
    """no real speed: the law, then the lag, true at the mended distances"""
    d = mended(which); old = mended(which, back=True); n = len(d["m"]); eV = np.full(n, 4.); st, gs = direct(d); exact = 10 ** (S1.law(st + gs, d["r_last"], S1.A0[foot]) + d["shape_" + foot])
    for tag, t in (("mended table", d), ("old distances of SMD1", old)):
        R = S1.Reading(t, None, eV, foot, seed=S1.seed(which, foot, "fake")); b = R.fit(exact[None], R.ms[None], R.mg[None])[0][0]; print("%s %-9s law's speeds at the mended distances, no errors, read on the %-21s %+.4f" % (which, foot, tag + ":", b), flush=True)
    R = S1.Reading(d, None, eV, foot, seed=S1.seed(which, foot, "fake2")); R2 = S1.Reading(old, None, eV, foot, seed=3); e = {}
    for sl in (0., S1.LAG):
        V, ms, mg, D = R.sky(400, sl, .05); b = R.fit(V, ms, mg, D)[0]; f = 2 * np.log10(old["r_last"] / d["r_last"]); b2 = R2.fit(V, ms + f, mg + f, D)[0]; e[sl] = b
        print("%s %-9s made-up skies, true slope %+.3f: read on the mended table %+.4f +- %.4f, on the old distances %+.4f" % (which, foot, sl, b.mean(), b.std(), b2.mean()), flush=True)

# ---------- the reading
def word(o):
    return "STEEPER THAN THE LAG" if o["from_law"] <= -2 and o["from_lag"] <= -2 else o["word"]
def store_path(key): return os.path.join(HERE, "smd2b_part_%s.json" % key)
def read(which, foot, budget=60., S=1000, SW=400):
    key = which + "_" + foot; p = store_path(key); h = json.load(open(p)) if os.path.exists(p) else {}; W, X = h.get("ways", {}), h.get("shown_only", {}); d = mended(which); V, eV = S1.speeds(d); t0 = time.time()
    def save(): h.update(ways=W, shown_only=X); json.dump(h, open(p + ".new", "w"), indent=1); os.replace(p + ".new", p)
    def one(t, v, e, skies, tag, **kw): o = S1.Reading(t, v, e, foot, seed=S1.seed("smd2b", which, foot, tag), **kw).read(skies); o["word"] = word(o); return o
    if "word" not in h: h.update(one(d, V, eV, S, "main")); save()
    for k, keep, kw in S1.ways(d):
        if k not in W and time.time() - t0 < budget: W[k] = one(*S1.cut(d, V, eV, keep), SW, k, **kw); save()
    for k in WAYS5:
        if k not in W and time.time() - t0 < budget: t = mended(which, k); W[k] = one(t, *S1.speeds(t), SW, k); save()
    if which != "J":
        for k, keep in (("below 1e9 suns (not counted)", d["m"] < 9), ("above 1e9 suns (not counted)", d["m"] >= 9)):
            if k not in X and time.time() - t0 < budget: X[k] = one(*S1.cut(d, V, eV, keep), SW, k); save()
    left = sum(k not in W for k, _, _ in S1.ways(d)) + sum(k not in W for k in WAYS5) + (0 if which == "J" else 2 - len(X)); print(key, "done" if not left else "%d lines left" % left, "%.0f s" % (time.time() - t0), flush=True)

def doubt(foot):
    """after the fact, not counted: how firm Q2's word is in the ways that sit near the line, with other random numbers; and what moved the slopes"""
    d = mended("Q2"); V, eV = S1.speeds(d)
    for k, keep, kw in [("all counted discs", np.ones(len(d["m"]), bool), {})] + [w for w in S1.ways(d) if w[0] in ("without LKT", "last ring from 3 beams", "stars 0.15 heavier")]:
        z = [S1.Reading(*S1.cut(d, V, eV, keep), foot, seed=S1.seed("smd2b doubt", foot, k, j), **kw).read(400) for j in range(6)]; w = [word(o) for o in z]; print("Q2 %-9s %-24s six other sets of random numbers: from law %s; words %s" % (foot, k, " ".join("%+.2f" % o["from_law"] for o in z), {q: w.count(q) for q in sorted(set(w))}), flush=True)
    for q in ("Q1", "Q2", "J"):
        t = []
        for tag, x in (("before, without UGCA 320", None), ("same discs, mended", WAYS5[4]), ("mended, new cuts", "")):
            if x is None:
                names = mended(q, WAYS5[4])["name"]; O = {(o["name"], o["old"]): o for o in smd1_discs(q)}; e = mended(q, WAYS5[4]); a = {k: np.array([O[(n, bool(b))].get(k, np.nan) for n, b in zip(e["name"], e["old"])]) for k in e if k != "m"}; a["m"] = np.log10(10 ** a["log_ms"] + 10 ** a["log_mg"])
            else: a = mended(q, x or None)
            v, ev = S1.speeds(a); R = S1.Reading(a, v, ev, foot, seed=1); t.append("%s %d discs %+.4f" % (tag, len(a["m"]), R.fit(v[None], R.ms[None], R.mg[None])[0][0]))
        print("%-2s %-9s slope as read: %s" % (q, foot, "; ".join(t)), flush=True)

def report():
    A = {}; J = os.path.join(HERE, "smd2b.json"); A = json.load(open(J)) if os.path.exists(J) else {}
    for key in [w + "_" + f for w in ("Q1", "Q2", "J") for f in S1.A0]:
        if os.path.exists(store_path(key)): A[key] = json.load(open(store_path(key)))
        if key not in A: continue
        h = A[key]; h["changed_by"] = [k for k, o in h["ways"].items() if o["word"] != h["word"]]; h["fragile"] = bool(h["changed_by"]); print(key); print(S1.show("ALL COUNTED DISCS", h), " slope less what the law reads %+.4f" % h["slope_corrected"])
        for k, o in {**h["ways"], **h["shown_only"]}.items(): print(S1.show(k, o, h["word"] if k in h["ways"] else None))
        print("  WORD: %s, %s; %d counted ways; changed by: %s" % (h["word"], "FRAGILE" if h["fragile"] else "not fragile", len(h["ways"]), ", ".join("%s (%s)" % (k, h["ways"][k]["word"]) for k in h["changed_by"]) or "none"))
    json.dump(A, open(J, "w"), indent=1)

if __name__ == "__main__":
    a = sys.argv[1:]
    {"dist": dist, "judges": judges, "compare": compare, "count": count, "fake": fake, "read": read, "doubt": doubt, "report": report}[a[0]](*a[1:])
