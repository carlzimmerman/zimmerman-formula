#!/usr/bin/env python3
"""WMS1: do the groups "Newtonian-bound" and "a0 line only" of the companion lists stand with better star masses? Rules: FROZEN_CRITERIA.md.

  python3 -I wms1_masses.py fetch           Gaia DR4 values of every star (ESA archive; ids as text)          -> wms1_gaia_dr4.csv
  python3 -I wms1_masses.py                 the check                                                         -> wms1_stars.csv, wms1_systems.csv, wms1.out
  python3 -I wms1_masses.py --scale 0.5     twin with every better mass halved (must report many changes)      -> wms1_SCALE0.5.out only
  python3 -I wms1_masses.py --scale 2       twin with every better mass doubled (no Newtonian star may leave)  -> wms1_SCALE2.out only
Information only: publishes nothing, adopts nothing, moves no gate word. kappa = 1/2 is FITTED.
"""
import csv, io, math, os, statistics as st, sys, time, urllib.parse, urllib.request

HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, "..", "..")); K, A0, GN, MS, AU = 4.740470, 9.36e-11, 6.67430e-11, 1.98892e30, 1.495978707e11
D14, D16, REC, D18, TEN = "closure_2026_12_18/WBC14_wbc13_verification", "closure_2026_12_18/WBC16_wbc15_verification", "closure_2026_12_21/WIN2_corrected_records/catalogue_recheck", "closure_2026_12_21/WBC18_remaining_companions", "closure_2026_12_22/TEN1_left_out_by_mistake"
rd = lambda *p: list(csv.DictReader(open(os.path.join(ROOT, *p), newline="", encoding="utf-8")))
fl = lambda x: float(x) if x not in ("", None) else math.nan
SCALE = float(sys.argv[sys.argv.index("--scale") + 1]) if "--scale" in sys.argv else 1.0
GB = [(4.0, 0.058), (5.0, -0.039), (6.0, -0.136), (7.0, -0.233), (8.0, -0.333), (9.0, -0.463), (10.0, -0.637), (11.0, -0.778), (12.0, -0.867), (13.0, -0.964), (14.5, -1.110)]   # Giovinazzi & Blake 2022: M_RP, log10(mass)


def write(p, R):
    with open(os.path.join(HERE, p), "w", newline="", encoding="utf-8") as f: w = csv.DictWriter(f, list(R[0])); w.writeheader(); w.writerows(R)


def systems():   # one row per companion: sample, status, ids, distance, separation, speed, published limits and masses
    S, out = {r["dr4_source_id"]: r["status"] for r in rd(REC, "win2_status.csv")}, []; T = {r["dr4_source_id"]: r["word"] for r in rd(TEN, "ten1_stars.csv")}; F = {r["third_sid"]: r for r in rd(D14, "WBC14_final.csv")}; tier = dict(clean_pending_simbad="newtonian", framework_only="a0_line_only")
    M14, M16 = ({r["third_sid"]: r for r in rd(d, f)} for d, f in ((D14, "WBC14_masses.csv"), (D16, "WBC16_masses.csv")))
    for tag, R, M in (("262 list", rd(D14, "WBC14_new_v1_1.csv"), M14), ("98 list", rd(D16, "WBC16_new.csv"), M16), ("TEN1", [F[i] for i in T], M14)):
        for r in R:
            i = r["third_sid"]; m = M[i]; b = r["sid_B"] if tag != "98 list" else ""
            out.append(dict(sample=tag, status="new" if (S.get(i) or T[i]) in ("new", "WOULD BE NEW") else "listed before", name=r.get("name", "") if tag == "262 list" else "", C=i, A=r["sid_A"], B=b, th=float(r["th_min"]), sep=float(r["sep_AU"]), v=float(r["v_rel"]), ve=float(r["v_esc"]), vf=float(r["v_esc_fw"]), group=tier[r["tier"]], old=(fl(m["M_A"]), fl(m["M_B"]) if b else 0.0, fl(m["M_C"]))))
    keep = {r["third_sid"]: r for r in rd(D18, "WBC18_clean_list.csv")}
    for r in rd(D18, "WBC18_groups.csv"):
        if r["third_sid"] in keep: out.append(dict(sample="WBC18", status="new", name="", C=r["third_sid"], A=r["sid_A"], B=r["sid_B"], th=float(r["th_min"]), sep=float(r["sep_AU"]), v=float(r["v_rel"]), ve=float(r["v_esc"]), vf=float(r["v_esc_fw"]), group=dict(newtonian="newtonian").get(r["group"], "a0_line_only"), old=tuple(float(r[k]) for k in ("MA", "MB", "MC"))))
    return out


def tap(q):
    d = urllib.parse.urlencode(dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=q)).encode()
    for k in range(6):
        try:
            t = urllib.request.urlopen(urllib.request.Request("https://gea.esac.esa.int/tap-server/tap/sync", d, {"User-Agent": "catalogue-check"}), timeout=90).read().decode()
            if not t.lstrip().startswith("<"): return list(csv.DictReader(io.StringIO(t)))
        except Exception as e: print("retry", k, str(e)[:90], flush=True)
        time.sleep(4 + 4 * k)
    sys.exit("the archive did not answer")


def fetch():
    ids = sorted({s[k] for s in systems() for k in "ABC" if s[k]}, key=int); G = {}
    for i in range(0, len(ids), 200):
        c = ",".join(ids[i:i + 200])
        for q in ("SELECT source_id, ra, dec, pmra, pmdec FROM gaiadr4.all_source_astrometry WHERE source_id IN (", "SELECT source_id, phot_g_mean_mag, phot_bp_mean_mag, phot_rp_mean_mag, logg, teff FROM gaiadr4.gaia_source WHERE source_id IN (", "SELECT source_id, mass_flame, mass_flame_lower, mass_flame_upper, evolstage_flame, logg_gspphot FROM gaiadr4.ap_xp WHERE source_id IN ("):
            for r in tap(q + c + ")"): G.setdefault(r["source_id"], {}).update(r)
    F = ["source_id", "ra", "dec", "pmra", "pmdec", "phot_g_mean_mag", "phot_bp_mean_mag", "phot_rp_mean_mag", "logg", "teff", "mass_flame", "mass_flame_lower", "mass_flame_upper", "evolstage_flame", "logg_gspphot"]
    assert set(G) == set(ids), len(set(ids) - set(G)); write("wms1_gaia_dr4.csv", [{k: G[i].get(k, "") for k in F} for i in ids]); print(f"{len(ids)} stars; with BP and RP {sum(bool(g.get('phot_bp_mean_mag') and g.get('phot_rp_mean_mag')) for g in G.values())}, log g {sum(bool(g.get('logg')) for g in G.values())}, FLAME mass {sum(bool(g.get('mass_flame')) for g in G.values())}")


def limits(m, s): y = GN * m * MS / (s * AU) ** 2 / A0; return 42.1 * math.sqrt(m / s), math.sqrt(2) * 29.7847 * math.sqrt(m / s) * (1 + 1 / y) ** 0.25
def word(v, l): return "newtonian" if v < l[0] else "a0_line_only" if v < l[1] else "faster_than_both"
def interp(T, x):
    if x <= T[0][0]: return T[0][1]
    for (a, p), (b, q) in zip(T, T[1:]):
        if x <= b: return p + (q - p) * (x - a) / (b - a)
    return T[-1][1]
def sep(p, q): return math.hypot((fl(p["ra"]) - fl(q["ra"])) * math.cos(math.radians(fl(p["dec"]))), fl(p["dec"]) - fl(q["dec"])) * 3600


def centre(G, s, m):   # speed and separation of C against the centre of mass of A + B
    a, b, c = (G[s[k]] for k in "ABC"); f = m[0] / (m[0] + m[1]); d = s["sep"] / s["th"]; x = {k: f * fl(a[k]) + (1 - f) * fl(b[k]) for k in ("ra", "dec", "pmra", "pmdec")}
    return K * d / 1000 * math.hypot(fl(c["pmra"]) - x["pmra"], fl(c["pmdec"]) - x["pmdec"]), sep(c, x) * d


def main():
    S, G, L = systems(), {r["source_id"]: r for r in rd("closure_2026_12_22/WMS1_star_masses", "wms1_gaia_dr4.csv")}, []; stars = []
    # ---- the published numbers must come back with the published masses
    worst = max(abs(limits(sum(s["old"]), s["sep"])[k] - s[q]) for s in S for k, q in ((0, "ve"), (1, "vf"))); wrong = [s["C"] for s in S if word(s["v"], (s["ve"], s["vf"])) != s["group"] or word(s["v"], limits(sum(s["old"]), s["sep"])) != s["group"]]
    cm = {r["dr4_source_id"]: r for r in rd(REC, "win2_host_motion.csv") if r["group_centre_of_mass"]}; name = dict(newtonian_bound="newtonian", a0_line_only="a0_line_only", neither="faster_than_both"); off = []
    for s in S:
        if s["sample"] == "262 list": v, x = centre(G, s, s["old"]); off.append(name[cm[s["C"]]["group_centre_of_mass"]] != word(v, limits(sum(s["old"]), x)))
    L.append(f"published masses: {len(S)} systems, escape speeds come back to {worst:.1e} km/s, groups that differ: {len(wrong)}; centre-of-mass groups that differ from the record: {sum(off)} of {len(off)}")
    if worst > 1.5e-3 or wrong or sum(off): print(L[0]); sys.exit("the published numbers do not come back")
    # ---- every star: absolute magnitudes, colour, kind
    for s in S:
        d = s["sep"] / s["th"]; mod = 5 * math.log10(d / 10)
        for k, old in zip("ABC", s["old"]):
            if not s[k]: continue
            g = G[s[k]]; near = min(sep(g, G[s[j]]) for j in "ABC" if j != k and s[j]); G_, B, R = (fl(g[c]) for c in ("phot_g_mean_mag", "phot_bp_mean_mag", "phot_rp_mean_mag")); clean = near > 3.5 and not math.isnan(B) and not math.isnan(R); MG, logg = G_ - mod, fl(g["logg"])
            kind = "white dwarf" if clean and MG > 3.25 * (B - R) + 9.625 else "evolved" if MG < 4.0 and ((clean and B - R > 0.90) or logg < 3.9) else "normal"
            stars.append(dict(sample=s["sample"], status=s["status"], name=s["name"], system=s["C"], part=k, source_id=s[k], M_G=MG, colour=B - R if clean else math.nan, M_RP=R - mod if clean else math.nan, logg=logg, flame=fl(g["mass_flame"]), kind=kind, near=near, old=old))
    locus = {}
    for x in stars:
        if x["kind"] == "normal" and not math.isnan(x["M_RP"]): locus.setdefault(math.floor(x["M_G"] * 2), {})[x["source_id"]] = x["M_G"] - x["M_RP"]
    T = sorted((k / 2 + 0.25, st.median(v.values())) for k, v in locus.items() if len(v) >= 3)
    for x in stars:
        x["from_RP"] = "own" if not math.isnan(x["M_RP"]) else "from M_G"; R = x["M_RP"] if x["from_RP"] == "own" else x["M_G"] - interp(T, x["M_G"]); f = x["flame"]; x["M_RP_used"] = R
        if x["kind"] == "white dwarf": m, lo, how = 0.67, 0.50, "white dwarf, mean"
        elif x["kind"] == "evolved": m, lo, how = (f if not math.isnan(f) else 1.31), 0.90, "FLAME" if not math.isnan(f) else "giant, mean"
        elif R >= 4.0: m = 10 ** interp(GB, R); lo, how = 0.9 * m, "red magnitude"
        else: m = f if not math.isnan(f) else x["old"]; lo, how = 0.9 * m, "FLAME" if not math.isnan(f) else "old relation"
        x.update(new=m * SCALE, low=lo * SCALE, how=how)
    both = [10 ** interp(GB, x["M_RP"]) / x["flame"] for x in {x["source_id"]: x for x in stars}.values() if x["kind"] == "normal" and x["M_RP"] >= 4.0 and not math.isnan(x["flame"])]; both.sort()
    L.append(f"stars: {len(stars)} places, {len({x['source_id'] for x in stars})} different; clean colour {sum(x['from_RP'] == 'own' for x in stars)}; kinds " + ", ".join(f"{k} {sum(x['kind'] == k for x in stars)}" for k in ("normal", "white dwarf", "evolved")) + f"; fainter than M_G 11.1 {sum(x['M_G'] > 11.1 for x in stars)}")
    L.append(f"red-magnitude relation against FLAME, clean normal stars: {len(both)}, median ratio {st.median(both):.3f}, middle two thirds {both[len(both) // 6]:.2f} to {both[-1 - len(both) // 6]:.2f}" + (" -> MORE THAN 10 %, a limit of the result" if abs(st.median(both) - 1) > 0.1 else ""))
    B = {}
    for x in {x["source_id"]: x for x in stars}.values():
        if x["kind"] == "normal" and x["M_RP"] >= 4.0 and not math.isnan(x["flame"]): B.setdefault(min(int(x["M_RP"]), 11), []).append((10 ** interp(GB, x["M_RP"]), x["old"], x["flame"]))
    L.append("  by absolute red magnitude (stars: median red-magnitude relation / old relation / FLAME, suns): " + "; ".join(f"{k}{'+' if k == 11 else f'-{k + 1}'} ({len(v)}: {st.median(a for a, _, _ in v):.2f} / {st.median(b for _, b, _ in v):.2f} / {st.median(c for _, _, c in v):.2f})" for k, v in sorted(B.items())))
    # ---- groups again
    by = {}
    for x in stars: by.setdefault((x["sample"], x["system"]), {})[x["part"]] = x
    out = []
    for s in S:
        p = by[s["sample"], s["C"]]; new, low = (tuple(p[k][w] if k in p else 0.0 for k in "ABC") for w in ("new", "low")); ln = limits(sum(new), s["sep"]); a, b = word(s["v"], ln), word(s["v"], limits(sum(low), s["sep"]))
        fm = [p[k]["flame"] if not math.isnan(p[k]["flame"]) else p[k]["new"] for k in "ABC" if k in p]; c = word(s["v"], limits(sum(fm), s["sep"]))   # added after the comparison with FLAME was seen
        o = dict(sample=s["sample"], status=s["status"], name=s["name"], dr4_source_id=s["C"], group=s["group"], mass_published=f"{sum(s['old']):.3f}", mass_better=f"{sum(new):.3f}", mass_low=f"{sum(low):.3f}", M_A=f"{new[0]:.3f}", M_B=f"{new[1]:.3f}", M_C=f"{new[2]:.3f}", M_C_published=f"{s['old'][2]:.3f}", kinds="/".join(p[k]["kind"] for k in "ABC" if k in p), M_C_from=p["C"]["how"], v_rel=f"{s['v']:.4f}", v_esc_published=f"{s['ve']:.4f}", v_esc_better=f"{ln[0]:.4f}", v_a0_better=f"{ln[1]:.4f}",
                 ratio_published=f"{s['v'] / s['ve']:.3f}", ratio_better=f"{s['v'] / ln[0]:.3f}", group_better=a, group_low=b, group_with_flame=c, word="CHANGES" if a != s["group"] else "HOLDS" if a == b else "HOLDS NARROWLY", cm_published="", cm_better="", cm_ratio_better="")
        if s["B"]: v0, x0 = centre(G, s, s["old"]); v1, x1 = centre(G, s, new); l1 = limits(sum(new), x1); o.update(cm_published=word(v0, limits(sum(s["old"]), x0)), cm_better=word(v1, l1), cm_ratio_better=f"{v1 / l1[0]:.3f}")
        out.append(o)
    say = lambda q, k: ", ".join(f"{g} {sum(o[k] == g for o in q)}" for g in ("newtonian", "a0_line_only", "faster_than_both"))
    for tag in ("262 list", "98 list", "TEN1", "WBC18"):
        for w in ("new", "listed before"):
            for g in ("newtonian", "a0_line_only"):
                q = [o for o in out if o["sample"] == tag and o["status"] == w and o["group"] == g]
                if q: r = sorted(float(o["mass_better"]) / float(o["mass_published"]) for o in q); L.append(f"{tag}, {w}, {g}: {len(q)}; HOLDS {sum(o['word'] == 'HOLDS' for o in q)}, HOLDS NARROWLY {sum(o['word'] == 'HOLDS NARROWLY' for o in q)}, CHANGES {sum(o['word'] == 'CHANGES' for o in q)}; better masses: {say(q, 'group_better')}; low: {say(q, 'group_low')}; total mass better/published {r[0]:.2f} to {r[-1]:.2f}, median {st.median(r):.2f}" + ("" if tag == "98 list" else f"; centre of mass, published masses: {say(q, 'cm_published')}; better: {say(q, 'cm_better')}"))
    for o in out:
        if o["word"] == "CHANGES" or o["name"] in ("Bandit", "Smokey", "Crispy Chicken", "Fried Okra") or "evolved" in o["kinds"]: L.append(f"  {o['sample']} {o['status']} {o['name']} {o['dr4_source_id']}: {o['group']} -> {o['group_better']} ({o['word']}); speed/limit {o['ratio_published']} -> {o['ratio_better']}; mass {o['mass_published']} -> {o['mass_better']} (companion {o['M_C_published']} -> {o['M_C']}, {o['M_C_from']}); {o['kinds']}; centre of mass {o['cm_published'] or '-'} -> {o['cm_better'] or '-'} {o['cm_ratio_better']}")
    L.append("added afterwards, FLAME masses wherever they exist: " + "; ".join(f"{tag}, {w}, {g}: {say(q, 'group_with_flame')}" for tag in ("262 list", "98 list", "TEN1", "WBC18") for w in ("new", "listed before") for g in ("newtonian", "a0_line_only") for q in [[o for o in out if (o["sample"], o["status"], o["group"]) == (tag, w, g)]] if q))
    L.append("Information only: the published groups stay as defined; publishes nothing, adopts nothing; no gate word moves; kappa = 1/2 FITTED"); print("\n".join(L))
    open(os.path.join(HERE, "wms1.out" if SCALE == 1 else f"wms1_SCALE{SCALE:g}.out"), "w", encoding="utf-8").write("\n".join(L) + "\n")
    if SCALE == 1:
        r3 = lambda v: v if isinstance(v, str) else "" if math.isnan(v) else f"{v:.3f}"
        write("wms1_stars.csv", [{k: r3(v) for k, v in x.items()} for x in stars]); write("wms1_systems.csv", out)


if __name__ == "__main__": fetch() if sys.argv[1:2] == ["fetch"] else main()
