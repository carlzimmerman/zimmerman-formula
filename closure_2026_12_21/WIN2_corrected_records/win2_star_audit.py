#!/usr/bin/env python3
"""WIN2 audit of the two corrected star notes. Every number is counted again from the raw matching rows, with code that shares nothing with the builder
(win2_star_notes.py) or with the status table (win2_status.py), and then looked for in the note, the record description and the star lists.

Run through the record's own file (wbc14_v1_2_audit.py, wbc16_v1_1_audit.py), which writes its .out; with --mutate every counted number is shifted first, and
then every entry must fail.
"""
import csv, hashlib, io, json, math, os, re, subprocess, sys, zipfile
from collections import defaultdict
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, "..", "..")); RE = os.path.join(HERE, "catalogue_recheck")
W = os.path.join(ROOT, "closure_2026_12_18"); RV = os.path.join(ROOT, "closure_2026_12_20", "WBC17_rv_3d_check", "WBC17_rv.csv")
C = {"WBC14": dict(tag="262 list", dir="WBC14_v1_2", new="WBC14_new_v1_2.csv", old="WBC14_listed_before_v1_2.csv", zip="WBC14_v1_2_archive.zip", v="1.2", was="1.1", total=262, dep=25397900,
                   src="WBC14_wbc13_verification/WBC14_new_v1_1.csv", note="WBC14_wbc13_verification/note/NOTE.typ", ozip="WBC14_wbc13_verification/note/WBC14_archive_v1_1.zip", pre="version_1_1/", final="WBC14_wbc13_verification/WBC14_final.csv"),
     "WBC16": dict(tag="98 list", dir="WBC16_v1_1", new="WBC16_new_v1_1.csv", old="WBC16_listed_before_v1_1.csv", zip="WBC16_v1_1_archive.zip", v="1.1", was="1.0", total=98, dep=25400156,
                   src="WBC16_wbc15_verification/WBC16_new.csv", note="WBC16_wbc15_verification/note/NOTE.typ", ozip="WBC16_wbc15_verification/note/WBC16_archive.zip", pre="version_1_0/", final="WBC16_wbc15_verification/WBC16_final.csv")}
rows = lambda p: list(csv.DictReader(open(p, newline="", encoding="utf-8"))); raw = lambda p: open(p, "rb").read()


def verdicts(tag):
    """star -> publication -> 'V' (vetted) or 'C' (candidate only); rows that do not count are left out. Written from the rule in the note, not from win2_status.py."""
    out = defaultdict(lambda: defaultdict(set)); num = lambda pat, s: float(re.search(pat + r"=([-+.\deE]+)", s).group(1))
    for r in rows(os.path.join(RE, "win2_triples_hits.csv")):
        if r["list"] != tag or r["counts"] != "yes": continue
        if "all_r_chance" in r["file"]:
            if float(r["score"]) >= 0.1: out[r["dr4_source_id"]]["Shariat"].add("C")
        else: out[r["dr4_source_id"]]["Shariat"].add("V")
    for r in rows(os.path.join(RE, "win2_more_hits.csv")):
        if r["list"] != tag or r["same_star"] != "yes": continue
        for name in r["catalogue"].split(" + "): out[r["dr4_source_id"]]["Nagarajan" if name.startswith("Nagarajan") else name.replace(" et al.", "")].add(("V" if num(r"\bR", r["extra"]) < 0.1 else "C") if name.startswith("Nagarajan") else "C")
    for r in rows(os.path.join(RE, "win2_catalogue_hits.csv")):
        if r["list"] != tag or r["same_star"] != "yes" or r["partner"].startswith("none"): continue
        c, x, s = r["catalogue"], r["extra"], r["dr4_source_id"]
        if c[:2] == "Oh" or c.startswith("Jimenez"): continue
        if c.startswith("Kervella"):
            if num("Bnd", x) == 1: out[s]["Kervella"].add("V")
            elif num("TotSc", x) > 0: out[s]["Kervella"].add("C")
        elif c.startswith("Medan"):
            if num(r"\bC", x) < 0.00193: out[s]["Medan"].add("C")
        elif c.startswith("SUPERWIDE"): out[s]["SUPERWIDE"].add("C" if "unvetted" in c else "V")
        elif c.startswith("SLoWPoKES-II"): out[s]["SLoWPoKES-II"].add("C")
        elif c.startswith("El-Badry et al. 2021"): out[s]["El-Badry 2021"].add("V" if num(r"\bR", x) < 0.1 else "C")
        elif c.startswith("Andrews"): out[s]["Andrews"].add("V" if num(r"P\(powerlaw\)", x) > 0.9 else "C")
        else: out[s][c].add("V")
    return out


CITE = {"Shariat": "Shariat, El-Badry & Naoz 2025", "SUPERWIDE": "SUPERWIDE:", "Zavada & Piska 2021": "Zavada & Píška 2021", "Zavada & Piska 2020": "Zavada & Píška 2020", "Kervella": "Kervella, Arenou", "Andrews": "Andrews, Chanamé", "El-Badry 2021": "El-Badry, Rix & Heintz 2021",
        "SLoWPoKES-II": "SLoWPoKES-II:", "Nagarajan": "Nagarajan & El-Badry 2024", "Medan": "Medan & Lépine 2023", "Tian et al. 2020": "Tian et al. 2020", "El-Badry & Rix 2018": "El-Badry & Rix 2018", "Multiple Star Catalog, Tokovinin (Dec 2023)": "Multiple Star Catalog:"}


def run(REC):
    MUT = "--mutate" in sys.argv; c = C[REC]; D = os.path.join(HERE, c["dir"]); p = lambda f: os.path.join(D, f); N = lambda x: x + (1 if MUT else 0); two = REC == "WBC14"
    note = open(p("NOTE.typ"), encoding="utf-8").read(); flat = " ".join(note.split()); meta = json.load(open(p("zenodo.json"), encoding="utf-8")); desc = " ".join(meta["metadata"]["description"].split()); title = meta["metadata"]["title"]
    pub = rows(os.path.join(W, c["src"])); byid = {r["third_sid"]: r for r in pub}; new, old = rows(p(c["new"])), rows(p(c["old"])); V = verdicts(c["tag"]); newt = lambda s: byid[s]["tier"] != "framework_only"
    listed = {s for s in byid if V.get(s)}; vet = {s for s in listed if any("V" in g for g in V[s].values())}; can = listed - vet; free = set(byid) - listed
    k = lambda S: (len(S), sum(map(newt, S)), len(S) - sum(map(newt, S)))
    # clusters, straight from the membership rows; velocities; SIMBAD; identifiers; brightness
    clu = {r["dr4_source_id"] for r in rows(os.path.join(RE, "win2_clusters.csv")) if r["list"] == c["tag"] and "yes" in (r["companion_is_member"], r["host_is_member"])} & free
    rv = {r["third_sid"]: r["cls"] for r in rows(RV)}; tested = {s for s in byid if rv[s] in ("COMOVING_3D", "BOUND_3D_N", "NOT_BOUND_3D")}; good = {s for s in tested if rv[s] != "NOT_BOUND_3D"}
    chain = defaultdict(list)
    for r in rows(os.path.join(RE, "win2_id_chain.csv")):
        if r["dr3_source_id"]: chain[r["dr4_source_id"]].append((float(r["d43_mas"]), float(r["d32_mas"] or 9e9), r["dr3_source_id"], r["dr2_source_id"]))
    first = {s: min(chain[s], key=lambda q: q[0]) for s in byid}; d3 = sum(first[s][2] != s for s in byid); d2 = sum(first[s][3] not in ("", s) for s in byid)
    star = {r["source_id"]: r for r in rows(os.path.join(RE, "win2_star_values.csv"))}; G = lambda s: float(star[s]["G"] or "nan")
    def bright(r):
        h = [x for x in (G(r["sid_A"]), G(r["sid_B"] or r["sid_A"])) if x == x]; return bool(h) and G(r["third_sid"]) < min(h)
    looked = {s for s in listed if any(q in V[s] for q in ("Tian et al. 2020", "El-Badry & Rix 2018", "El-Badry 2021", "Moschella et al. 2022")) or "V" in V[s].get("SUPERWIDE", ())}   # in a catalogue the earlier version had searched
    sep3 = {r["dr4_source_id"]: r["separate_in_dr3"] for r in rows(os.path.join(RE, "win2_status.csv"))}; F = [byid[s] for s in free]; f = lambda r, q: float(r[q]); nl = len(re.search(r"None of the \d+ is counted from the other \d+: (.*?)\. Oh et al\.", flat).group(1).split("; ")) + note.split("table.header([*list*]")[1].split("), caption:")[0].count("\n  [")
    small = ["none", "one", "two", "three", "four", "five", "six", "seven", "eight", "nine"]; w = lambda x: small[x] if x < 10 else str(x); com = lambda x: f"{x:,.0f}"; rng = lambda q, fm: f"{fm.format(min(f(r, q) for r in F) + (3 if MUT else 0))} to {fm.format(max(f(r, q) for r in F) + (3 if MUT else 0))}"
    (n, nN, nF), (m, _, _), (v, vN, vF), (u, uN, uF) = k(free), k(listed), k(vet), k(can); tot, tN, tF = k(set(byid))
    E = [("title", f"{N(n)} uncatalogued co-moving companions", title), ("title in the note", f"[{N(n)} uncatalogued co-moving companions", flat), ("abstract: listed before", f"{N(m)} of the {tot} had been listed before", flat), ("abstract: vetted", f"{N(v)} are in a catalogue that vetted the system", flat),
         ("abstract: candidates", f"and {N(u)} more are only in lists of unvetted or candidate systems", flat), ("abstract: new", f"*{N(n)} companions are in none of the {nl} lists", flat), ("abstract: tiers", f"{N(nN)} are bound in projection by the Newtonian escape speed, and {N(nF)} only by the higher escape speed", flat),
         ("abstract: clusters", f"In {N(len(clu))} of the {n} systems the companion or its host is a listed member of a star cluster", flat), ("table: new", f"[*{N(n)}*], [*{N(nN)}*], [*{N(nF)}*]", flat), ("table: candidate", f"[{N(u)}], [{N(uN)}], [{N(uF)}]", flat), ("table: vetted", f"[{N(v)}], [{N(vN)}], [{N(vF)}]", flat),
         ("table: total", f"[total], [{N(tot)}], [{N(tN)}], [{N(tF)}]", flat), ("identifiers", f"{N(d2)} of the {tot} companions have another identifier in DR2, and {N(d3)} in DR3. This hid {w(N(len(looked)))} repeats", flat), ("lists not searched", f"The other {N(m - len(looked))} repeats are only in lists that we had not searched", flat),
         ("brighter than their hosts", f"{N(sum(map(bright, pub)))} of the {tot} companions are brighter than their hosts", flat), ("checks: listed before", f"listed before in at least one of the {nl} lists], [{N(m)}]", flat), ("checks: left", f"[*in none of them*], [*{N(n)}*]", flat),
         ("SIMBAD", f"{N(sum(not byid[s]['simbad_id'] for s in free))} of the {n} have no SIMBAD object within 3″; {N(sum(bool(byid[s]['simbad_id']) for s in free))} have one", flat), ("velocities: all", f"in {N(len(tested))} of the {tot} systems, and the two agree in " + ("all of these" if len(good) == len(tested) else f"{N(len(good))} of these"), flat),
         ("velocities: new", f"Among the {n} new companions it is {N(len(good & free))} of {N(len(tested & free))}.", flat), ("range of G", "have G = " + rng("G", "{:.1f}"), flat), ("range of separation", f"lie {rng('th_min', '{:.1f}')}″ (" + com(min(f(r, "sep_AU") for r in F) + (3 if MUT else 0)), flat),
         ("cluster limit", f"In {N(len(clu))} of the {n} systems the companion or its host is a listed member of a star cluster or moving group (Hunt & Reffert 2024", flat), ("a0 limit", f"The {N(nF)} companions bound only on the a#sub[0] line depend", flat), ("appendix A", f"Appendix A: the {N(n)} companions in none of the lists checked", flat), ("appendix B", f"Appendix B: the {N(m)} companions listed before", flat),
         ("description: listed", f"{N(m)} of them had been listed before", desc), ("description: new", f"<b>{N(n)} are in none of them</b> ({N(nN)} Newtonian-bound in projection, {N(nF)} only on the a0 line)", desc), ("description: vetted", f"{N(v)} are in a catalogue that vetted the system, {N(u)} only in lists", desc)]
    # the lists read in part, from the raw rows and the published positions; the second code's stars, from its own table with the counting rule of this list
    mo = open(os.path.join(RE, "win2_more.out")).read(); cnt = {q: int(re.search(re.escape(q) + r" (\d+)", mo[mo.index("by source digit"):]).group(1)) for q in ("Zavada & Piska 2021", "Zavada & Piska 2020", "Sapozhnikov et al. 2020")}
    rc = list(map(int, re.search(r"pairs of 2020: (\d+); in the merged list (\d+); left out (\d+); with a known rival (\d+); without (\d+), of which in the range of a list read in part (\d+); pairs kept: in that range (\d+) of (\d+)", open(os.path.join(RE, "win2_merged_gap_recount.out")).read()).groups()))   # the count by another route
    lat = lambda r: math.degrees(math.asin(math.cos(math.radians(27.12825)) * math.cos(math.radians(f(r, "dec"))) * math.cos(math.radians(f(r, "ra") - 192.85948)) + math.sin(math.radians(27.12825)) * math.sin(math.radians(f(r, "dec")))))
    reach = sum(abs(lat(r)) > 25 and f(r, "th_min") <= 15 for r in F)
    second = {r["dr4_id_C"] for r in rows(os.path.join(ROOT, "closure_2026_12_21/WBC18_remaining_companions/WBC18_published_lists_hits.csv")) if r["list"] == ("262" if two else "98") and (r["catalogue"].startswith("Zavada") or (float(re.search(r"factor ([\d.eE+-]+)", r["note"])[1]) < 0.00193 if r["catalogue"].startswith("Medan") else
              r["counted"] == "yes" or (r["catalogue"].startswith("Kervella") and float((re.search(r"score ([\d.]+)", r["note"]) or [0, "0"])[1]) > 0)))}
    E += [("lists read in part: Sapozhnikov", f"It has {com(cnt['Sapozhnikov et al. 2020'] + (1 if MUT else 0))} of the 10,358 pairs of Sapozhnikov et al. 2020", flat), ("lists read in part: 2021", f"It has {com(cnt['Zavada & Piska 2021'] + (1 if MUT else 0))} of the 900,842 pairs of Zavada & Píška 2021", flat), ("lists read in part: companions in reach", f"; {w(N(reach))} of the {n} companions are in that range", flat),
          ("lists read in part: the pairs of 2020 left out", f"of the {com(80560 - cnt['Zavada & Piska 2020'] + (1 if MUT else 0))} that it leaves out, {com(N(rc[3]))} have such a partner in the lists at hand", flat), ("lists read in part: the rest of them", f"and the other {com(N(rc[5]))} all lie in the range of the two lists read in part, against {N(round(100 * rc[6] / rc[7]))} % of the pairs that it keeps", flat), ("the second code", f"searched 28 of the 29 lists and finds the same {N(len(second & set(listed)))} stars and no others", flat)]
    if two:   # dropped as not detected in Pan-STARRS: from the published verdicts and the renewed look-ups of lane WBC18 (VizieR); the note's own came from the survey's archive
        drop = [r["third_sid"] for r in rows(os.path.join(W, "WBC14_wbc13_verification/WBC14_final.csv")) if r["fail"] == "PS1 NO_DETECTION"]; viz = {r["third_sid"]: r["status"] for r in rows(os.path.join(ROOT, "closure_2026_12_21/WBC18_remaining_companions/WBC18_ps1_control.csv"))}; tn = {10: "ten", 11: "eleven"}; bk = tn[N(sum(viz[s] == "CONSISTENT" for s in drop))]
        E += [("Pan-STARRS: removed by mistake", f"Of the {N(len(drop))} companions removed as not detected, {bk} were removed by mistake", flat), ("Pan-STARRS: the table", f"[16 inconsistent, {N(len(drop))} not detected, {bk} of these by mistake (see below)]", flat), ("Pan-STARRS: the correction", f"leaves out {bk} companions because a look-up in Pan-STARRS had failed (Section 3)", flat), ("description: left out by mistake", f"also left out {bk} companions by mistake, because a look-up in Pan-STARRS had failed", desc)]
    if two: E += [("not separate in DR3", f"For {N(sum(sep3[s] == 'no' for s in free))} of the {n}, Gaia DR3 does not separate all three stars", flat)]
    by = defaultdict(lambda: [0, 0])
    for s in listed:
        for q, g in V[s].items(): by[q]["V" not in g] += 1
    for q, (a, b) in sorted(by.items()): line = next((x for x in note.split("\n") if x.strip().startswith("[" + CITE[q])), ""); E.append((f"table 1: {q}", f"[{N(a)}], [{N(b)}]", line))
    # the host stars' own motion, again from the values the other lane downloaded (262 list) and from the acceleration solutions (98 list)
    if two:
        g4 = {r["source_id"]: r for r in rows(os.path.join(ROOT, "closure_2026_12_21/WBC18_remaining_companions/WBC18_gaia_dr4.csv"))}; ms = {r["third_sid"]: r for r in rows(os.path.join(W, "WBC14_wbc13_verification/WBC14_masses.csv"))}; own = {}
        for r in pub:
            a, b, q = g4[r["sid_A"]], g4[r["sid_B"]], g4[r["third_sid"]]; mA, mB, mC = (f(ms[r["third_sid"]], x) for x in ("M_A", "M_B", "M_C")); mt = mA + mB + mC; mix = lambda x: (mA * f(a, x) + mB * f(b, x)) / (mA + mB) - f(q, x); pc = f(r, "sep_AU") / f(r, "th_min")
            v1 = 0.00474047 * pc * math.hypot(mix("pmra"), mix("pmdec")); au = pc * 3600 * math.hypot(mix("ra") * math.cos(math.radians(f(q, "dec"))), mix("dec")); lN = 42.1 * (mt / au) ** 0.5; acc = 39.478 * mt / au ** 2 * 1.495978707e11 / 3.15576e7 ** 2
            own[r["third_sid"]] = (v1, lN, "newtonian_bound" if v1 < lN else "a0_line_only" if v1 < 2 ** 0.5 * 29.7847 * (mt / au) ** 0.5 * (1 + 9.36e-11 / acc) ** 0.25 else "neither")
        t3 = lambda S: [sum(own[s][2] == x for s in S) for x in ("newtonian_bound", "a0_line_only", "neither")]; hA, hN = t3([s for s in free if not newt(s)]), t3([s for s in free if newt(s)])
        E += [("centre of mass, a0 group", f"{N(hA[0])} of the {nF} companions of the a#sub[0] group are ordinary Newtonian companions, {N(hA[1])} stay between the two limits and {N(hA[2])} exceed both", flat), ("centre of mass, Newtonian group", f"Of the {nN} in the Newtonian group, {N(hN[0])} stay below the limit, {N(hN[1])} fall between the two and {N(hN[2])} exceed both", flat)]
        motion = all(abs(f(r, "v_rel_centre_of_mass") - own[r["third_sid"]][0]) < 2e-3 and abs(f(r, "v_esc_centre_of_mass") - own[r["third_sid"]][1]) < 2e-3 and r["group_centre_of_mass"] == own[r["third_sid"]][2] for r in new + old)
    else:
        hosts = {r["source_id"]: (f(r, "acceleration_ra") ** 2 + f(r, "acceleration_dec") ** 2) ** 0.5 * 5.5 * 4.74047 / f(r, "parallax") for r in rows(os.path.join(RE, "win2_host_acceleration.csv"))}; al = sorted(hosts[h] for h in {r["sid_A"] for r in pub}); a0 = [byid[s] for s in free if not newt(s)]; ah = sorted(hosts[r["sid_A"]] for r in a0); up = 3 if MUT else 0
        E += [("host velocities, all", f"the velocity of the {N(len(al))} hosts on the sky changed by {al[0] + up:.2f} to {al[-1] + up:.1f} km/s (median {al[len(al) // 2] + up:.1f}) in the 5.5 years", flat), ("host velocities, a0 group", f"exceed the Newtonian limit by at most {max(f(r, 'v_rel') - f(r, 'v_esc') for r in a0) + up:.2f} km/s, while the velocities of their hosts changed by {ah[0] + up:.1f} to {ah[-1] + up:.1f} km/s", flat)]
        motion = len(al) % 2 == 1 and all(abs(f(r, "host_velocity_change_5_5yr") - hosts[r["sid_A"]]) < 2e-3 for r in new + old)
    # the four examples, sorted again from the published values
    ex = sorted((r for r in F if newt(r["third_sid"]) and r["third_sid"] not in clu), key=lambda r: r["third_sid"]); pick, used = [], set()
    for lab, key in (("brightest", lambda r: f(r, "G")), ("nearest", lambda r: 1 / f(r, "plx")), ("widest", lambda r: -f(r, "sep_AU")), ("most tightly bound", lambda r: f(r, "v_rel") / f(r, "v_esc"))): r = min((r for r in ex if r["third_sid"] not in used), key=key); used.add(r["third_sid"]); pick.append((lab, r))
    E += [(f"example: {lab}", f"[{lab}], " + (f"[{r['name']}], " if two else "") + f"[{r['third_sid']}], [{f(r, 'G') + (1 if MUT else 0):.2f}], [{1000 / f(r, 'plx') + (1 if MUT else 0):.0f}], [{f(r, 'th_min'):.2f}], [{com(f(r, 'sep_AU'))}], [{f(r, 'v_rel') / f(r, 'v_esc'):.3f}]", flat) for lab, r in pick]
    E += [("examples drawn from", f"Four of the {N(len(ex))} that are Newtonian-bound and not in a listed cluster", flat)]
    # ---- further checks (not numbers of the text)
    onote = open(os.path.join(W, c["note"]), encoding="utf-8").read(); part = lambda t, a, b: " ".join(t[t.index("\n= " + a):t.index("\n= " + b)].split()); z = zipfile.ZipFile(io.BytesIO(raw(p(c["zip"])))); oz = zipfile.ZipFile(io.BytesIO(raw(os.path.join(W, c["ozip"])))); names = z.namelist()
    dig = lambda s: s == "" or s.isdigit(); tab = list(csv.reader(open(p("table_new.csv"), encoding="utf-8"))); o = 1 if two else 0; idcol = [r[o] for r in tab]; fin = {r["third_sid"] for r in rows(os.path.join(W, c["final"]))}
    def same(r):
        q = byid[r["third_sid"]]; return all(r[a] == q[a] for a in r if a in q and a not in ("tier", "dr3_source_id", "sid_B")) and r["sid_B"] in (q["sid_B"], "") and (r["tier"] == "newtonian_bound") == newt(r["third_sid"]) and r["dr3_source_id"] == first[r["third_sid"]][2] and r["dr2_source_id"] == first[r["third_sid"]][3]
    def line(r):
        q = byid[r[o]]; return r[-9:-1] == [q["sid_A"], f"{f(q, 'ra'):.5f}", f"{f(q, 'dec'):.5f}", f"{f(q, 'G'):.2f}", f"{f(q, 'plx'):.3f}", f"{f(q, 'th_min'):.2f}", f"{f(q, 'sep_AU'):.0f}", f"{f(q, 'v_ratio'):.2f}"] and r[-1] == ("N" if newt(r[o]) else "a0") + (" c" if r[o] in clu else "") and (not two or r[0] == q["name"])
    tv, tc = (list(csv.reader(open(p(x), encoding="utf-8"))) for x in ("table_vetted.csv", "table_candidate.csv")); decoy = lambda t: " ".join(t[t.index("*Decoy control.*"):t.index("*Mismatches.*") if "*Mismatches.*" in t else t.index("*SIMBAD.*")].split()); mism = lambda t: " ".join(t[t.index("*Mismatches.*"):t.index("*SIMBAD.*")].split()); figs = [x for x in names if x.startswith("figures/")]
    text = "".join(z.read(x).decode("utf-8", "replace") for x in names if x.endswith((".py", ".csv", ".out", ".md", ".typ", ".txt", ".json"))); pdf = subprocess.run(["pdftotext", "-layout", p("NOTE.pdf"), "-"], capture_output=True, text=True).stdout; pflat = " ".join(pdf.split()); mine = note + desc + title
    ratio = max(abs(f(r, "v_rel") / f(r, "v_esc") - f(r, "v_ratio")) for r in pub)
    X = [(f"the published list has {c['total']} stars, each once, and the two new lists split it without overlap", len(pub) == len(byid) == c["total"] and {r["third_sid"] for r in new} == free and {r["third_sid"] for r in old} == listed and len(new) + len(old) == c["total"]),
         ("vetted and candidate as counted here", all((r["status"] == "vetted") == (r["third_sid"] in vet) for r in old)), ("every value of both lists is the published one, and the DR3 and DR2 identifiers are those of the chain", all(map(same, new + old))),
         ("all identifiers are whole numbers written as text", all(dig(r[q]) for r in new + old for q in ("third_sid", "sid_A", "sid_B", "dr3_source_id", "dr2_source_id"))), ("the host-motion columns of both lists as computed here", motion), ("the abstract points to the right section for the limits", re.findall(r"^= (.*)$", note, re.M)[4] == "Limits" and "no evidence for that law (Section 5)" in flat and "no evidence for that law" in desc), ("the tier follows from the speeds", all((f(r, "v_rel") < f(r, "v_esc")) == newt(r["third_sid"]) for r in pub) and ratio < 1e-6),
         ("appendix A: every row again from the published values, sorted by right ascension", set(idcol) == free and len(idcol) == n and all(map(line, tab)) and [float(r[o + 2]) for r in tab] == sorted(float(r[o + 2]) for r in tab)), ("appendix B: the right stars in both parts", {r[o] for r in tv} == vet and {r[o] for r in tc} == can and len(tv) == v and len(tc) == u),
         ("appendix B names every publication that counts", all(all(CITE[q].split(",")[0].split(":")[0].split(" 20")[0].split(" & ")[0] in r[-1] for q in V[r[o]]) for r in tv + tc)), ("the section on the search is word for word that of the earlier version", part(note, "Search", "Checks") == part(onote, "Search", "Checks")),
         ("the decoy paragraph too, and nothing is lost from the paragraph on mismatches", len(decoy(onote)) > 200 and decoy(note) == decoy(onote) and ("*Mismatches.*" in note) == ("*Mismatches.*" in onote) and ("*Mismatches.*" not in onote or mism(note).startswith(mism(onote)))), ("both lists and the note in the archive are the files beside it", all(z.read(x) == raw(p(x)) for x in (c["new"], c["old"])) and z.read("note/NOTE.typ") == raw(p("NOTE.typ"))),
         ("one figure in the archive for each new star and none else", len(figs) == n and {re.search(r"gaia-dr4-(\d+)\.jpg", x).group(1) for x in figs} == free), ("the archive holds every file of the earlier archive except its star figures, unchanged", all(z.read(c["pre"] + x) == oz.read(x) for x in oz.namelist() if not x.startswith("figures/"))),
         ("the pairs of 2020 left out: the separate count adds up, and its control finds no rival", rc[0] == 80560 and rc[1] == rc[7] == cnt["Zavada & Piska 2020"] and rc[2] == rc[0] - rc[1] == rc[3] + rc[4] and rc[4] == rc[5] and "with a known rival 0;" in open(os.path.join(RE, "win2_merged_gap_recount_SHIFT.out")).read()),
         ("the second code has exactly the stars called listed here", second == set(listed)),
         ("the archive holds the recheck as it is on disk", all(z.read("catalogue_recheck/" + x) == raw(os.path.join(RE, x)) for x in os.listdir(RE) if x.endswith((".py", ".csv", ".out")))), ("the four example figures belong to the four examples", all(sum(r["third_sid"] in x for x in os.listdir(D)) == 1 for _, r in pick) and sum(x.endswith(".jpg") for x in os.listdir(D)) == 4),
         ("the controls came out as the note says", "found again 14\n" in open(os.path.join(RE, "win2_catalogues.out")).read() and "found again 0;" in open(os.path.join(RE, "win2_catalogues_DR4ONLY.out")).read() and all(" 0 in any of these" in x for q in ("win2_catalogues", "win2_more") for x in open(os.path.join(RE, q + "_SHIFT60.out")).read().split("\n") if "in any of these" in x)),
         ("no entry of the Washington catalogue fits, and its control recovers 25 of 25 both ways", len(rows(os.path.join(RE, "win2_wds.csv"))) == 0 and re.search(r"control: 25 candidates.*'host-C': 25.*'C-host': 25", open(os.path.join(RE, "win2_wds_CONTROL.out")).read(), re.S) is not None and "recovers the 25 pairs" in flat),
         ("every companion passed the earlier version's checks", set(byid) <= fin), ("the PDF is this note", all(x in pflat for x in (f"{n} uncatalogued", f"Correction to version {c['was']}", f"version {c['v']}", f"Appendix A: the {n} companions"))), ("metadata: related records", [x["identifier"].split(".")[-1] for x in meta["metadata"]["related_identifiers"]] == (["25311993"] if two else ["25392990"])), ("metadata: version, deposition, licence, no older claim", meta["metadata"]["version"] == c["v"] and f"NEW VERSION of deposition {c['dep']}" in meta["built_from"]["record"] and meta["metadata"]["license"] == "cc-by-4.0" and meta["built_from"]["deposited"] is False and "discovery" not in meta["metadata"]["keywords"]),
         ("no home path, repository URL, scratch path or address in the text files", not any(q in text + mine + pdf for q in ("/" + "Users/", "/private" + "/tmp", "github" + ".com/carl", "@" + "gmail"))), ("the note never says discovered, first or proven, and no retired word", not re.search(r"\b(discover(ed|y of)|first (ever|known)|prove[ns]?|" + "own" + "er)\\b", mine))]
    if two:
        mast = {r["dr4_source_id"]: r["now"] for r in rows(os.path.join(RE, "win2_ps1_recheck.csv")) if r["list"] == "262 list"}; both = set(mast) & set(viz)
        X.append(("both Pan-STARRS archives give the same verdict for every star asked twice, and none of the dropped stars is in either list", len(both) >= 20 and all(mast[s] == viz[s] for s in both) and set(drop) <= both and not set(drop) & set(byid) and re.findall(r"^= (.*)$", note, re.M)[2] == "Checks"))
    if two: names4 = {r["name"]: r["third_sid"] for r in pub if not r["name"].startswith("Zimmerman")}; X.append(("none of the four nicknamed stars is in the new list, and the note says so", len(names4) == 4 and not set(names4.values()) & free and "None of the four nicknamed companions is new" in flat))
    out = [f"{'pass' if q in t else 'FAIL'}  {a}: {q}" for a, q, t in E]; ok = sum(q in t for _, q, t in E); bad = [a for a, g in X if not g]
    if MUT: last = f"MUTATE: {len(E) - ok} of {len(E)} entries fail (every one must)"; code = int(ok != 0)
    else: out += [f"{'pass' if g else 'FAIL'}  extra: {a}" for a, g in X]; last = f"AUDIT: {ok} of {len(E)} entries pass; extra checks failed: {len(bad)} of {len(X)}"; code = int(ok != len(E) or bool(bad))
    stem = {"WBC14": "wbc14_v1_2_audit", "WBC16": "wbc16_v1_1_audit"}[REC]
    print("\n".join(out + [last])); open(p(stem + ("_MUTATE" if MUT else "") + ".out"), "w", encoding="utf-8").write("\n".join(out + [last]) + "\n"); sys.exit(code)
