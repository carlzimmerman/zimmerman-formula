#!/usr/bin/env python3
"""SKD1: build corrected versions of our six live Skydex pages. Sends nothing.

Why: the pages say that none of our companions was in a published catalogue. 134 of the 262 and 56 of the 98 were (records 10.5281/zenodo.25525206
and 10.5281/zenodo.25525251), among them all four nicknamed stars; and the mass of "Bandit" was too high (lane WMS1).

python3 -I skd1_pages.py build LIVE_COPY OUT     LIVE_COPY: a copy of the public Skydex repository (only read). OUT: a copy to write the changed files into.
                                                 pages/ in this folder gets the same texts with the discoverer's account name left out.
python3 -I skd1_pages.py check LIVE_COPY OUT     tests the pages in OUT, then runs the same tests on the live pages, which must fail
Every number in the texts comes from the tables of WIN2 (the corrected records) and WMS1 (better masses).
"""
import csv, math, os, re, statistics as st, sys

HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, "..", "..")); WIN2 = os.path.join(ROOT, "closure_2026_12_21/WIN2_corrected_records"); WMS1 = os.path.join(ROOT, "closure_2026_12_22/WMS1_star_masses/wms1_systems.csv")
DATE = "2026-12-22"; B262, B98 = "gaia-dr4-304-uncatalogued-companions-resolved-binaries", "gaia-dr4-98-uncatalogued-companions-acceleration-solution-stars"
CFG = {B262: dict(tag="262 list", doi="10.5281/zenodo.25525206", ver="1.2", old="10.5281/zenodo.25397900", new="WBC14_v1_2/WBC14_new_v1_2.csv", listed="WBC14_v1_2/WBC14_listed_before_v1_2.csv", ov="WBC14_v1_2/WBC14_overview_v1_2.png", idcol="third_sid"),
       B98: dict(tag="98 list", doi="10.5281/zenodo.25525251", ver="1.1", old="10.5281/zenodo.25400156", new="WBC16_v1_1/WBC16_new_v1_1.csv", listed="WBC16_v1_1/WBC16_listed_before_v1_1.csv", ov="WBC16_v1_1/WBC16_overview_v1_1.png", idcol="gaia_dr4_companion")}
STAR = {"Bandit": "bandit-gaia-dr4-1533758183184133120", "Smokey": "smokey-gaia-dr4-1582967856877986048", "Fried Okra": "fried-okra-gaia-dr4-1837130449376223232", "Crispy Chicken": "crispy-chicken-gaia-dr4-3966667043935767168"}
LISTS = ["Shariat et al. 2025", "SUPERWIDE (vetted and unvetted)", "Zavada & Piska 2020", "Zavada & Piska 2021", "El-Badry et al. 2021", "Tian et al. 2020", "El-Badry & Rix 2018", "Kervella et al. 2022", "Nagarajan & El-Badry 2024", "Multiple Star Catalog", "Andrews et al. 2017",
         "Sapozhnikov et al. 2020", "Jimenez-Esteban et al. 2019", "Oh et al. 2017", "Moschella et al. 2022", "NESSI", "Gaia nearby-star catalogue", "Heintz et al. 2022", "Gonzalez-Payo et al. 2023", "Tokovinin 2022", "SLoWPoKES-II", "SLoWPoKES", "GAMBLES", "Deacon et al. 2014", "Medan & Lepine 2023", "CCDM", "Mugrauer 2019", "Mugrauer & Michel 2020", "Mugrauer & Michel 2021"]
assert len(LISTS) == 29
INK, MUTED, GRID, BLUE, ORANGE, GREY = "#191919", "#666666", "#e3e3e3", "#257de0", "#f47230", "#a8a8a8"; A0, GSI, MSUN, AU = 9.36e-11, 6.67430e-11, 1.98892e30, 1.495978707e11
rd = lambda p: list(csv.DictReader(open(p, newline="", encoding="utf-8"))); F = lambda r, k: float(r[k]); com = lambda x: f"{x:,.0f}"
read = lambda p: open(p, encoding="utf-8").read()


def write(p, t):
    os.makedirs(os.path.dirname(p), exist_ok=True); open(p, "w", encoding="utf-8").write(t)


# ---- small editors: each must find its place exactly once
def once(t, a, b):
    assert t.count(a) == 1, (t.count(a), a[:120]); return t.replace(a, b)


def field(t, key, val, quote=True):
    assert '"' not in val, val; n = re.findall(rf"(?m)^{re.escape(key)}: .*$", t); assert len(n) == 1, (key, len(n)); return t.replace(n[0], f'{key}: "{val}"' if quote else f"{key}: {val}")


def row(t, label, val, new_label=None, after=None):   # after: also add these (label, value) rows
    assert '"' not in val; m = re.findall(rf'(?m)^  - label: {re.escape(label)}\n    value: ".*"$', t); assert len(m) == 1, (label, len(m))
    return t.replace(m[0], f'  - label: {new_label or label}\n    value: "{val}"' + "".join(f'\n  - label: {a}\n    value: "{b}"' for a, b in (after or [])))


def section(t, name, text):
    m = re.search(rf"(?ms)^## {re.escape(name)}\n(.*?)(?=^## |\Z)", t); assert m, name; return t[:m.start(1)] + text.strip() + "\n" + ("\n" if t[m.end(1):] else "") + t[m.end(1):]


def correct(t, lines):
    assert t.count("## Corrections\n") == 1; return t.rstrip("\n") + "\n" + "".join(f"- {DATE}: {x}\n" for x in lines)


# ---- tables
def tables(bid):
    c = CFG[bid]; W = {r["dr4_source_id"]: r for r in rd(WMS1) if r["sample"] == c["tag"]}; N, L = rd(os.path.join(WIN2, c["new"])), rd(os.path.join(WIN2, c["listed"]))
    for r in N: r["status"] = "new"
    for r in N + L: r["w"] = W[r["third_sid"]]
    assert len(W) == len(N) + len(L); return N, L


tier = lambda q, t: [r for r in q if r["tier"] == t]
NB, FW = "newtonian_bound", "a0_line_only"; GB = {"newtonian": NB, "a0_line_only": FW, "faster_than_both": "faster_than_both"}
SAY = {"new": "new", "vetted": "listed before, vetted catalogue", "candidate": "listed before, candidate lists only"}


def catalog(bid, live):   # the live rows as they are, new columns behind them
    c = CFG[bid]; R = list(csv.reader(open(os.path.join(live, "findings/code", bid, "catalog.csv"), newline="", encoding="utf-8"))); N, L = tables(bid); T = {r["third_sid"]: r for r in N + L}; k = R[0].index(c["idcol"]); extra = ["status", "listed_in", "cluster_or_moving_group"] + (["tier_centre_of_mass"] if bid == B262 else ["host_velocity_change_5_5yr"]) + ["v_ratio_better_masses", "tier_better_masses"]
    out = [R[0] + extra]
    for q in R[1:]:
        r = T.pop(q[k]); out.append(q + [SAY[r["status"]], r.get("listed_in", ""), r["cluster_or_moving_group"], r["group_centre_of_mass"] if bid == B262 else r["host_velocity_change_5_5yr"], r["w"]["ratio_better"], GB[r["w"]["group_better"]]])
    assert not T; return out


def points(q): return "\n".join(f"      - [{F(r, 'sep_AU'):.0f}, {F(r, 'v_ratio'):.4f}]" for r in q)


def plot(t, series):   # new series block
    m = re.search(r"(?ms)^    series:\n.*?(?=^reproduce:)", t); assert m
    return t[:m.start()] + "    series:\n" + "".join(f"    - label: {l}\n      color: '{c}'\n      style: points\n      points:\n{points(q)}\n" for l, c, q in series) + t[m.end():]


def batch(bid, live):
    c = CFG[bid]; t = read(os.path.join(live, "findings", bid + ".md")); N, L = tables(bid); n, m, tot = len(N), len(L), len(N) + len(L); nN, nF = len(tier(N, NB)), len(tier(N, FW)); V, C = [r for r in L if r["status"] == "vetted"], [r for r in L if r["status"] == "candidate"]; two = bid == B262
    leave = [r for r in N if r["w"]["word"] == "CHANGES"]; toF, toO = sum(r["w"]["group_better"] == "a0_line_only" for r in leave), sum(r["w"]["group_better"] == "faster_than_both" for r in leave); assert all(r["tier"] == NB for r in leave); cl = sum(bool(r["cluster_or_moving_group"]) for r in N)
    host = "Gaia DR4 resolved binaries" if two else "Gaia DR4 stars with astrometric acceleration solutions"
    t = field(t, "name", f"{n} Uncatalogued Gaia DR4 Wide-Binary Companions" if two else f"{n} Uncatalogued Companions of Gaia DR4 Accelerating Stars"); t = field(t, "batch_count", str(n), False)
    t = field(t, "short_description", f"{n} uncatalogued stars moving with Gaia DR4 binaries, and {m} that older lists already had" if two else f"{n} uncatalogued stars moving with Gaia DR4 stars that wobble, and {m} that older lists already had")
    t = field(t, "claim", (f"Gaia DR4 astrometry shows {tot} co-moving third stars of Gaia DR4 resolved binaries. " if two else f"Gaia DR4 astrometry shows {tot} co-moving wide companions of Gaia DR4 stars with astrometric acceleration solutions (each host already has an unseen close companion). ") +
              f"{n} of them are in none of the 29 lists of double and multiple stars now checked. The other {m} had been listed before; the earlier claim that all {tot} were uncatalogued is withdrawn. A proper-motion decoy test in the same " + ("fields gives a mean of 0.125 chance co-movers against 378 real ones." if two else "115 fields gives a mean of 0 chance co-movers against 124 real ones."))
    med = lambda k: st.median(F(r, k) for r in N); lo = lambda k: min(F(r, k) for r in N); hi = lambda k: max(F(r, k) for r in N); br = min(N, key=lambda r: F(r, "G"))
    t = row(t, "new companions", f"{n} ({nN} Newtonian-bound, {nF} bound only on the a0 line)", after=[("listed before", f"{m} ({len(V)} in vetted catalogues, {len(C)} only as unvetted candidates)")])
    t = row(t, "candidates checked", f"354 (18 in WDS, 1 on Skydex, 3 not recovered, 28 failed Pan-STARRS, 42 failed the parallax check, {m} listed before)" if two else f"118 (5 parallax, 7 in WDS, 1 SIMBAD double star, 1 already on Skydex, 6 failed Pan-STARRS, {m} listed before)"); assert (354 - 18 - 1 - 3 - 28 - 42 if two else 118 - 5 - 7 - 1 - 1 - 6) - m == n
    t = row(t, "magnitude range", f"G {lo('G'):.1f} - {hi('G'):.1f} (median {med('G'):.1f})", "magnitude range of the new ones"); t = row(t, "projected separation", f"{com(lo('sep_AU'))} - {com(hi('sep_AU'))} AU (median {com(med('sep_AU'))})", "projected separation of the new ones")
    pill = re.findall(r'(?m)^  export_pill: ".*"$', t); assert len(pill) == 1; t = t.replace(pill[0], f'  export_pill: "{n} new co-moving companions · {m} listed before · decoys ' + ('0.125 vs 378 real"' if two else '0 vs 124 real"'))
    if two:
        t = once(t, '  - "Informal names: Bandit (HD 108973), Smokey, Crispy Chicken (HD 156924), Fried Okra (own Skydex pages); the rest Zimmerman 2-301"', '  - "Informal names: Bandit (HD 108973), Smokey, Crispy Chicken (Gaia DR4 3966667043935767168), Fried Okra (own Skydex pages; all four were listed before); the rest Zimmerman 2-301"')
        b = [r for r in L if r["name"] == "Bandit"][0]; t = once(t, '      text: "Bandit"\n', f'      text: "Bandit ({F(b["w"], "ratio_better"):.2f} with its corrected mass)"\n')
    else: t = once(t, '  - "Brightest: Gaia DR4 5750482651204410112 (HD 73997), companion of Gaia DR4 5750482646909969024"', f'  - "Brightest new one: Gaia DR4 {br["third_sid"]} ({br["simbad_id"]}), companion of Gaia DR4 {br["sid_A"]}"')
    t = plot(t, [(f"in none of the lists, Newtonian-bound ({nN})", "#2563eb", tier(N, NB)), (f"in none of the lists, bound only on the a0 line ({nF})", "#ea580c", tier(N, FW)), (f"listed before ({m})", "#9ca3af", L)])
    head, tail = t.split("\n---\n", 1); assert head.count(c["old"]) == (3 if two else 3); head = head.replace(f"Zenodo {c['old']} (2026-12-18)", f"Zenodo {c['doi']} (version {c['ver']}, {DATE})").replace(c["old"], c["doi"]); t = head + "\n---\n" + tail
    lab = re.findall(r"(?m)^      label: All .*$", t); assert len(lab) == 1
    t = t.replace(lab[0], f"      label: All {tot} companions, {n} new and {m} listed before (column status), with " + ("names, " if two else "") + "Gaia DR4/DR3 ids, host ids, positions, astrometry, separations, velocities, and where the others had been listed")
    lab = re.findall(r"(?m)^      label: v_rel/v_esc vs separation .*$", t); assert len(lab) == 1; t = t.replace(lab[0], f"      label: v_rel/v_esc vs separation for all {354 if two else 118} candidates (new, listed before, removed) and sky positions of the {n} and the {m}")
    k = re.search(r'(?ms)^known_check:\n.*?(?=^reported_to:)', t); assert k
    t = t[:k.start()] + f'known_check:\n  date: "{DATE}"\n  sources: [' + ", ".join(f'"{x}"' for x in ["WDS (by host, separation and PA, both directions)"] + LISTS + ["Gaia DR4 NSS tables", "SIMBAD", "Zenodo", "OpenAlex", "Skydex"]) + "]\n" + \
        f'  result: "Of the {tot}, {len(V)} are in a catalogue that vetted the system and {len(C)} only in lists of unvetted or candidate systems; {n} are in none of the 29 lists, searched by Gaia DR4, DR3 and DR2 id and by position. No WDS entry fits any of the {tot}. SIMBAD double-star entries were checked on 2026-12-18."\n' + t[k.end():]
    decoy = "The decoys give a mean of 0.125 chance co-movers per run against 378 real ones in the same 344 fields, so these are physical co-movers." if two else "The decoys give a mean of 0 chance co-movers per run against 124 real ones in the same 115 fields, so these are physical co-movers."
    if two:
        t = section(t, "Plain-language summary", f"Many stars that look like pairs are really triples: a third star far out moves through space with the pair. Our search found {tot} such third stars around Gaia DR4 double stars. We first said that no catalogue listed any of them. That was wrong: {m} had been listed before. The other {n} are in none of the 29 lists we have now checked.")
        t = once(t, "354 were absent from SUPERWIDE,", "354 were absent, by Gaia DR4 number, from SUPERWIDE,")
        t = once(t, "agreement within 3 sigma with a 0.05 mas allowance).", "agreement within 3 sigma with a 0.05 mas allowance). Version 1.2 looked every companion up again in 29 lists of double and multiple stars, by its Gaia DR4, DR3 and DR2 numbers and, separately, by its position at each list's epoch.")
        g = [r["group_centre_of_mass"] for r in tier(N, FW)]; gg = [r["group_centre_of_mass"] for r in tier(N, NB)]; assert set(g) | set(gg) <= {NB, FW, "neither"}
        t = section(t, "Results", f"{tot} pass every check of parallax, motion, imaging and chance alignment. {n} of them are in none of the 29 lists: {nN} are bound in projection by Newtonian escape speed and {nF} only under the a0-line escape speed (a0 = 9.36e-11 m/s^2). {len(V)} are in a catalogue that vetted the system, most of them among the resolved triples of Shariat et al. 2025, and {len(C)} only in lists of unvetted or candidate systems. In {cl} of the {n} systems the companion or its host is a listed member of a star cluster or moving group, where neighbours can share a motion without being bound to each other. {decoy} The four with nicknames and their own pages, Bandit, Smokey, Crispy Chicken and Fried Okra, had all been listed before. In catalog.csv the column status says which star is new and listed_in says where the others had been listed.")
        t = section(t, "Discussion", f"Boundness is projected and two-dimensional; radial velocities agreeing within about 1 km/s would confirm each triple in 3D. The {nF} bound only on the a0 line depend on the gravity law and on the unknown line-of-sight separation, and they are no evidence for that law: the host star also circles its partner, and against the centre of mass of the host pair {g.count(NB)} of the {nF} are ordinary Newtonian companions, {g.count(FW)} stay between the two limits and {g.count('neither')} exceed both (of the {nN}: {gg.count(NB)}, {gg.count(FW)} and {gg.count('neither')}). The escape speeds use masses from a brightness relation for normal stars, which is held constant for very faint and very bright stars. With better masses {len(leave)} of the {nN} leave the Newtonian-bound group, {toF} to the a0 line and {toO} beyond both limits, and none of the {nF} changes (columns v_ratio_better_masses and tier_better_masses; the groups and the plot keep the masses of the note). The decoy test shows co-motion; it does not decide which law binds them. Full note, scripts and figures: Zenodo {c['doi']}.")
        t = correct(t, [f"claim corrected. This page said that none of the {tot} was in a published catalogue. {m} of them were: {len(V)} in a catalogue that vetted the system (most in Shariat et al. 2025, PASP 137, 094201) and {len(C)} only in lists of unvetted or candidate systems (mostly SUPERWIDE's unvetted pairs and the candidates of Zavada & Piska 2020 and 2021). The first check had compared Gaia DR4 numbers with catalogues that carry DR1, DR2 or EDR3 numbers, and it had not searched several lists. {n} are still in none of the 29 lists checked. Counts, plot, figure and catalog.csv now tell the two apart. None of the four nicknamed stars is new. The page id keeps its original number. New version of the note: Zenodo {c['doi']} (version {c['ver']}).",
                        f"three smaller points. (1) The list of names still gave HD 156924 as Crispy Chicken; that star was withdrawn on 2026-12-18. (2) A follow-up by Eric Sammons on Bandit showed that its mass was too high. All masses were redone; the effect on the groups is given under Discussion. (3) Ten of the 28 stars dropped for Pan-STARRS were dropped by mistake, because the first look-ups had failed. They are not in this list."])
    else:
        ds = [abs(F(r, "host_velocity_change_5_5yr")) for r in tier(N, FW)]; over = max(F(r, "v_rel") - F(r, "v_esc") for r in tier(N, FW)); assert not leave
        t = section(t, "Plain-language summary", f"Some stars wobble in Gaia's measurements because an unseen companion pulls on them. Our search found {tot} more distant stars that move through space with such wobbling stars, so each system is probably a triple: a close unseen pair plus a wide third star. We first said that no catalogue listed any of them. That was wrong: {m} had been listed before. The other {n} are in none of the 29 lists we have now checked.")
        t = once(t, "118 were absent from the wide-binary catalogues and WDS positions checked.", "118 were absent, by Gaia DR4 number, from the wide-binary catalogues and WDS positions checked.")
        t = once(t, "The criteria were frozen before the checks ran.", f"The criteria were frozen before the checks ran. Version {c['ver']} looked every companion up again in 29 lists of double and multiple stars, by its Gaia DR4, DR3 and DR2 numbers and, separately, by its position at each list's epoch.")
        t = section(t, "Results", f"{tot} pass every check of parallax, motion, imaging and chance alignment. {n} of them are in none of the 29 lists: {nN} are bound in projection by Newtonian escape speed and {nF} only under the a0-line escape speed (a0 = 9.36e-11 m/s^2). {len(V)} are in a catalogue that vetted the system and {len(C)} only in lists of unvetted or candidate systems. In {cl} of the {n} systems the companion or its host is a listed member of a star cluster or moving group, where neighbours can share a motion without being bound to each other. {decoy} Host masses are from absolute magnitude and leave out the unseen companion, so the escape speeds used are lower limits. In catalog.csv the column status says which star is new and listed_in says where the others had been listed.")
        t = section(t, "Discussion", f"Boundness is projected and two-dimensional; radial velocities agreeing within about 1 km/s would confirm each wide pair in 3D. The {nF} bound only on the a0 line depend on the gravity law and the unknown line-of-sight separation, and they are no evidence for that law: they exceed the Newtonian limit by at most {over:.2f} km/s, while their hosts, which circle an unseen partner, changed their own velocity by {min(ds):.1f} to {max(ds):.1f} km/s in the 5.5 years of DR4. With better star masses none of the {n} changes its group (columns v_ratio_better_masses and tier_better_masses). No names are proposed. Full note, scripts and figures: Zenodo {c['doi']}. A companion search around Gaia DR4 resolved binaries is skydex.org/{B262}.")
        t = correct(t, [f"claim corrected. This page said that none of the {tot} was in a published catalogue. {m} of them were: {len(V)} in a catalogue that vetted the system and {len(C)} only in lists of unvetted or candidate systems. HD 73997, named here as the brightest, was one of those {m}. The first check had compared Gaia DR4 numbers with catalogues that carry DR1, DR2 or EDR3 numbers, and it had not searched several lists. {n} are still in none of the 29 lists checked. Counts, plot, figure and catalog.csv now tell the two apart. The page id keeps its original number. New version of the note: Zenodo {c['doi']} (version {c['ver']})."])
        assert [r for r in L if r["third_sid"] == "5750482651204410112"]
    return t


# ---- the four stars with own pages
WHERE = {"Bandit": ("Kervella et al. 2022 (A&A 657, A7; bound candidate, score {k}) and Shariat et al. 2025 (PASP 137, 094201; resolved triple, chance score {s})", "Kervella et al. 2022; Shariat et al. 2025"),
         "Smokey": ("Shariat et al. 2025 (PASP 137, 094201; resolved triple, chance score {s})", "Shariat et al. 2025"),
         "Fried Okra": ("SUPERWIDE (Hartman & Lepine 2020, ApJS 247, 66), in its table of unvetted pairs, with a first-pass probability of {p} %", "SUPERWIDE, unvetted pairs"),
         "Crispy Chicken": ("SUPERWIDE (Hartman & Lepine 2020, ApJS 247, 66), in its table of unvetted pairs, with a first-pass probability of {p} %", "SUPERWIDE, unvetted pairs")}
WHY = {"Bandit": "It is the brightest companion of the search.", "Smokey": "It is the widest Newtonian-bound companion of the search.", "Fried Okra": "It is the nearest Newtonian-bound companion of the search.", "Crispy Chicken": ""}


def star(name, live):
    fid = STAR[name]; c = CFG[B262]; t = read(os.path.join(live, "findings", fid + ".md")); N, L = tables(B262); r = [x for x in L if x["name"] == name][0]; w = r["w"]; li = r["listed_in"]; s = re.search(r"resolved triple, score ([\d.]+)", li); k = re.search(r"bound candidate, score ([\d.]+)", li); p = re.search(r"unvetted pair, first-pass probability (\d+) %", li)
    where, short = WHERE[name]; where = where.format(s=s and s[1], k=k and k[1], p=p and p[1]); assert "None" not in where, where; vet = r["status"] == "vetted"; assert vet == (name in ("Bandit", "Smokey")); sep = f"{F(r, 'th_min'):.2f} arcsec ({com(F(r, 'sep_AU'))} AU projected)"
    fix = name == "Bandit"; ve, ra, mt = (F(w, "v_esc_better"), F(w, "ratio_better"), F(w, "mass_better")) if fix else (F(r, "v_esc"), F(r, "v_ratio"), F(w, "mass_published")); cm = F(w, "cm_ratio_better"); assert w["cm_better"] == "newtonian" and w["group_better"] == "newtonian"
    who = "HD 108973 (Gaia DR4 1533758183184133120)" if fix else f"Gaia DR4 {r['third_sid']}"
    t = field(t, "short_description", {"Bandit": "Withdrawn as a discovery: HD 108973 was already listed as the third star of this faint binary", "Smokey": "Withdrawn as a discovery: TYC 4157-576-1 was already listed as the third star of this faint binary",
                                      "Fried Okra": f"Gaia DR4 check of a listed candidate: a third star {com(F(r, 'sep_AU'))} AU from a double star", "Crispy Chicken": f"Gaia DR4 check of a listed candidate: a third star {com(F(r, 'sep_AU'))} AU from a double star"}[name])
    t = field(t, "claim", f"{who} is a co-moving third star of the Gaia DR4 resolved binary {r['sid_A']} + {r['sid_B']}, {F(r, 'th_min'):.2f} arcsec ({com(F(r, 'sep_AU'))} AU projected) away, Newtonian-bound in projection (v_rel/v_esc = {ra:.2f}). " + (f"It is not a new discovery: {short.replace(';', ' and')} had listed it before." if vet else "It is not a new discovery: SUPERWIDE had it as an unvetted candidate pair; the Gaia DR4 parallaxes and motions support that candidate."))
    t = field(t, "claim_type", "independent recovery" if vet else "independent test of a published candidate", False)
    if vet: t = once(t, "\nmoving: false\n", "\nmoving: false\nwithdrawn: true\n")
    cap = re.findall(r'(?m)^  figure_caption: ".*"$', t); assert len(cap) == 1
    t = t.replace(cap[0], f'  figure_caption: "Left: the system on the sky with Gaia DR4 proper motions (parallel arrows = co-motion). Right: sky-plane relative velocity vs projected separation, with the Newtonian (black) and a0-line (blue dashed) escape speeds for {mt:.2f} solar masses; grey dots are the other {len(N) + len(L) - 1} companions of the search."')
    t = row(t, "v_rel / v_esc (Newtonian)", f"{F(r, 'v_rel'):.3f} / {ve:.3f} km/s = {ra:.2f}" + (f" (corrected mass, {mt:.2f} suns)" if fix else ""), after=[("same, against the hosts' centre of mass", f"{cm:.2f}")]); t = row(t, "tier", "Newtonian-bound", after=[("listed before in", short)])
    head, tail = t.split("\n---\n", 1); assert head.count(c["old"]) == 3; head = head.replace(f"Zenodo {c['old']} (2026-12-18)", f"Zenodo {c['doi']} (version {c['ver']}, {DATE})").replace(c["old"], c["doi"]); t = head + "\n---\n" + tail
    q = re.search(r"(?ms)^known_check:\n.*?(?=^reported_to:)", t); t = t[:q.start()] + f'known_check:\n  date: "{DATE}"\n  sources: [' + ", ".join(f'"{x}"' for x in ["WDS (by host, separation and PA, both directions)"] + LISTS + ["Gaia DR4 NSS tables", "SIMBAD", "Zenodo", "OpenAlex", "Skydex"]) + f']\n  result: "Listed before with this binary in {where}. No WDS entry fits it. SIMBAD double-star entries were checked on 2026-12-18."\n' + t[q.end():]
    first = {"Bandit": f"HD 108973, a red giant {com(F(r, 'sep_AU'))} AU from the Gaia DR4 double star {r['sid_A']}, moves through space with it, so the pair is really a triple. We posted it as a new find. It is not one: {short.replace(';', ' and')} had listed it before. The mass we used was also too high, as a reader's follow-up on this page showed.",
             "Smokey": f"A star {com(F(r, 'sep_AU'))} AU from the Gaia DR4 double star {r['sid_A']} moves through space with it, so the pair is really a triple. We posted it as a new find. It is not one: {short} had listed it before."}.get(name) or f"A star {com(F(r, 'sep_AU'))} AU from the Gaia DR4 double star {r['sid_A']} moves through space with it, so the pair is really a triple. We posted it as a new find. It is not one: SUPERWIDE (Hartman & Lepine 2020) had it in its table of unvetted candidate pairs. The distances and motions of Gaia DR4 support that candidate."
    t = section(t, "Plain-language summary", first + (" " + WHY[name] if WHY[name] else ""))
    t = once(t, "for co-moving third stars that no catalogue lists.", "for co-moving third stars."); t = once(t, "; 262 of 354 pass.", f"; 262 of 354 pass. A search of 29 lists of double and multiple stars on {DATE}, by all Gaia numbers of each star and by position, then showed that {len(L)} of the 262, this one among them, had been listed before.")
    if fix:
        old = f"with v_rel = {F(r, 'v_rel'):.3f} km/s against a Newtonian escape speed of {F(r, 'v_esc'):.3f} km/s (bound in projection)."
        t = once(t, old, f"with v_rel = {F(r, 'v_rel'):.3f} km/s. Gaia DR4 gives it 4,724 K and log g 2.40, so it is a red giant, and a mass of {F(w, 'M_C'):.2f} suns. With the two hosts ({F(w, 'M_A'):.2f} and {F(w, 'M_B'):.2f} suns from their red magnitudes) the system has {mt:.2f} suns and a Newtonian escape speed of {ve:.3f} km/s, so v_rel/v_esc = {ra:.2f} (bound in projection). Measured against the centre of mass of the two hosts the ratio is {cm:.2f}.")
    else:
        old = "(bound in projection). Pan-STARRS"; add = f"(bound in projection). Measured against the centre of mass of the two hosts, with better star masses, the ratio is {cm:.2f}. Pan-STARRS"
        if name == "Crispy Chicken": add = f"(bound in projection). That low speed is against the nearer host star, which itself circles its partner. Measured against the centre of mass of the two hosts, with better star masses, the ratio is {cm:.2f}, so this star is not unusually tightly bound. Pan-STARRS"
        t = once(t, old, add)
    t = once(t, f"The name {name} is informal (proposed by the discoverer, not an IAU or WDS designation). Full method, checks and the table of all 262 companions: Zenodo {c['old']} and", f"The name {name} is an informal label of this search. It is not an IAU or WDS designation and not a claim of discovery. Full method, checks and the tables of all 262 companions: Zenodo {c['doi']} and")
    fixes = [("WITHDRAWN as a discovery. " if vet else "claim corrected: this is not a new discovery. ") + f"The companion was already in {where}. Our first check had missed that. The claim on this page used to say that no catalogue lists it. The system itself passes every check of parallax, motion, imaging and chance alignment. Version {c['ver']} of the note (Zenodo {c['doi']}) names all {len(L)} of the 262 companions that had been listed before."]
    if fix: fixes.append(f"mass corrected, thanks to the follow-up by Eric Sammons of 2026-12-19. This page had used {F(w, 'M_C_published'):.2f} suns for HD 108973, from a brightness relation for normal stars, but it is a red giant. With Gaia DR4's own mass of {F(w, 'M_C'):.2f} suns v_rel/v_esc is {ra:.2f}, not {F(w, 'ratio_published'):.2f} (the follow-up finds 0.85 with 1.0 sun). The system stays bound in projection, with a thinner margin. The figure is redrawn.")
    if name == "Crispy Chicken": fixes.append(f"'most tightly bound' withdrawn. It rested on the speed against the nearer host star; against the centre of mass of the host pair the ratio is {cm:.2f}.")
    return correct(t, fixes)


# ---- figures
def star_figure(name, out, live):
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt; import numpy as np
    N, L = tables(B262); r = [x for x in L if x["name"] == name][0]; w = r["w"]; V = {x["source_id"]: {k: float(x[k] or "nan") for k in ("ra", "dec", "pmra", "pmdec", "G")} for x in rd(os.path.join(WIN2, "catalogue_recheck/win2_star_values.csv"))}
    M, ra = (F(w, "mass_better"), F(w, "ratio_better")) if name == "Bandit" else (F(w, "mass_published"), F(r, "v_ratio")); A, B, C = V[r["sid_A"]], V[r["sid_B"]], V[r["third_sid"]]; fig, ax = plt.subplots(1, 2, figsize=(10, 4.6), dpi=110); a = ax[0]
    P = [A, B, C]; q = [((p["ra"] - A["ra"]) * math.cos(math.radians(A["dec"])) * 3600, (p["dec"] - A["dec"]) * 3600) for p in P]; far = max(math.hypot(*x) for x in q); k = 0.4 * far / max(math.hypot(p["pmra"], p["pmdec"]) for p in P); tips = [(x + p["pmra"] * k, y + p["pmdec"] * k) for p, (x, y) in zip(P, q)]
    up = sum(p["pmdec"] for p in P) < 0; g = re.search(r'label: G \(C / A / B\)\n    value: "([\d.]+) / ([\d.]+) / ([\d.]+)"', read(os.path.join(live, "findings", STAR[name] + ".md"))); gC, gA, gB = (float(x) for x in g.groups())   # magnitudes as on the page
    span = max(1.18 * max(max(abs(x), abs(y)) for x, y in q + tips), max((y if up else -y) for _, y in q) / 0.76)   # the frame holds every arrow and label; labels stand on the side the arrows do not take
    for p, (x, y), (u, v), c, m in zip(P, q, tips, (INK, INK, ORANGE), (gA, gB, gC)):
        a.annotate("", xy=(u, v), xytext=(x, y), annotation_clip=False, arrowprops=dict(arrowstyle="->", color=c, lw=1.6)); a.scatter([x], [y], s=max(24, 260 - 12 * m), color=c, zorder=3, edgecolor="white", linewidth=1.5)
    y0 = (max if up else min)(q[0][1], q[1][1]); sg = 1 if up else -1; va = "bottom" if up else "top"
    a.text(q[0][0], y0 + sg * 0.07 * span, f"host stars A, B\nG {gA:.1f}, {gB:.1f}", ha="center", va=va, fontsize=8, color=INK); a.text(q[2][0], q[2][1] + sg * 0.08 * span, f"companion\nG {gC:.1f}", ha="center", va=va, fontsize=8, color=INK)
    b = ax[1]; s0 = F(r, "sep_AU"); s = np.logspace(math.log10(max(50, s0 / 30)), math.log10(min(60000, s0 * 30)), 200); y = GSI * M * MSUN / (s * AU) ** 2 / A0
    b.plot(s, 42.1 * np.sqrt(M / s), color=INK, lw=2, label=f"Newtonian escape speed for {M:.2f} solar masses"); b.plot(s, np.sqrt(2) * 29.7847 * np.sqrt(M / s) * (1 + 1 / y) ** 0.25, color=BLUE, lw=2, ls="--", label="escape speed on the a0 line"); o = [x for x in N + L if x is not r]
    b.scatter([F(x, "sep_AU") for x in o], [F(x, "v_rel") for x in o], s=9, color=GREY, label=f"the other {len(o)} companions of the search"); b.scatter([s0], [F(r, "v_rel")], s=70, color=ORANGE, edgecolor="white", linewidth=1.5, zorder=4, label=f"this companion: v/v_esc = {ra:.2f}")
    b.set_xscale("log"); b.set_yscale("log"); b.set_ylim(None, 12)
    for g, xl, yl, ti in ((a, "east of host star A (arcsec)", "north of host star A (arcsec)", f"{F(r, 'th_min'):.1f}\" = {com(s0)} AU at {1000 / F(r, 'plx'):.0f} pc"), (b, "projected separation (AU)", "relative speed on the sky (km/s)", "bound in projection?")):
        g.grid(color=GRID, lw=0.8); g.set_axisbelow(True); g.tick_params(colors=MUTED, labelsize=8); g.set_xlabel(xl, fontsize=9, color=MUTED); g.set_ylabel(yl, fontsize=9, color=MUTED); g.set_title(ti, fontsize=10, color=INK)
        for z in g.spines.values(): z.set_color("#cfcfcf")
    a.set_xlim(span, -span); a.set_ylim(-span, span); a.set_aspect("equal"); a.text(0.02, 0.02, "arrows: Gaia DR4 proper motion, one scale", transform=a.transAxes, fontsize=7, color=MUTED); b.legend(fontsize=7, loc="upper right", framealpha=0.9, labelcolor=INK)
    fig.suptitle(f"{name}, Gaia DR4 {r['third_sid']}: listed before, checked with Gaia DR4", fontsize=11, color=INK); fig.tight_layout(); os.makedirs(os.path.dirname(out), exist_ok=True); fig.savefig(out, format="jpg", pil_kwargs=dict(quality=80, optimize=True)); plt.close(fig); assert os.path.getsize(out) <= 150_000


def overview(bid, out):
    from PIL import Image
    im = Image.open(os.path.join(WIN2, CFG[bid]["ov"])).convert("RGB"); im.thumbnail((1400, 1400)); os.makedirs(os.path.dirname(out), exist_ok=True)
    for q in (88, 80, 70, 60):
        im.save(out, "JPEG", quality=q, optimize=True)
        if os.path.getsize(out) <= 150_000: return
    raise SystemExit("overview too large")


def build(live, out):
    assert os.path.abspath(live) != os.path.abspath(out); pg = os.path.join(HERE, "pages"); os.makedirs(pg, exist_ok=True)
    for fid, t in [(b, batch(b, live)) for b in CFG] + [(STAR[n], star(n, live)) for n in STAR]:
        write(os.path.join(out, "findings", fid + ".md"), t); d = re.findall(r"(?m)^discoverer: .*$", t); assert len(d) == 1; write(os.path.join(pg, fid + ".md"), t.replace(d[0], 'discoverer: "Carl Zimmerman (GitHub account as on the live page)"')); print("page", fid, len(t))
    for b in CFG:
        for p in (os.path.join(out, "findings/code", b, "catalog.csv"), os.path.join(pg, b + ".catalog.csv")):
            with open(p, "w", newline="", encoding="utf-8") as f: csv.writer(f, lineterminator="\n").writerows(catalog(b, live))
        overview(b, os.path.join(out, "findings/assets", b, "overview.jpg")); print("table and overview", b)
    for n in STAR: star_figure(n, os.path.join(out, "findings/assets", STAR[n], "figure.jpg"), live); print("figure", n)
    import shutil
    for fid, x in [(b, "overview.jpg") for b in CFG] + [(STAR[n], "figure.jpg") for n in STAR]: shutil.copyfile(os.path.join(out, "findings/assets", fid, x), os.path.join(pg, fid + "." + x))


# ---- tests
def tests(d):
    R = []; ok = lambda name, x: R.append((name, bool(x))); g = lambda fid: read(os.path.join(d, "findings", fid + ".md"))
    for b, c in CFG.items():
        t = g(b); N, L = tables(b); head, body = t.split("\n---\n", 1); main = body.split("## Corrections")[0]; tot = len(N) + len(L)
        ok(f"{c['tag']}: batch_count is the number of new stars", re.search(rf"(?m)^batch_count: {len(N)}$", t)); ok(f"{c['tag']}: no claim that all are uncatalogued", not re.search(rf"{tot} [Uu]ncatalogued|reveals {tot}|no catalogue lists|no catalogue of double|none of the checked double-star", head + main)); ok(f"{c['tag']}: old DOI only under Corrections", c["old"] not in head + main and c["doi"] in head and c["doi"] in main)
        C = rd(os.path.join(d, "findings/code", b, "catalog.csv")); st_ = [r.get("status") for r in C]; ok(f"{c['tag']}: catalog counts", [st_.count(SAY[k]) for k in ("new", "vetted", "candidate")] == ([128, 82, 52] if b == B262 else [42, 23, 33])); ok(f"{c['tag']}: ids unique and exact", {r[c["idcol"]] for r in C} == {r["third_sid"] for r in N + L} and len(C) == tot)
        ok(f"{c['tag']}: 'listed_in' filled exactly for the listed", all(bool(r.get("listed_in")) == (r.get("status") != "new") for r in C) and "listed_in" in C[0]); P = re.findall(r"(?m)^      - \[(\d+), ([\d.]+)\]$", head); T = sorted((f"{F(r, 'sep_AU'):.0f}", f"{F(r, 'v_ratio'):.4f}") for r in N + L); ok(f"{c['tag']}: plot shows every companion once", sorted(P) == T)
        ok(f"{c['tag']}: plot tells new from listed", f"listed before ({len(L)})" in head); ok(f"{c['tag']}: correction dated {DATE}", f"- {DATE}: claim corrected" in body)
    for n, fid in STAR.items():
        t = g(fid); head, body = t.split("\n---\n", 1); main = body.split("## Corrections")[0]
        ok(f"{n}: no claim of a discovery", not re.search(r"[Uu]ncatalogued co-moving|absent from|No catalogue|new companion|claim_type: new discovery|no catalogue lists", head + main)); ok(f"{n}: says where it was listed", ("Shariat et al. 2025" if n in ("Bandit", "Smokey") else "unvetted") in main); ok(f"{n}: withdrawn flag as decided", ("\nwithdrawn: true\n" in head) == (n in ("Bandit", "Smokey"))); ok(f"{n}: old DOI only under Corrections", CFG[B262]["old"] not in head + main and CFG[B262]["doi"] in head); ok(f"{n}: correction dated {DATE}", re.search(rf"(?m)^- {DATE}: ", body))
    t = g(STAR["Bandit"]); ok("Bandit: ratio 0.77, not 0.55, outside Corrections", "= 0.77" in t and "0.55" not in t.split("## Corrections")[0]); ok("Bandit: credit to the follow-up", "Eric Sammons" in t)
    ok("Crispy Chicken: 'most tightly bound' only withdrawn", "most tightly bound" not in g(STAR["Crispy Chicken"]).split("## Corrections")[0]); ok("262 list: HD 156924 is not called Crispy Chicken", "Crispy Chicken (HD 156924)" not in g(B262).split("## Corrections")[0])
    return R


def check(live, out):
    R = tests(out); bad = [n for n, x in R if not x]; Q = tests(live); still = [n for n, x in Q if x]; L = [f"corrected pages: {len(R) - len(bad)} of {len(R)} tests pass" + (f"; FAIL: {bad}" if bad else ""), f"live pages (must fail): {len(Q) - len(still)} of {len(Q)} fail; pass there too: {still}"]
    pg = os.path.join(HERE, "pages"); acc = re.search(r"\((@[\w-]+)\)", read(os.path.join(live, "findings", B262 + ".md")))[1]; leak = [x for x in [z for z in os.listdir(pg) if not z.endswith(".jpg")] + [os.path.join("..", y) for y in os.listdir(HERE) if y.endswith((".md", ".py", ".out"))] if acc in read(os.path.join(pg, x))]; L.append(f"files of this folder that carry the account name: {leak}")
    same = [f for f in sorted(os.listdir(pg)) if f.endswith(".md") and re.sub(r"(?m)^discoverer: .*$", "", read(os.path.join(pg, f))) != re.sub(r"(?m)^discoverer: .*$", "", read(os.path.join(out, "findings", f)))]; L.append(f"pages/ that differ from the pages to send: {same}")
    for a, b in ((live, out),):
        for x in CFG:
            u, v = (list(csv.reader(open(os.path.join(z, "findings/code", x, "catalog.csv"), newline="", encoding="utf-8"))) for z in (a, b)); L.append(f"{CFG[x]['tag']}: old columns of the table unchanged: {all(p == q[:len(p)] for p, q in zip(u, v)) and len(u) == len(v)}")
    print("\n".join(L)); open(os.path.join(HERE, "skd1_check.out"), "w").write("\n".join(L) + "\n"); sys.exit(bool(bad or leak or same))


if __name__ == "__main__": {"build": build, "check": check}[sys.argv[1]](*sys.argv[2:4])
