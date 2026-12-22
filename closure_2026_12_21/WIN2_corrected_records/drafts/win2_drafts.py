#!/usr/bin/env python3
"""WIN2: the unsent journal draft about the 262-star list, corrected to the stars that are in no list checked.

  python3 -B win2_drafts.py    writes JDSO_DRAFT_v1_2.typ and .pdf, jdso_table_v1_2.csv, table_typ_v1_2.csv into this folder

Starts from the old draft (closure_2026_12_18/WBC14_wbc13_verification/jdso/, as committed in fca2802e30) and replaces the wrong passages; everything else stays as
it was. All numbers come from the corrected star list. Sends nothing.
"""
import csv, os, re, shutil, subprocess, sys
HERE = os.path.dirname(os.path.abspath(__file__)); W2 = os.path.dirname(HERE); ROOT = os.path.abspath(os.path.join(W2, "..", "..")); REC = os.path.join(W2, "WBC14_v1_2")
rd = lambda p: list(csv.DictReader(open(p, newline="", encoding="utf-8"))); old = lambda n: subprocess.run(["git", "-C", ROOT, "show", f"fca2802e30:closure_2026_12_18/WBC14_wbc13_verification/jdso/{n}"], capture_output=True, check=True).stdout.decode()
new, listed = rd(os.path.join(REC, "WBC14_new_v1_2.csv")), rd(os.path.join(REC, "WBC14_listed_before_v1_2.csv")); ids = {r["third_sid"] for r in new}; f = lambda r, k: float(r[k]); com = lambda x: f"{x:,.0f}"
n, m, tot = len(new), len(listed), len(new) + len(listed); N = [r for r in new if r["tier"] == "newtonian_bound"]; M = n - len(N); vet = sum(r["status"] == "vetted" for r in listed); sh = sum("Shariat" in r["listed_in"] for r in listed); cl = [r for r in new if r["cluster_or_moving_group"]]
simb = sum(not r["simbad_id"] for r in new); rv = [r for r in new if r["radial_velocity_check"] != "not testable"]; assert all(r["radial_velocity_check"].startswith("agrees") for r in rv); lists = int(re.search(r"\*in none of the (\d+) lists|none of the (\d+) lists we have now checked", open(os.path.join(REC, "NOTE.typ"), encoding="utf-8").read())[2])
tab = list(csv.reader(old("jdso_table.csv").splitlines())); typ = list(csv.reader(old("table_typ.csv").splitlines())); i = tab[0].index("third_sid"); keep = [r for r in tab[1:] if r[i] in ids]; nm = {r[0] for r in keep}; keept = [r for r in typ if r[1] in nm]; assert len(keep) == len(keept) == n and len(tab) - 1 == len(typ) == tot
for p, R in (("jdso_table_v1_2.csv", [tab[0]] + keep), ("table_typ_v1_2.csv", keept)):
    with open(os.path.join(HERE, p), "w", newline="", encoding="utf-8") as h: csv.writer(h).writerows(R)
T = {r[0]: dict(zip(tab[0], r)) for r in keep}
pc = lambda r: 1000 / f(r, "plx"); lo = lambda k, g=new: min(f(r, k) for r in g); hi = lambda k, g=new: max(f(r, k) for r in g); down = lambda x, s: int(x // s * s); up = lambda x, s: int(-(-x // s) * s)
th, au, d, g = f"{lo('th_min'):.1f}″ to {hi('th_min'):.0f}″", f"{com(down(lo('sep_AU'), 10))} to\n{com(up(hi('sep_AU'), 1000))} AU projected", f"{down(min(map(pc, new)), 5)} to {up(max(map(pc, new)), 5)} pc", f"{lo('G'):.1f} to {hi('G'):.1f}"
free = [r for r in N if not r["cluster_or_moving_group"]]; b, w = min(free, key=lambda r: f(r, "G")), max(free, key=lambda r: f(r, "sep_AU")); label = lambda r: " ".join(r["simbad_id"].split()) or f"Gaia DR4 {r['third_sid']}"; Gh = lambda r: (float(T[r["name"]]["GA"]) + float(T[r["name"]]["GB"])) / 2; fig = lambda r: f"{r['name'].lower().replace(' ', '-')}-gaia-dr4-{r['third_sid']}.jpg"
assert b is min(new, key=lambda r: f(r, "G")) and w is max(N, key=lambda r: f(r, "sep_AU")); same = f"{f(b, 'th_min'):.1f}″ ({com(f(b, 'sep_AU'))} AU) from a faint\n(G ≈ {Gh(b):.0f}) Gaia DR4 pair at {pc(b):.0f} pc"
cm = lambda g: sum(r["group_centre_of_mass"] == "newtonian_bound" for r in new if r["tier"] == g); assert b["group_centre_of_mass"] == w["group_centre_of_mass"] == "newtonian_bound"
CONCEPT = "10.5281/zenodo.25392990"


def edit(t, E):
    for a, z in E:
        if t.count(a) != 1: sys.exit(f"found {t.count(a)} times in the old draft: {a[:90]}")
        t = t.replace(a, z)
    return t


J = edit(old("JDSO_DRAFT.typ"), [
    ("// DRAFT for the Journal of Double Star Observations. Not submitted.\n", f"// DRAFT for the Journal of Double Star Observations. Not submitted. Corrected 22 December 2026: the first draft called {tot} stars new, and {m} of them had been listed before.\n// Do not submit before version 1.2 of the data release is online: until then its public version still lists {tot}.\n"),
    ('title: "262 New Common', f'title: "{n} New Common'), ('weight: "bold")[262 New Common', f'weight: "bold")[{n} New Common'),
    ("We report 262 previously uncatalogued stars", f"We report {n} previously uncatalogued stars"),
    ("The companions lie 4.0″ to 289″ from the nearer binary component (430 to\n29,000 AU projected) at distances of 100 to 225 pc, with G magnitudes from 6.5 to 20.6. Each was checked\nagainst the Washington", f"The companions lie {th} from the nearer binary component ({au}) at distances of {d}, with G magnitudes from {g}. Each was checked\nagainst {lists} published lists of pairs and multiple systems, against the Washington"),
    ("by position, separation and position angle, against SIMBAD,", "by position, separation and position angle in both directions, against SIMBAD,"),
    ("Starting from 354 candidates absent from the published wide-binary catalogues of El-Badry & Rix (2018), Tian et al.\n(2020), El-Badry, Rix & Heintz (2021), the SUPERWIDE catalogue, NESSI, Moschella et al. (2022) and González-Payo\net al. (2023), and from the Gaia DR4 multiple-star tables:", "Starting from the 354 candidates left after a first match, by Gaia DR4 identifier, with published wide-binary catalogues and with the Gaia DR4\nmultiple-star tables:"),
    ("[42],\n  [*new companions*], [*262*],", f"[42],\n  [Listed before as a member of a pair, triple or quadruple in at least one of {lists} published lists, by Gaia DR4, DR3 and DR2 identifier or by position], [{m}],\n  [*new companions*], [*{n}*],"),
    ("position consistent with the Gaia motion], [28],", "position consistent with the Gaia motion], [28 (ten of them by mistake, after a failed look-up)],"),
    ("*Decoys.*", f"*Earlier lists.* The {lists} lists are named in the data release. An earlier version of that release called {tot} stars uncatalogued. It had compared DR4\nidentifiers with catalogues that carry older ones, and it had not searched several lists. {m} of the {tot} are in at least one list, {sh} of them in the\nresolved triples and quadruples of Shariat, El-Badry & Naoz (2025), and are left out here.\n\n*Decoys.*"),
    ("Table 1 lists the 262 companions: 237 projected-bound (N) and 25 common proper motion pairs (M). 199 have no SIMBAD", f"Table 1 lists the {n} companions: {len(N)} projected-bound (N) and {M} common proper motion pairs (M). {simb} have no SIMBAD"),
    ("the others are known only as single stars (HD, BD, Tycho, 2MASS or Gaia entries).", "the others have an entry there without a double-star designation."),
    ("absolute G magnitudes, v#sub[esc] = 42.1 (M/s)#super[1/2] km/s (M in solar masses, s in AU). 25\ncompanions exceed", f"absolute G magnitudes, v#sub[esc] = 42.1 (M/s)#super[1/2] km/s (M in solar masses, s in AU). {M}\ncompanions exceed"),
    ("The brightest new companion is HD 108973 (G = 6.54), 31.7″ (5,040 AU) from a faint\n(G ≈ 17) Gaia DR4 pair at 160 pc that shares its motion; the widest projected-bound one is TYC 4157-576-1,\n223″ (28,700 AU) from its host pair at 129 pc.", f"The brightest new companion is {label(b)} (G = {f(b, 'G'):.2f}), {same} that shares its motion; the widest projected-bound one is {label(w)},\n{f(w, 'th_min'):.0f}″ ({com(f(w, 'sep_AU'))} AU) from its host pair at {pc(w):.0f} pc."),
    ("The author's informal names for a few systems (Bandit, Smokey,\nCrispy Chicken, Fried Okra, and Zimmerman N for the rest) are given only", f"In {len(cl)} systems the companion or its host is a listed member of a star\ncluster or moving group (Hunt & Reffert 2024), where a shared motion alone does not show a bound system. The author's informal names (Zimmerman N) are given only"),
    ('image("bandit-gaia-dr4-1533758183184133120.jpg", width: 92%), image("smokey-gaia-dr4-1582967856877986048.jpg", width: 92%)', f'image("{fig(b)}", width: 92%), image("{fig(w)}", width: 92%)'),
    ("caption: [HD 108973 (top) and TYC 4157-576-1 (bottom).", f"caption: [{label(b)} (top) and {label(w)} (bottom)."), ("grey points are the other companions.])", "grey points are the other new companions.])"),
    ("All boundness here is projected and two-dimensional.", f"All boundness here is projected and two-dimensional, and it compares the companion with the nearer host star, which itself circles its\npartner. Compared with the centre of mass of the host pair instead (masses estimated from brightness), {cm('newtonian_bound')} of the {len(N)} N companions and {cm('a0_line_only')} of the {M} M companions\nare slower than the escape speed."),
    ("would confirm each triple. Separations", f"would confirm each triple. Gaia DR4 gives a usable velocity for both in {len(rv)} of the {n} systems, and the two agree in all {len(rv)} (within 3σ + 1 km/s, plus the orbital speed\nof the host pair where only one of its stars has a velocity). Separations"),
    ("Zimmerman (2026), Zenodo, doi:10.5281/zenodo.25397900.\n\n= Acknowledgements", f"Zimmerman (2026), Zenodo, doi:{CONCEPT} (version 1.2 or later).\n\n= Acknowledgements"),
    ("Mason, B. D., et al., 2001,", "Hunt, E. L., Reffert, S., 2024, _A&A_, *686*, A42. \\\nMason, B. D., et al., 2001,"),
    ("González-Payo, J., et al., 2023, _A&A_ (wide companions in Gaia; cite as used in the search). \\\n", ""), ("Moschella, M., et al., 2022, (common proper motion catalogue; cite as used in the search). \\\n", ""),
    ("El-Badry, K., Rix, H.-W., 2018, _MNRAS_, *480*, 4884. \\\nEl-Badry, K., Rix, H.-W., Heintz, T. M., 2021, _MNRAS_, *506*, 2269. \\\n", ""), ("Tian, H.-J., et al., 2020, _ApJS_, *246*, 4. \\\n", "Shariat, C., El-Badry, K., Naoz, S., 2025, _PASP_, *137*, 094201. \\\n"),
    ("Zimmerman, C., 2026, Zenodo, doi:10.5281/zenodo.25397900.\n\n#pagebreak()", f"Zimmerman, C., 2026, Zenodo, doi:{CONCEPT}. The {lists} lists are cited there.\n\n#pagebreak()"),
    ('..csv("table_typ.csv")', '..csv("table_typ_v1_2.csv")')])
open(os.path.join(HERE, "JDSO_DRAFT_v1_2.typ"), "w", encoding="utf-8").write(J)
for r in (b, w): shutil.copyfile(os.path.join(REC, fig(r)), os.path.join(HERE, fig(r)))
q = subprocess.run(["typst", "compile", "--creation-timestamp", "1797915600", os.path.join(HERE, "JDSO_DRAFT_v1_2.typ"), os.path.join(HERE, "JDSO_DRAFT_v1_2.pdf")], capture_output=True, text=True)
if q.returncode or q.stderr.strip(): sys.exit("typst: " + q.stderr[:1500])
left = [x for x in re.findall(r"[^\n]*\b(?:262|237|199|108973|25397900|Bandit|Smokey)\b[^\n]*", J)]
print(f"{n} stars in the corrected drafts ({len(N)} N, {M} M); lines that still name an old number or star:"); print("\n".join("  " + x[:170] for x in left))
