#!/usr/bin/env python3
"""WIN2: builds the two corrected star records from the recheck tables. Every number in the notes is computed here; none is typed in.

  python3 -B win2_star_notes.py WBC14    version 1.2 of 10.5281/zenodo.25397900 (262 companions of resolved binaries)
  python3 -B win2_star_notes.py WBC16    version 1.1 of 10.5281/zenodo.25400156 (98 companions of stars with acceleration solutions)

Reads catalogue_recheck/, the two published lanes and lane WBC17 (radial velocities). Writes the record's folder: the two star lists, the note (typst source
and PDF), the figures, zenodo.json and the archive. Contacts nothing; deposits nothing.
"""
import csv, json, math, multiprocessing as mp, os, re, subprocess, sys, tempfile, zipfile
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, "..", "..")); RE = os.path.join(HERE, "catalogue_recheck")
W14, W16 = os.path.join(ROOT, "closure_2026_12_18/WBC14_wbc13_verification"), os.path.join(ROOT, "closure_2026_12_18/WBC16_wbc15_verification"); W17 = os.path.join(ROOT, "closure_2026_12_20/WBC17_rv_3d_check"); W18 = os.path.join(ROOT, "closure_2026_12_21/WBC18_remaining_companions")
rd = lambda p: list(csv.DictReader(open(p, newline="", encoding="utf-8")))
INK, MUTED, GRID, BLUE, ORANGE, GREY = "#191919", "#666666", "#e3e3e3", "#257de0", "#f47230", "#a8a8a8"
N_TIER = {"clean_pending_simbad": "newtonian_bound", "framework_only": "a0_line_only"}
DATE = "22 December 2026"

# publication -> (citation, what it lists). The keys are those of win2_listings.csv.
PUB = {
    "Shariat et al. 2025": ("Shariat, El-Badry & Naoz 2025, PASP 137, 094201", "resolved triples and quadruples, DR3"),
    "SUPERWIDE": ("SUPERWIDE: Hartman & Lépine 2020, ApJS 247, 66", "pairs, DR2; vetted and unvetted lists"),
    "Zavada & Piska 2021": ("Zavada & Píška 2021, AJ 163, 33", "pair and trinary candidates, DR2"),
    "Zavada & Piska 2020": ("Zavada & Píška 2020, AJ 159, 33", "pair candidates, DR2"),
    "El-Badry et al. 2021": ("El-Badry, Rix & Heintz 2021, MNRAS 506, 2269", "pairs, EDR3"),
    "Tian et al. 2020": ("Tian et al. 2020, ApJS 246, 4", "pairs, DR2"),
    "El-Badry & Rix 2018": ("El-Badry & Rix 2018, MNRAS 480, 4884", "pairs, DR2"),
    "Kervella et al. 2022": ("Kervella, Arenou & Thévenin 2022, A&A 657, A7", "neighbours of Hipparcos and nearby stars, EDR3"),
    "Nagarajan & El-Badry 2024": ("Nagarajan & El-Badry 2024, PASP 136, 094203", "pairs around DR3 acceleration and orbit solutions"),
    "Multiple Star Catalog": ("Multiple Star Catalog: Tokovinin 2018, ApJS 235, 6 (version of December 2023)", "hierarchical systems"),
    "Andrews et al. 2017": ("Andrews, Chanamé & Agüeros 2017, MNRAS 472, 675", "pairs, DR1"),
    "Sapozhnikov et al. 2020": ("Sapozhnikov et al. 2020, Astron. Rep. 64, 756", "pairs, DR2"),
    "Jimenez-Esteban et al. 2019": ("Jiménez-Esteban et al. 2019, AJ 157, 78", "pairs and groups of bright stars, DR2"),
    "Oh et al. 2017": ("Oh et al. 2017, AJ 153, 257", "co-moving stars, DR1"),
    "Moschella et al. 2022": ("Moschella et al. 2022, MNRAS 514, 1071", "pairs, DR2"),
    "NESSI": ("NESSI: Hartman et al. 2025, AJ 170, 91", "wide pairs with inner companions"),
    "Gaia nearby-star catalogue": ("Gaia Collaboration 2021, A&A 649, A6", "multiples within 100 pc"),
    "Heintz et al. 2022": ("Heintz et al. 2022, ApJ 934, 148", "pairs"),
    "Gonzalez-Payo et al. 2023": ("González-Payo et al. 2023, A&A 670, A102", "ultra-wide systems"),
    "Tokovinin 2022": ("Tokovinin 2022, ApJ 926, 1", "resolved triples within 100 pc"),
    "SLoWPoKES-II": ("SLoWPoKES-II: Dhital et al. 2015, AJ 150, 57", "low-mass pairs, SDSS"),
    "SLoWPoKES": ("SLoWPoKES: Dhital et al. 2010, AJ 139, 2566", "low-mass pairs, SDSS"),
    "GAMBLES": ("GAMBLES: Oelkers et al. 2017, AJ 153, 259", "pairs, DR1"),
    "Deacon et al. 2014": ("Deacon et al. 2014, ApJ 792, 119", "companions of nearby stars, Pan-STARRS"),
    "Medan & Lepine 2023": ("Medan & Lépine 2023, AJ 166, 218", "neighbours closer than 2.5″, EDR3; counted if a likely binary by their own limit"),
    "CCDM": ("CCDM: Dommanget & Nys 2002, VizieR I/274", "components of double and multiple stars"),
    "Mugrauer 2019": ("Mugrauer 2019, MNRAS 490, 5088", "companions of exoplanet hosts, DR2"),
    "Mugrauer & Michel 2020": ("Mugrauer & Michel 2020, AN 341, 996", "companions of TESS planet candidates, DR2"),
    "Mugrauer & Michel 2021": ("Mugrauer & Michel 2021, AN 342, 840", "companions of TESS planet candidates, EDR3"),
}
SECOND = set(PUB) - {"CCDM"}   # searched by the second code (lane WBC18) too, the full pair list of 2020 included (its addendum F)
CFG = {
    "WBC14": dict(tag="262 list", dir="WBC14_v1_2", v="1.2", vf="v1_2", old="1.1", olddoi="10.5281/zenodo.25397900", oldid=25397900, src=os.path.join(W14, "WBC14_new_v1_1.csv"), masses=os.path.join(W14, "WBC14_masses.csv"),
                  final=os.path.join(W14, "WBC14_final.csv"), oldnote=os.path.join(W14, "note/NOTE.typ"), oldzip=os.path.join(W14, "note/WBC14_archive_v1_1.zip"), oldmeta=os.path.join(W14, "note/WBC14_zenodo_v1_1.json"), prefix="version_1_1/"),
    "WBC16": dict(tag="98 list", dir="WBC16_v1_1", v="1.1", vf="v1_1", old="1.0", olddoi="10.5281/zenodo.25400156", oldid=25400156, src=os.path.join(W16, "WBC16_new.csv"), masses=os.path.join(W16, "WBC16_masses.csv"),
                  final=os.path.join(W16, "WBC16_final.csv"), oldnote=os.path.join(W16, "note/NOTE.typ"), oldzip=os.path.join(W16, "note/WBC16_archive.zip"), oldmeta=os.path.join(W16, "note/WBC16_zenodo.json"), prefix="version_1_0/"),
}
fnum = lambda r, k: float(r[k])
com = lambda x: f"{x:,.0f}"
A0, GSI, MSUN, AU = 9.36e-11, 6.67430e-11, 1.98892e30, 1.495978707e11


def esc(M, s):   # Newtonian and a0-line escape speeds of the note, km/s
    y = GSI * M * MSUN / (s * AU) ** 2 / A0; return 42.1 * np.sqrt(M / s), np.sqrt(2) * 29.7847 * np.sqrt(M / s) * (1 + 1 / y) ** 0.25


def style(a):
    a.grid(color=GRID, lw=0.8); a.set_axisbelow(True); a.tick_params(colors=MUTED, labelsize=8)
    for s in a.spines.values(): s.set_color("#cfcfcf")


def star_figure(job):
    r, V, M, others, out, label = job; A, B, C = V[r["sid_A"]], V[r["sid_B"]], V[r["third_sid"]]; fig, ax = plt.subplots(1, 2, figsize=(10, 4.6), dpi=110); a = ax[0]
    pts = [("host", A, INK), ("companion", C, ORANGE)] if r["sid_A"] == r["sid_B"] else [("A", A, INK), ("B", B, INK), ("companion", C, ORANGE)]
    q = [((p["ra"] - A["ra"]) * math.cos(math.radians(A["dec"])) * 3600, (p["dec"] - A["dec"]) * 3600) for _, p, _ in pts]; span = max(5.0, max(math.hypot(*x) for x in q) * 1.25); pm = max(math.hypot(p["pmra"], p["pmdec"]) for _, p, _ in pts); k = 0.35 * span / pm
    tight = len(pts) == 3 and math.hypot(q[1][0] - q[0][0], q[1][1] - q[0][1]) < 0.16 * span
    for (lab, p, c), (x, y) in zip(pts, q):
        g = p["G"]; a.scatter([x], [y], s=max(24, 260 - 12 * (20 if math.isnan(g) else g)), color=c, zorder=3, edgecolor="white", linewidth=1.5); a.annotate("", xy=(x + p["pmra"] * k, y + p["pmdec"] * k), xytext=(x, y), arrowprops=dict(arrowstyle="->", color=c, lw=1.6))
        if tight and lab == "A": continue
        if tight and lab == "B": lab, g2 = "A, B", A["G"]; txt = lab if math.isnan(g) or math.isnan(g2) else f"{lab}\nG {g2:.1f}, {g:.1f}"; y = min(y, q[0][1])
        else: txt = lab if math.isnan(g) else f"{lab}\nG {g:.1f}"
        a.text(x, y - 0.07 * span, txt, ha="center", va="top", fontsize=8, color=INK)
    a.set_xlim(span, -span); a.set_ylim(-span, span); a.set_aspect("equal"); a.set_xlabel("east of the host star (arcsec)", fontsize=9, color=MUTED); a.set_ylabel("north of the host star (arcsec)", fontsize=9, color=MUTED); style(a)
    a.set_title(f"{fnum(r, 'th_min'):.1f}\" = {com(fnum(r, 'sep_AU'))} AU at {1000 / fnum(r, 'plx'):.0f} pc", fontsize=10, color=INK); a.text(0.02, 0.02, "arrows: Gaia DR4 proper motion, one scale", transform=a.transAxes, fontsize=7, color=MUTED)
    b = ax[1]; s0 = fnum(r, "sep_AU"); s = np.logspace(math.log10(max(50, s0 / 30)), math.log10(min(60000, s0 * 30)), 200); vN, vF = esc(M, s)
    b.plot(s, vN, color=INK, lw=2, label=f"Newtonian escape speed for {M:.2f} solar masses"); b.plot(s, vF, color=BLUE, lw=2, ls="--", label="escape speed on the a0 line")
    b.scatter([x for x, _ in others], [y for _, y in others], s=9, color=GREY, label="the other companions listed as new"); b.scatter([s0], [fnum(r, "v_rel")], s=70, color=ORANGE, edgecolor="white", linewidth=1.5, zorder=4, label=f"this companion: v/v_esc = {fnum(r, 'v_ratio'):.2f}")
    b.set_xscale("log"); b.set_yscale("log"); b.set_xlabel("projected separation (AU)", fontsize=9, color=MUTED); b.set_ylabel("relative speed on the sky (km/s)", fontsize=9, color=MUTED); style(b); b.legend(fontsize=7, loc="upper right", framealpha=0.9, labelcolor=INK)
    b.set_title("bound in projection?", fontsize=10, color=INK); fig.suptitle(label, fontsize=11, color=INK); fig.tight_layout(); fig.savefig(out, format="jpg", pil_kwargs=dict(quality=80, optimize=True)); plt.close(fig); return out


def gal_ok(ra): return -math.radians(ra - 360 if ra > 180 else ra)


def overview(path, F, new, listed, n_in):
    fig = plt.figure(figsize=(12, 5), dpi=130); a = fig.add_subplot(1, 2, 1); ids_n, ids_l = {r["third_sid"] for r in new}, {r["third_sid"] for r in listed}; rest = [r for r in F if r["third_sid"] not in ids_n | ids_l]
    for g, c, m, s, l in ((rest, GREY, "x", 22, f"removed by an earlier check ({len(rest)})"), (listed, ORANGE, "s", 20, f"listed before in a catalogue ({len(listed)})"), (new, BLUE, "o", 24, f"in none of the lists checked ({len(new)})")):
        a.scatter([fnum(r, "sep_AU") for r in g], [fnum(r, "v_ratio") for r in g], color=c, marker=m, s=s, linewidth=1.0 if m == "x" else 0.6, label=l, **({} if m == "x" else dict(edgecolor="white")))
    a.axhline(1, color=MUTED, lw=1.5, ls=(0, (6, 4))); a.text(0.01, 1.015, "Newtonian escape speed = 1", transform=a.get_yaxis_transform(), fontsize=8, color=MUTED); a.set_xscale("log"); style(a); a.set_ylim(0, None)
    a.set_xlabel("projected separation (AU)", color=MUTED); a.set_ylabel("relative speed / Newtonian escape speed", color=MUTED); a.set_title(f"All {n_in} candidates", color=INK, fontsize=11); a.legend(fontsize=8, loc="upper center", bbox_to_anchor=(0.5, -0.13), ncol=3, frameon=False, labelcolor=INK, handletextpad=0.3, columnspacing=1.2)
    b = fig.add_subplot(1, 2, 2, projection="mollweide")
    for g, c, m, s in ((listed, ORANGE, "s", 14), (new, BLUE, "o", 18)): b.scatter([gal_ok(fnum(r, "ra")) for r in g], [math.radians(fnum(r, "dec")) for r in g], color=c, marker=m, s=s, edgecolor="white", linewidth=0.5)
    b.grid(color=GRID, lw=0.8); b.set_xticklabels([]); b.tick_params(colors=MUTED, labelsize=8); b.set_title("On the sky (right ascension increases to the left)", color=INK, fontsize=11); fig.tight_layout(); fig.savefig(path); plt.close(fig)


def write_csv(p, rows):
    with open(p, "w", newline="", encoding="utf-8") as f: w = csv.DictWriter(f, list(rows[0])); w.writeheader(); w.writerows(rows)


def raw_csv(p, rows):
    with open(p, "w", newline="", encoding="utf-8") as f: csv.writer(f).writerows(rows)


def words(n): return {0: "none", 1: "one", 2: "two", 3: "three", 4: "four", 5: "five", 6: "six", 7: "seven", 8: "eight", 9: "nine", 10: "ten"}.get(n, str(n))


def main(REC):
    c = CFG[REC]; D = os.path.join(HERE, c["dir"]); os.makedirs(D, exist_ok=True); two = REC == "WBC14"; f = lambda n: os.path.join(D, n)
    P = rd(c["src"]); S = {r["dr4_source_id"]: r for r in rd(os.path.join(RE, "win2_status.csv")) if r["list"] == c["tag"]}; LI = [r for r in rd(os.path.join(RE, "win2_listings.csv")) if r["list"] == c["tag"]]
    near = {}
    for r in rd(os.path.join(RE, "win2_id_chain.csv")):
        i = r["dr4_source_id"]
        if r["dr3_source_id"] and float(r["d43_mas"]) < near.get(i, ("", "", 1e9))[2]: near[i] = (r["dr3_source_id"], r["dr2_source_id"], float(r["d43_mas"]))
    RV = {r["third_sid"]: r["cls"] for r in rd(os.path.join(W17, "WBC17_rv.csv"))}; M = {r["third_sid"]: float(r["M_tot"]) for r in rd(c["masses"])}; F = rd(c["final"])
    V = {r["source_id"]: {k: float(r[k] or "nan") for k in ("ra", "dec", "pmra", "pmdec", "G")} for r in rd(os.path.join(RE, "win2_star_values.csv"))}
    rvtxt = {"COMOVING_3D": "agrees", "BOUND_3D_N": "agrees within the escape speed", "NOT_BOUND_3D": "does not agree"}
    for r in P:
        r["sid_B"] = r["sid_B"] or r["sid_A"]
        for k in ("ra", "dec", "pmra", "pmdec", "G"): assert abs(float(r[k]) - V[r["third_sid"]][k]) < 1e-5, (r["third_sid"], k)
    new, listed = [r for r in P if S[r["third_sid"]]["status"] == "new"], [r for r in P if S[r["third_sid"]]["status"] != "new"]; assert len(new) + len(listed) == len(P)
    keep = [k for k in P[0] if k not in ("dr3_source_id", "tier", "name_v1_0")]
    CL = {r["dr4_source_id"]: r for r in rd(os.path.join(RE, "win2_clusters.csv")) if r["list"] == c["tag"]}
    group = lambda r: (lambda k: f"{k['group'].replace('_', ' ')} ({k['kind']})" if k else "")(CL.get(r["third_sid"]))
    HM = {r["dr4_source_id"]: r for r in rd(os.path.join(RE, "win2_host_motion.csv")) if r["list"] == c["tag"]}; assert set(HM) == set(S) and all(HM[r["third_sid"]]["group"] == N_TIER[r["tier"]] for r in P)
    def bright(r):   # the companion is brighter than every host star with a known magnitude
        h = [V[i]["G"] for i in {r["sid_A"], r["sid_B"]} if not math.isnan(V[i]["G"])]; return bool(h) and V[r["third_sid"]]["G"] < min(h)
    wds = [r for r in rd(os.path.join(RE, "win2_wds.csv")) if r["list"] == c["tag"]]; assert not wds, wds   # no catalogue entry fits in either direction
    wctl = re.search(r"control: (\d+) candidates.*?'host-C': (\d+).*?'C-host': (\d+)", open(os.path.join(RE, "win2_wds_CONTROL.out")).read(), re.S).groups(); assert len(set(wctl)) == 1, wctl
    keepw = lambda x: (not x["table"].startswith("kervella") or "bound 1" in x["note"] or float((re.search(r"score ([\d.]+)", x["note"]) or [0, "0"])[1]) > 0) and (x["table"] != "medan" or float(re.search(r"factor ([\d.eE+-]+)", x["note"])[1]) < 0.00193)
    theirs = {x["third_sid"] for fn in ("WBC18_published_side_check.csv", "WBC18_published_side_check_addendum_A.csv", "WBC18_published_side_check_addendum_C.csv", "WBC18_published_side_check_addendum_F.csv") for x in rd(os.path.join(W18, fn)) if (x["counts"] == "yes" or x["table"].startswith("zavada")) and ("list262" if two else "list98") in x["sets"] and keepw(x)}
    ours = {}
    for x in LI:
        if x["grade"] != "other": ours.setdefault(x["dr4_source_id"], set()).add(x["publication"])
    assert theirs == set(ours) and not any(v & {"CCDM"} for v in ours.values()), set(ours) ^ theirs
    def row(r, extra):
        s = S[r["third_sid"]]; d = {}
        for k in keep:
            d[k] = r[k]
            if k == "third_sid": d["dr3_source_id"], d["dr2_source_id"] = near[r["third_sid"]][:2]; d["tier"] = N_TIER[r["tier"]]
        if not two: d["sid_B"] = ""
        d["radial_velocity_check"] = rvtxt.get(RV[r["third_sid"]], "not testable"); h = HM[r["third_sid"]]
        d.update({k: h[k] for k in ("v_rel_centre_of_mass", "v_esc_centre_of_mass", "group_centre_of_mass")} if two else dict(host_velocity_change_5_5yr=h["host_velocity_change"])); d.update(extra(s)); return d
    write_csv(f(f"{REC}_new_{c['vf']}.csv"), [row(r, lambda s: dict(cluster_or_moving_group=group(r), all_stars_separate_in_dr3=s["separate_in_dr3"], not_counted=s["other"])) for r in new])
    write_csv(f(f"{REC}_listed_before_{c['vf']}.csv"), [row(r, lambda s: dict(status="vetted" if s["status"] == "known" else "candidate", listed_in=s["listed_in"], listed_with=s["listed_with"], cluster_or_moving_group=group(r), not_counted=s["other"])) for r in sorted(listed, key=lambda r: (S[r["third_sid"]]["status"] != "known", float(r["ra"])))])

    # ---- numbers
    nw = lambda g: sum(r["tier"] != "framework_only" for r in g); n, m, tot = len(new), len(listed), len(P); nN, nF = nw(new), n - nw(new); known = [r for r in listed if S[r["third_sid"]]["status"] == "known"]; cand = [r for r in listed if S[r["third_sid"]]["status"] == "candidate"]
    by = {}
    for x in LI:
        if x["grade"] != "other": by.setdefault(x["publication"], {}).setdefault(x["dr4_source_id"], set()).add(x["grade"])
    unknown = set(by) - set(PUB); assert not unknown, unknown
    hit = sorted(by, key=lambda k: (-len(by[k]), k)); none = [k for k in PUB if k not in by]; nl = len(PUB); sid = lambda k: set(by.get(k, {}))
    other = {S[r["third_sid"]]["dr4_source_id"] for r in listed if S[r["third_sid"]]["listed_with"] == "another star"}; merged3 = sum(S[r["third_sid"]]["separate_in_dr3"] == "no" for r in new)
    rv = lambda g: ([r for r in g if RV[r["third_sid"]] in rvtxt], [r for r in g if RV[r["third_sid"]] in ("COMOVING_3D", "BOUND_3D_N")]); rvA, rvG = rv(P); rvn, rvng = rv(new)
    simb = sum(bool(r["simbad_id"]) for r in new); rng = lambda g, k, t: f"{t.format(min(fnum(r, k) for r in g))} to {t.format(max(fnum(r, k) for r in g))}"
    chain_diff = sum(near[r["third_sid"]][0] != r["third_sid"] for r in P); dr2_diff = sum(near[r["third_sid"]][1] not in ("", r["third_sid"]) for r in P)

    SEEN = {"Tian et al. 2020", "El-Badry & Rix 2018", "El-Badry et al. 2021", "Moschella et al. 2022", "Gonzalez-Payo et al. 2023"}   # searched for the earlier version, with SUPERWIDE's vetted pairs
    seen = {x["dr4_source_id"] for x in LI if x["grade"] != "other" and (x["publication"] in SEEN or x["publication"] == "SUPERWIDE" and x["grade"] == "known")}; rest = m - len(seen)
    gap = open(os.path.join(RE, "win2_merged_gap.out")).read(); g21 = re.search(r"Zavada & Piska 2021 (\d+) of (\d+), \d+ missing", gap).groups(); g6 = re.search(r"Sapozhnikov et al. 2020 (\d+) of (\d+), \d+ missing", gap).groups(); reach = re.search(r"separation up to ([\d.]+) arcsec, \|b\| at least ([\d.]+) deg", gap).groups(); plx6 = float(re.search(r"parallax at least ([\d.]+) mas", gap)[1])
    left = re.search(r"pairs of 2020 missing in the merged list: (\d+); a different partner in a list at hand: (\d+).*?no such reason: (\d+)\n  of these \3: .*?in neither field 0;", gap, re.S).groups(); near21, rival, near6 = map(int, re.search(c["tag"] + rf": {n} new; within the reach of Zavada & Piska 2021: (\d+), of which with a different partner in a full list (\d+); within the reach of Sapozhnikov et al. 2020: (\d+)", gap).groups())
    out2, kept2 = map(int, re.search(r"kept pairs in neither field: (\d+) of (\d+)", gap).groups()); keep = 100 * (1 - out2 / kept2)
    assert rival == 0 and int(left[1]) + int(left[2]) == int(left[0]) and "of these with a different partner in a list at hand: 0" in open(os.path.join(RE, "win2_merged_gap_CONTROL.out")).read() and "KEPT pair of 2020: 767, of which 0 with" in gap and max(fnum(r, "plx") for r in new) < plx6 - 0.2 and round(float(reach[0])) == 15 and round(float(reach[1])) == 25; lit = re.search(r"(\d+) older ids of (\d+) companions searched; failed look-ups 0\nno hit for any older id", open(os.path.join(RE, "win2_literature.out")).read()); assert lit
    nrep = int(re.search(r"the 14 repeats of lane WIN1: found again (\d+)", open(os.path.join(RE, "win2_catalogues.out")).read())[1]); assert nrep == 14 and "found again 0;" in open(os.path.join(RE, "win2_catalogues_DR4ONLY.out")).read()
    # ---- tables of the note
    t = sorted(new, key=lambda r: float(r["ra"])); tn = lambda r: "N" if r["tier"] != "framework_only" else "a0"; tc = lambda r: tn(r) + (" c" if r["third_sid"] in CL else ""); inc = [r for r in t if r["third_sid"] in CL]; nc = len(inc)
    if two: raw_csv(f("table_new.csv"), [[r["name"], r["third_sid"], r["sid_A"], f"{fnum(r, 'ra'):.5f}", f"{fnum(r, 'dec'):.5f}", f"{fnum(r, 'G'):.2f}", f"{fnum(r, 'plx'):.3f}", f"{fnum(r, 'th_min'):.2f}", f"{fnum(r, 'sep_AU'):.0f}", f"{fnum(r, 'v_ratio'):.2f}", tc(r)] for r in t])
    else: raw_csv(f("table_new.csv"), [[r["third_sid"], r["sid_A"], f"{fnum(r, 'ra'):.5f}", f"{fnum(r, 'dec'):.5f}", f"{fnum(r, 'G'):.2f}", f"{fnum(r, 'plx'):.3f}", f"{fnum(r, 'th_min'):.2f}", f"{fnum(r, 'sep_AU'):.0f}", f"{fnum(r, 'v_ratio'):.2f}", tc(r)] for r in t])
    pretty = lambda s: s.replace("Piska", "Píška").replace("Jimenez", "Jiménez").replace("Gonzalez", "González").replace("Lepine", "Lépine")
    def where(r):
        out = {}
        for x in LI:
            if x["dr4_source_id"] == r["third_sid"] and x["grade"] != "other": out.setdefault(x["publication"], []).append(", ".join(q for q in (x["detail"], "with another star" if x["listed_with"] == "another star" else "") if q))
        return pretty("; ".join(k + (": " + " / ".join(dict.fromkeys(v)) if any(v) else "") for k, v in out.items()))
    LB = lambda g: [([r["name"]] if two else []) + [r["third_sid"], f"{fnum(r, 'G'):.2f}", f"{fnum(r, 'th_min'):.2f}", f"{fnum(r, 'sep_AU'):.0f}", where(r)] for r in sorted(g, key=lambda r: float(r["ra"]))]
    raw_csv(f("table_vetted.csv"), LB(known)); raw_csv(f("table_candidate.csv"), LB(cand))
    if two: open(f("table_withdrawn_v1_1.csv"), "w", encoding="utf-8").write(open(os.path.join(W14, "note/table_withdrawn_v1_1.csv"), encoding="utf-8").read())
    lists_rows = ",\n  ".join(f"[{PUB[k][0].replace('&', chr(38))}], [{PUB[k][1]}], [{sum('known' in v for v in by[k].values())}], [{sum('known' not in v for v in by[k].values())}]" for k in hit)
    none_txt = "; ".join(PUB[k][0] for k in none)

    # ---- figures
    ov = f"{REC}_overview_{c['vf']}.png"; overview(f(ov), F, new, listed, len(F))
    ex = []; free = [r for r in new if tn(r) == "N" and r["third_sid"] not in CL]   # the examples: Newtonian-bound, not in a cluster
    for what, g, key in (("brightest", free, lambda r: fnum(r, "G")), ("nearest", free, lambda r: -fnum(r, "plx")), ("widest", free, lambda r: -fnum(r, "sep_AU")), ("most tightly bound", free, lambda r: fnum(r, "v_ratio"))):
        ex.append((what, next(r for r in sorted(g, key=key) if r not in [x for _, x in ex])))
    slug = lambda r: (r["name"].lower().replace(" ", "-") + "-" if two else "wbc16-") + f"gaia-dr4-{r['third_sid']}.jpg"; label = lambda r: (f"{r['name']}, " if two else "") + f"Gaia DR4 {r['third_sid']}"; pt = [(fnum(r, "sep_AU"), fnum(r, "v_rel")) for r in new]
    tmp = tempfile.mkdtemp(prefix=f"{REC}_figs_", dir=os.environ.get("WIN2_TMP")); jobs = [(r, V, M[r["third_sid"]], [q for q, x in zip(pt, new) if x is not r], os.path.join(tmp, slug(r)), label(r)) for r in new]
    with mp.get_context("spawn").Pool(4) as pool: pool.map(star_figure, jobs, chunksize=4)
    for x in os.listdir(D):
        if x.endswith(".jpg"): os.remove(f(x))   # example figures of an earlier build of this folder
    for _, r in ex: open(f(slug(r)), "wb").write(open(os.path.join(tmp, slug(r)), "rb").read())

    # ---- the note
    old = open(c["oldnote"], encoding="utf-8").read(); part = lambda a, b: old[old.index("\n= " + a) + 1:old.index("\n= " + b)]
    title = f"{n} uncatalogued co-moving companions of Gaia DR4 " + ("resolved binaries" if two else "stars with astrometric acceleration solutions: candidate hierarchical triples"); live = f"version {c['old']}"
    where_from = ("We searched the Gaia DR4 all-source astrometry around 191,477 resolved binaries of the Gaia DR4 `nss_resolved_pair` table (parallax 5–10 mas, separations 20–5,000 AU) for co-moving third stars. In 46 of its 192 sky chunks,"
                  if two else "We searched Gaia DR4 for co-moving companions of the 60,261 stars at parallax 5–10 mas whose DR4 astrometry needs an acceleration (or jerk) solution, the signature of an unseen close companion.")
    big = hit[0]; also = "most of them" if len(sid(big) & {r["third_sid"] for r in known}) * 2 > len(known) else "many of them"
    abstract = (f"{where_from} {tot} {'companions pass' if two else 'co-moving companions pass'} our checks of parallax, motion, imaging and chance alignment. {live[0].upper() + live[1:]} called all {tot} uncatalogued. *That was wrong: {m} of the {tot} had been listed before.* "
                f"{len(known)} are in a catalogue that vetted the system" + (f", {also} among the resolved triples of Shariat et al. 2025" if two else "") + f", and {len(cand)} more are only in lists of unvetted or candidate systems. "
                f"*{n} companions are in none of the {nl} lists we have now checked:* {nN} are bound in projection by the Newtonian escape speed, and {nF} only by the higher escape speed of the a#sub[0] line (Section 2), which is no evidence for that law (Section 5). In {nc} of the {n} systems the companion or its host is a listed member of a star cluster or moving group, where neighbours can share a motion without being bound to each other. The other {m} pass the same checks. The search found them without those lists, so they test it, but they are not new."
                + ("" if two else " Because each host already has an unseen close companion, each system is a candidate hierarchical triple."))
    why = f"""= Correction to {live}

{live[0].upper() + live[1:]} ({c['olddoi']}) said that its {tot} companions were absent from the published catalogues of wide pairs. For {m} of them that is not true. There were two faults, and both are ours:

+ *Identifiers.* The comparison used Gaia DR4 identifiers. The catalogues carry identifiers from DR1, DR2 or EDR3, and a star's identifier can change from one release to the next: {dr2_diff} of the {tot} companions have another identifier in DR2{f", and {chain_diff} in DR3" if chain_diff else ""}. This hid {words(len(seen)) if len(seen) < 10 else len(seen)} repeats in catalogues that we had searched.
+ *Lists not searched.* The other {rest} repeats are only in lists that we had not searched: the resolved triples and quadruples of Shariat et al. 2025, SUPERWIDE's table of unvetted pairs, the pair and trinary candidates of Zavada & Píška, and smaller ones.

*What was done.* Every companion was looked up again in {nl} lists (Table 1), in two ways that do not depend on each other: by all of its Gaia identifiers (DR4, and the DR3 and DR2 identifiers that Gaia's own cross-match tables give), and by its position, moved to each list's epoch, within 1″ (2″ to 5″ for lists with older positions) and with a matching magnitude where the list gives one. The pairs of Zavada & Píška 2021 and of Sapozhnikov et al. 2020 were read from a merged list that has identifiers only. A companion counts as listed if any list has it as a member of a pair, triple or quadruple, vetted or not, with our host or with another star. The older identifiers of the {lit[2]} companions of both our records whose identifier changed were also searched in Zenodo and OpenAlex, with no hit.

*Controls.* With all positions moved by 60″ and all identifiers altered, the search finds nothing. With DR4 identifiers alone it finds none of the {nrep} repeats that brought this fault to light. A second code, written separately, searched {len(SECOND)} of the {nl} lists and finds the same {m} stars and no others.

*Washington Double Star Catalog.* It was searched again too. The published check compared its angles only with the direction from the host to the companion, but the catalogue normally measures from the brighter star, and {sum(map(bright, P))} of the {tot} companions are brighter than their hosts. Searched in both directions, with the first and the last measurement of each pair, the VizieR edition of October 2026 has no entry that fits any of the {tot}. As a control, the same code recovers the {wctl[0]} pairs that our two published checks had removed, also with host and companion swapped.

#block(breakable: false)[#table(columns: (3.2fr, 0.8fr, 1.1fr, 1fr), stroke: 0.4pt + gray, inset: 4pt, align: (left, right, right, right),
  table.header([*companions of {live}*], [*stars*], [*Newtonian-bound*], [*a#sub[0] line only*]),
  [in none of the {nl} lists: *still new*], [*{n}*], [*{nN}*], [*{nF}*],
  [only in lists of unvetted or candidate systems (Appendix B)], [{len(cand)}], [{nw(cand)}], [{len(cand) - nw(cand)}],
  [in a catalogue that vetted the system (Appendix B)], [{len(known)}], [{nw(known)}], [{len(known) - nw(known)}],
  [total], [{tot}], [{nw(P)}], [{tot - nw(P)}],
)]
"""
    if two:
        nick = {r["name"]: r for r in P if not r["name"].startswith("Zimmerman")}; wh = lambda k: "; ".join(sorted({x["publication"] for x in LI if x["name"] == k and x["grade"] != "other"}, key=list(PUB).index))
        assert all(r in listed for r in nick.values())
        why += f"""
*Left out by mistake.* Version 1.1 also leaves out ten companions because a look-up in Pan-STARRS had failed (Section 3). They are not in the present list either.

*Named stars.* None of the four nicknamed companions is new. Bandit (HD 108973) is in {wh('Bandit').replace('; ', ' and ')}, Smokey in {wh('Smokey').replace('; ', ' and ')}, Crispy Chicken in {wh('Crispy Chicken').replace('; ', ' and ')}'s unvetted pairs, and Fried Okra in {wh('Fried Okra').replace('; ', ' and ')}'s unvetted pairs. They pass every other check, so every star keeps its informal name, but a name here is only a label of this search. It is not a claim of discovery, and it is not an IAU or WDS designation.
"""
    t1 = f"""
#figure(table(columns: (2.6fr, 2.2fr, 0.7fr, 0.9fr), stroke: 0.4pt + gray, inset: 3.5pt, align: (left, left, right, right),
  table.header([*list*], [*what it holds*], [*vetted*], [*candidate only*]),
  {lists_rows},
), caption: [Table 1. Lists that hold any of the {tot} companions, and how many. A companion can be in several.], supplement: none)

None of the {tot} is counted from the other {len(none)}: {none_txt}. {"Oh et al. and Jiménez-Esteban et al. list groups of stars many parsecs across; membership of such a group is noted in the tables but not counted." } SIMBAD was searched on 18 December 2026, for version 1.0.
"""
    if two:
        checks = part("Checks", "The named companions"); a, b = checks.index("  [*pass every check*]"), checks.index("*Decoy control.*")
        checks = checks[:a] + f"  [*version 1.1: pass every check above*], [*{tot}*],\n  [Catalogue recheck (version 1.2): listed before in at least one of the {nl} lists], [{m}],\n  [*in none of them*], [*{n}*],\n)\n\n" + checks[b:]
        checks = checks.replace("was added afterwards, and it can only remove stars.", "was added afterwards, and so was the catalogue recheck of version 1.2. Both can only remove stars.")
        i = checks.index("*SIMBAD.*"); checks = checks[:i]
        ps = [r for r in rd(os.path.join(RE, "win2_ps1_recheck.csv")) if r["list"] == c["tag"] and r["earlier"] == "NO_DETECTION" and not r["also_removed_for"]]; back = sum(r["now"] == "CONSISTENT" for r in ps); assert back == 10
        for a, b in (("[16 inconsistent, 12 not detected]", f"[16 inconsistent, 12 not detected, {words(back)} of these by mistake (see below)]"), ("They are removed here, not judged false.", f"They are removed here, not judged false. Of the {len(ps)} companions removed as not detected, {words(back)} were removed by mistake, because the first look-ups had failed: asked again on 22 December 2026, the Pan-STARRS archive has them at the expected places (`win2_ps1_recheck.csv` in the archive). They stay out of this list, because the later checks were not made for them.")):
            assert checks.count(a) == 1, a; checks = checks.replace(a, b)
    else:
        checks = part("Checks", "Limits"); a, b = checks.index("  [*pass every check*]"), checks.index("*Decoy control.*")
        checks = checks[:a] + f"  [*version 1.0: pass every check above*], [*{tot}*],\n  [Catalogue recheck (version 1.1): listed before in at least one of the {nl} lists], [{m}],\n  [*in none of them*], [*{n}*],\n)\n\n" + checks[b:]
        i = checks.index("*SIMBAD.*"); checks = checks[:i]
    assert "afterwards, and so was" in checks or not two
    hd = f"  [*check ({len(F)} candidates in)*], [*removed*],\n"; assert checks.count(hd) == 1, checks[:900]; checks = checks.replace(hd, "  table.header(" + hd.strip().rstrip(",") + "),\n")
    a, b = checks.index("#table("), checks.index("*Decoy control.*"); checks = checks[:a] + "#block(breakable: false)[" + checks[a:b].rstrip() + "]\n\n" + checks[b:]
    fig1 = f"""*SIMBAD.* {n - simb} of the {n} have no SIMBAD object within 3″; {simb} have one, with no double-star designation.

#figure(image("{ov}", width: 100%),
  caption: [Left: relative speed on the sky, divided by the Newtonian escape speed, against projected separation for all {len(F)} candidates. Blue circles: in none of the lists checked. Orange squares: listed before. Grey crosses: removed by an earlier check. Right: the {n} and the {m} on the sky.])

*Radial velocities.* {live[0].upper() + live[1:]} used none. Gaia DR4 has a usable velocity for the companion and for its host in {len(rvA)} of the {tot} systems, and the two agree in {'all of these' if len(rvG) == len(rvA) else f'{len(rvG)} of these'}. Among the {n} new companions it is {len(rvng)} of {len(rvn)}. "Agree" means within 3σ + 1 km/s, plus the orbital speed of the host pair where only one of its stars has a velocity{'' if two else '; one system of the version 1.0 list agrees only within its escape speed'}.""" + (
        f""" The one that does not agree is Zimmerman 266 (Gaia DR4 1967171682449670016): −59.2 ± 1.3 km/s against −49.0 ± 0.7 km/s for its host pair. The host's own velocities are unreliable, because star A varies and stars A and B differ by 10 km/s. It stays in the list with this flag, now among the companions listed before.""" if two else " The unseen inner companion can shift the host's velocity, and this was not removed.") + "\n"
    head = "[*name*], " if two else ""
    exrows = ",\n  ".join(f"[{w}], " + (f"[{r['name']}], " if two else "") + f"[{r['third_sid']}], [{fnum(r, 'G'):.2f}], [{1000 / fnum(r, 'plx'):.0f}], [{fnum(r, 'th_min'):.2f}], [{com(fnum(r, 'sep_AU'))}], [{fnum(r, 'v_ratio'):.3f}]" for w, r in ex)
    examples = f"""
= Examples

The {n} companions have G = {rng(new, 'G', '{:.1f}')} and lie {rng(new, 'th_min', '{:.1f}')}″ ({com(min(fnum(r, 'sep_AU') for r in new))} to {com(max(fnum(r, 'sep_AU') for r in new))} AU in projection) from their hosts, at {com(1000 / max(fnum(r, 'plx') for r in new))} to {com(1000 / min(fnum(r, 'plx') for r in new))} pc. Four of the {len(free)} that are Newtonian-bound and not in a listed cluster or moving group:

#block(breakable: false)[#table(columns: {8 if two else 7}, stroke: 0.4pt + gray, inset: 3.5pt, align: (left,{' left,' if two else ''} right, right, right, right, right, right),
  [*of these, the*], {head}[*Gaia DR4*], [*G*], [*d (pc)*], [*θ (″)*], [*s (AU)*], [*v/v#sub[esc]*],
  {exrows},
)]

#grid(columns: 2, gutter: 6pt,
  {', '.join(f'image("{slug(r)}")' for _, r in ex)})
#text(size: 8.5pt)[*Figure 2.* The four examples in the order of the table. Left of each pair: the system on the sky, with Gaia DR4 proper motions as arrows. Right: relative speed against projected separation, with the escape speeds for the system's mass; grey dots are the other companions listed as new. The archive holds this figure for all {n}.]
"""
    hc = lambda g, k: sum(HM[r["third_sid"]]["group_centre_of_mass"] == k for r in new if N_TIER[r["tier"]] == g); ch = lambda g: sorted({r["sid_A"]: float(HM[r["third_sid"]]["host_velocity_change"]) for r in g}.values()); a0g = [r for r in new if r["tier"] == "framework_only"]
    if two: moves = (f"- *The host stars move too.* The groups compare a companion with the nearer host star, which itself circles its partner. Compared with the centre of mass of the host pair instead (masses estimated from brightness), {hc('a0_line_only', 'newtonian_bound')} of the {nF} companions of the a#sub[0] group are ordinary Newtonian companions, {hc('a0_line_only', 'a0_line_only')} stay between the two limits and {hc('a0_line_only', 'neither')} exceed both. "
                     f"Of the {nN} in the Newtonian group, {hc('newtonian_bound', 'newtonian_bound')} stay below the limit, {hc('newtonian_bound', 'a0_line_only')} fall between the two and {hc('newtonian_bound', 'neither')} exceed both. The a#sub[0] group is therefore no evidence for that law. The star lists give both readings.\n")
    else: moves = (f"- *The host stars move too.* Each host circles an unseen partner, and the groups do not allow for it. By Gaia's own acceleration solutions the velocity of the {len(ch(P))} hosts on the sky changed by {ch(P)[0]:.2f} to {ch(P)[-1]:.1f} km/s (median {np.median(ch(P)):.1f}) in the 5.5 years of DR4. The {nF} companions of the a#sub[0] group exceed the Newtonian limit by at most {max(fnum(r, 'v_rel') - fnum(r, 'v_esc') for r in a0g):.2f} km/s, "
                   f"while the velocities of their hosts changed by {ch(a0g)[0]:.1f} to {ch(a0g)[-1]:.1f} km/s. That group is therefore no evidence for that law. The star lists give this change for each host.\n")
    limits = f"""
= Limits

- Boundness is projected and two-dimensional, except where radial velocities are given above.
- "Uncatalogued" means: in none of the {nl} lists named here, not in the Washington Double Star Catalog as a companion of its host, as of {DATE}, and with no double-star entry in SIMBAD on 18 December 2026. Other lists may exist.
- *Two lists were read only in part,* through the public merged list of Zavada & Píška, which leaves out some pairs. It has {com(int(g6[0]))} of the {com(int(g6[1]))} pairs of Sapozhnikov et al. 2020, but those lie within 100 pc and the {n} companions lie farther away. It has {com(int(g21[0]))} of the {com(int(g21[1]))} pairs of Zavada & Píška 2021, which reach up to 15″ at galactic latitudes above 25°; {words(near21)} of the {n} companions are in that range. The merged list seems to leave out a pair where another of its source lists gives one of the two stars a different partner. The pairs of 2020, which we read in full, support this: of the {com(int(left[0]))} that it leaves out, {com(int(left[1]))} have such a partner in the lists at hand, and the other {com(int(left[2]))} all lie in the range of the two lists read in part, against {keep:.0f} % of the pairs that it keeps. For these companions and their hosts we know of no such partner, so we expect none of them among the missing pairs. That is an inference; only the full lists can show it.
""" + (f"- For {merged3} of the {n}, Gaia DR3 does not separate all three stars. Lists of triples made from DR3 could not contain these systems as triples.\n" if two else "- The unseen inner companion adds mass, so the true escape speeds are higher than those used here.\n") + (
        "") + f"""- *Clusters.* Stars of one cluster share a motion without orbiting each other, and the decoy control, which shifts the motion by 10 or 20 km/s, cannot tell the two apart. In {nc} of the {n} systems the companion or its host is a listed member of a star cluster or moving group (Hunt & Reffert 2024, A&A 686, A42): {'; '.join(sorted({group(r) for r in inc}))}. They are marked c in Appendix A.
- The {nF} companions bound only on the a#sub[0] line depend on the gravity law assumed and on the unknown separation along the line of sight. They are listed as co-moving companions first.
""" + ("- Parts of the search that finished after 18 December 2026 are not included.\n" if two else "- No names are proposed here.\n")
    limits = limits.replace("They are listed as co-moving companions first.\n", "They are listed as co-moving companions first.\n" + moves); assert limits.count("The host stars move too") == 1
    data = f"""
= Data and reproducibility

`{REC}_new_{c['vf']}.csv` holds the {n} companions, `{REC}_listed_before_{c['vf']}.csv` the {m} listed before, with every list that has them. Both give the exact DR4, DR3 and DR2 identifiers as text. The archive adds the catalogue recheck (scripts, identifier chains, every matching row, controls), the radial velocities, the source of this note, a figure for each of the {n}, and all files of {live} except its star figures. Data: ESA Gaia DR4, DR3 and DR2 (ESA Gaia archive); the lists of Table 1 (VizieR, CfA mirror, and their authors' pages); Washington Double Star Catalog, Pan-STARRS DR2 and SIMBAD (CfA mirrors); Zenodo and OpenAlex. Analysis by the author with AI coding assistants (Anthropic Claude, DeepSeek).
"""
    cols = ("11", "[*name*], [*Gaia DR4 (C)*], [*host A*]") if two else ("10", "[*Gaia DR4 (C)*], [*host*]"); hdr = ("[*name*], " if two else "") + "[*Gaia DR4 (C)*], [*G*], [*θ (″)*], [*s (AU)*], [*listed in*]"; lc = ("auto, " if two else "") + "auto, auto, auto, auto, 1fr"; la = ("left, " if two else "") + "right, right, right, right, left"
    app = f"""
#set heading(numbering: none)
= Appendix A: the {n} companions in none of the lists checked

N: Newtonian-bound; a0: bound only on the a#sub[0] line; c: companion or host is a listed member of a cluster or moving group. Positions ICRS at J2017.5 (Gaia DR4); θ {'to the nearer host component; host A as listed in Gaia DR4 `nss_resolved_pair`' if two else 'and s from the host'}.

#set text(size: 6.6pt)
#table(columns: {cols[0]}, stroke: 0.3pt + gray, inset: 2pt, align: right,
  table.header({cols[1]}, [*RA (°)*], [*Dec (°)*], [*G*], [*ϖ (mas)*], [*θ (″)*], [*s (AU)*], [*v/v#sub[esc]*], [*tier*]),
  ..csv("table_new.csv").flatten())
#set text(size: 10pt)

= Appendix B: the {m} companions listed before

*In a catalogue that vetted the system ({len(known)}).* "With another star" means that the list pairs the companion with a star that is not our host.

#set text(size: 6.6pt)
#table(columns: ({lc}), stroke: 0.3pt + gray, inset: 2pt, align: ({la}),
  table.header({hdr}),
  ..csv("table_vetted.csv").flatten())
#set text(size: 10pt)

*Only in lists of unvetted or candidate systems ({len(cand)}).*

#set text(size: 6.6pt)
#table(columns: ({lc}), stroke: 0.3pt + gray, inset: 2pt, align: ({la}),
  table.header({hdr}),
  ..csv("table_candidate.csv").flatten())
""" + (("#set text(size: 10pt)\n\n" + old[old.index("= Appendix B: the 42 stars"):].replace("= Appendix B:", "= Appendix C:").replace("\n#table(columns: 6", "\n#set text(size: 6.6pt)\n#table(columns: 6")) if two else "")
    page = f"""#set document(title: "{title}", author: "Carl Zimmerman")
#set page(paper: "a4", margin: (x: 2cm, y: 2cm), numbering: "1")
#set text(font: "New Computer Modern", size: 10pt)
#set par(justify: true)
#set heading(numbering: "1.")

#align(center)[
  #text(size: 15pt, weight: "bold")[{title}]
  #v(4pt)
  Carl Zimmerman (Briar Creek Tech, independent researcher) \\
  {DATE} · version {c['v']} (corrects {live}: {m} of its {tot} companions had been listed before)
]

#v(6pt)
#block(inset: 8pt, stroke: 0.5pt + gray, radius: 3pt)[*Abstract.* {abstract}]

{why}{t1}
{part('Search', 'Checks').rstrip()}

{checks.rstrip()}

{fig1}{examples}{limits}{data}{app}"""
    open(f("NOTE.typ"), "w", encoding="utf-8").write(page); q = subprocess.run(["typst", "compile", "--creation-timestamp", "1797915600", f("NOTE.typ"), f("NOTE.pdf")], capture_output=True, text=True)
    if q.returncode or q.stderr.strip(): sys.exit("typst: " + q.stderr[:3000])

    # ---- metadata and archive
    om = json.load(open(c["oldmeta"]))["metadata"]; plain = lambda s: s.replace("*", "").replace("#sub[0]", "0").replace("`", "").replace("&", "&amp;")
    desc = (f"<p><b>Correction (version {c['v']}).</b> Version {c['old']} called all {tot} of its companions uncatalogued. That was wrong: {m} of them had been listed before. The comparison had used Gaia DR4 identifiers against catalogues that carry older ones, and several lists had not been searched. "
            f"Every companion has now been looked up in {nl} lists by its DR4, DR3 and DR2 identifiers and by position. {len(known)} are in a catalogue that vetted the system, {len(cand)} only in lists of unvetted or candidate systems, and <b>{n} are in none of them</b> ({nN} Newtonian-bound in projection, {nF} only on the a0 line). "
            f"The {m} pass the same checks and were found without those lists, but they are not new.</p>"
            + (f"<p>Version {c['old']} also left out {words(back)} companions by mistake, because a look-up in Pan-STARRS had failed (Section 3 of the note). They are not in this version either, because the later checks were not made for them.</p>" if two else "")
            + f"<p>{plain(abstract)}</p>"
            + ("<p>None of the four nicknamed stars (Bandit = HD 108973, Smokey, Crispy Chicken, Fried Okra) is new. Every star keeps its informal name as a label of this search; no name is an IAU or WDS designation.</p>" if two else "")
            + f"<p>Limits: boundness is projected and two-dimensional, except for the {len(rvn)} of the {n} whose radial velocities could be compared ({len(rvng)} agree). \"Uncatalogued\" means in none of the lists named in the note, as of {DATE}; two of those lists could be read only in part, and the note says why none of the {n} is expected in the rest. In {nc} of the {n} systems the companion or its host is a listed member of a star cluster or moving group. The speeds include the host star's own orbit around its partner, so the group bound only on the a0 line is no evidence for that law.</p>"
            f"<p>Files: the note (PDF); {REC}_new_{c['vf']}.csv (the {n}); {REC}_listed_before_{c['vf']}.csv (the {m}, with every list that has them); and an archive with the recheck, the radial velocities, the note source, a figure for each of the {n}, and the files of version {c['old']}. Data: ESA Gaia DR4, DR3 and DR2, the lists named in the note, Washington Double Star Catalog, Pan-STARRS DR2, SIMBAD. Analysis by the author with AI coding assistants (Anthropic Claude, DeepSeek).</p>")
    md = dict(om); md.update(title=title, version=c["v"], description=desc, keywords=[k for k in om["keywords"] if k not in ("HD 108973", "correction", "discovery")] + ["correction"])
    if not two:   # the reference to the 262 list: its permanent DOI, which leads to the newest version, instead of the version that is corrected too
        assert [x["identifier"] for x in md["related_identifiers"]] == ["10.5281/zenodo.25397900"]; md["related_identifiers"] = [dict(md["related_identifiers"][0], identifier="10.5281/zenodo.25392990")]
    json.dump(dict(metadata=md, built_from=dict(record=f"NEW VERSION of deposition {c['oldid']} ({c['olddoi']})", tables="closure_2026_12_21/WIN2_corrected_records/catalogue_recheck", deposited=False)), open(f("zenodo.json"), "w", encoding="utf-8"), indent=1, ensure_ascii=False)
    readme = f"""# {title}

Archive of version {c['v']}. It corrects version {c['old']} ({c['olddoi']}): {m} of its {tot} companions had been listed before. {n} are in none of the {nl} lists checked.

- `{REC}_new_{c['vf']}.csv`, `{REC}_listed_before_{c['vf']}.csv`: the two star lists, with exact DR4, DR3 and DR2 identifiers as text
- `figures/`: one figure for each of the {n}
- `note/`: the typst source of the note, its tables and its figures
- `catalogue_recheck/`: scripts, identifier chains, matching rows and controls of the recheck; `win2_status.csv` has one row per star, `win2_listings.csv` one row per star and list. The catalogues themselves are not included; the scripts name them.
- `radial_velocities/`: the check with Gaia DR4 radial velocities
- `{c['prefix']}`: every file of the version {c['old']} archive except its star figures, unchanged. Its statement that the companions are uncatalogued is withdrawn by this version.

The tier `newtonian_bound` was called `clean_pending_simbad` in earlier versions, and `a0_line_only` was called `framework_only`.
"""
    ent = {"README.md": readme.encode()}; rdb = lambda p: open(p, "rb").read()
    for x in (f"{REC}_new_{c['vf']}.csv", f"{REC}_listed_before_{c['vf']}.csv"): ent[x] = rdb(f(x))
    for x in sorted(os.listdir(tmp)): ent["figures/" + x] = rdb(os.path.join(tmp, x))
    for x in sorted(os.listdir(D)):
        if x.endswith((".typ", ".jpg", ".png")) or (x.startswith("table_") and x.endswith(".csv")): ent["note/" + x] = rdb(f(x))
    ent["note/win2_star_notes.py"] = rdb(os.path.abspath(__file__))
    for x in sorted(os.listdir(RE)):
        if x.endswith((".py", ".csv", ".out")): ent["catalogue_recheck/" + x] = rdb(os.path.join(RE, x))
    for x in sorted(os.listdir(W17)):
        if x.startswith("WBC17_") and x.endswith((".py", ".csv", ".png")) or x == "FROZEN_CRITERIA.md": ent["radial_velocities/" + x] = rdb(os.path.join(W17, x))
    z = zipfile.ZipFile(c["oldzip"])
    for x in z.namelist():
        if not x.startswith("figures/"): ent[c["prefix"] + x] = z.read(x)
    with zipfile.ZipFile(f(f"{REC}_{c['vf']}_archive.zip"), "w") as out:
        for k, b in ent.items(): zi = zipfile.ZipInfo(k, date_time=(2026, 12, 22, 0, 0, 0)); zi.compress_type = zipfile.ZIP_DEFLATED; out.writestr(zi, b)
    for x in os.listdir(tmp): os.remove(os.path.join(tmp, x))
    os.rmdir(tmp); pages = subprocess.run(["pdfinfo", f("NOTE.pdf")], capture_output=True, text=True).stdout.split("Pages:")[1].split()[0]
    print(f"{REC} version {c['v']}: {tot} = {n} new ({nN} + {nF}) + {len(cand)} candidate + {len(known)} vetted; {len(rvng)} of {len(rvn)} new velocities agree; note {pages} pages; archive {len(ent)} files, {os.path.getsize(f(REC + '_' + c['vf'] + '_archive.zip'))} bytes")


if __name__ == "__main__":
    if len(sys.argv) != 2 or sys.argv[1] not in CFG: sys.exit(__doc__)
    main(sys.argv[1])
