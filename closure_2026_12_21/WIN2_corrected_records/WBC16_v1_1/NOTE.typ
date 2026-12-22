#set document(title: "42 uncatalogued co-moving companions of Gaia DR4 stars with astrometric acceleration solutions: candidate hierarchical triples", author: "Carl Zimmerman")
#set page(paper: "a4", margin: (x: 2cm, y: 2cm), numbering: "1")
#set text(font: "New Computer Modern", size: 10pt)
#set par(justify: true)
#set heading(numbering: "1.")

#align(center)[
  #text(size: 15pt, weight: "bold")[42 uncatalogued co-moving companions of Gaia DR4 stars with astrometric acceleration solutions: candidate hierarchical triples]
  #v(4pt)
  Carl Zimmerman (Briar Creek Tech, independent researcher) \
  22 December 2026 · version 1.1 (corrects version 1.0: 56 of its 98 companions had been listed before)
]

#v(6pt)
#block(inset: 8pt, stroke: 0.5pt + gray, radius: 3pt)[*Abstract.* We searched Gaia DR4 for co-moving companions of the 60,261 stars at parallax 5–10 mas whose DR4 astrometry needs an acceleration (or jerk) solution, the signature of an unseen close companion. 98 co-moving companions pass our checks of parallax, motion, imaging and chance alignment. Version 1.0 called all 98 uncatalogued. *That was wrong: 56 of the 98 had been listed before.* 23 are in a catalogue that vetted the system, and 33 more are only in lists of unvetted or candidate systems. *42 companions are in none of the 29 lists we have now checked:* 37 are bound in projection by the Newtonian escape speed, and 5 only by the higher escape speed of the a#sub[0] line (Section 2), which is no evidence for that law (Section 5). In 11 of the 42 systems the companion or its host is a listed member of a star cluster or moving group, where neighbours can share a motion without being bound to each other. The other 56 pass the same checks. The search found them without those lists, so they test it, but they are not new. Because each host already has an unseen close companion, each system is a candidate hierarchical triple.]

= Correction to version 1.0

Version 1.0 (10.5281/zenodo.25400156) said that its 98 companions were absent from the published catalogues of wide pairs. For 56 of them that is not true. There were two faults, and both are ours:

+ *Identifiers.* The comparison used Gaia DR4 identifiers. The catalogues carry identifiers from DR1, DR2 or EDR3, and a star's identifier can change from one release to the next: 16 of the 98 companions have another identifier in DR2, and 9 in DR3. This hid 11 repeats in catalogues that we had searched.
+ *Lists not searched.* The other 45 repeats are only in lists that we had not searched: the resolved triples and quadruples of Shariat et al. 2025, SUPERWIDE's table of unvetted pairs, the pair and trinary candidates of Zavada & Píška, and smaller ones.

*What was done.* Every companion was looked up again in 29 lists (Table 1), in two ways that do not depend on each other: by all of its Gaia identifiers (DR4, and the DR3 and DR2 identifiers that Gaia's own cross-match tables give), and by its position, moved to each list's epoch, within 1″ (2″ to 5″ for lists with older positions) and with a matching magnitude where the list gives one. The pairs of Zavada & Píška 2021 and of Sapozhnikov et al. 2020 were read from a merged list that has identifiers only. A companion counts as listed if any list has it as a member of a pair, triple or quadruple, vetted or not, with our host or with another star. The older identifiers of the 23 companions of both our records whose identifier changed were also searched in Zenodo and OpenAlex, with no hit.

*Controls.* With all positions moved by 60″ and all identifiers altered, the search finds nothing. With DR4 identifiers alone it finds none of the 14 repeats that brought this fault to light. A second code, written separately, searched 28 of the 29 lists and finds the same 56 stars and no others.

*Washington Double Star Catalog.* It was searched again too. The published check compared its angles only with the direction from the host to the companion, but the catalogue normally measures from the brighter star, and 36 of the 98 companions are brighter than their hosts. Searched in both directions, with the first and the last measurement of each pair, the VizieR edition of October 2026 has no entry that fits any of the 98. As a control, the same code recovers the 25 pairs that our two published checks had removed, also with host and companion swapped.

#block(breakable: false)[#table(columns: (3.2fr, 0.8fr, 1.1fr, 1fr), stroke: 0.4pt + gray, inset: 4pt, align: (left, right, right, right),
  table.header([*companions of version 1.0*], [*stars*], [*Newtonian-bound*], [*a#sub[0] line only*]),
  [in none of the 29 lists: *still new*], [*42*], [*37*], [*5*],
  [only in lists of unvetted or candidate systems (Appendix B)], [33], [30], [3],
  [in a catalogue that vetted the system (Appendix B)], [23], [21], [2],
  [total], [98], [88], [10],
)]

#figure(table(columns: (2.6fr, 2.2fr, 0.7fr, 0.9fr), stroke: 0.4pt + gray, inset: 3.5pt, align: (left, left, right, right),
  table.header([*list*], [*what it holds*], [*vetted*], [*candidate only*]),
  [Zavada & Píška 2020, AJ 159, 33], [pair candidates, DR2], [0], [24],
  [Zavada & Píška 2021, AJ 163, 33], [pair and trinary candidates, DR2], [0], [15],
  [Shariat, El-Badry & Naoz 2025, PASP 137, 094201], [resolved triples and quadruples, DR3], [7], [7],
  [El-Badry, Rix & Heintz 2021, MNRAS 506, 2269], [pairs, EDR3], [9], [0],
  [Tian et al. 2020, ApJS 246, 4], [pairs, DR2], [8], [0],
  [El-Badry & Rix 2018, MNRAS 480, 4884], [pairs, DR2], [7], [0],
  [Kervella, Arenou & Thévenin 2022, A&A 657, A7], [neighbours of Hipparcos and nearby stars, EDR3], [3], [3],
  [SUPERWIDE: Hartman & Lépine 2020, ApJS 247, 66], [pairs, DR2; vetted and unvetted lists], [2], [3],
  [Nagarajan & El-Badry 2024, PASP 136, 094203], [pairs around DR3 acceleration and orbit solutions], [3], [0],
  [Medan & Lépine 2023, AJ 166, 218], [neighbours closer than 2.5″, EDR3; counted if a likely binary by their own limit], [0], [1],
), caption: [Table 1. Lists that hold any of the 98 companions, and how many. A companion can be in several.], supplement: none)

None of the 98 is counted from the other 19: Multiple Star Catalog: Tokovinin 2018, ApJS 235, 6 (version of December 2023); Andrews, Chanamé & Agüeros 2017, MNRAS 472, 675; Sapozhnikov et al. 2020, Astron. Rep. 64, 756; Jiménez-Esteban et al. 2019, AJ 157, 78; Oh et al. 2017, AJ 153, 257; Moschella et al. 2022, MNRAS 514, 1071; NESSI: Hartman et al. 2025, AJ 170, 91; Gaia Collaboration 2021, A&A 649, A6; Heintz et al. 2022, ApJ 934, 148; González-Payo et al. 2023, A&A 670, A102; Tokovinin 2022, ApJ 926, 1; SLoWPoKES-II: Dhital et al. 2015, AJ 150, 57; SLoWPoKES: Dhital et al. 2010, AJ 139, 2566; GAMBLES: Oelkers et al. 2017, AJ 153, 259; Deacon et al. 2014, ApJ 792, 119; CCDM: Dommanget & Nys 2002, VizieR I/274; Mugrauer 2019, MNRAS 490, 5088; Mugrauer & Michel 2020, AN 341, 996; Mugrauer & Michel 2021, AN 342, 840. Oh et al. and Jiménez-Esteban et al. list groups of stars many parsecs across; membership of such a group is noted in the tables but not counted. SIMBAD was searched on 18 December 2026, for version 1.0.

= Search

*Hosts.* The 60,261 Gaia DR4 sources with an astrometric acceleration or jerk solution in the non-single-star tables and
parallax 5–10 mas. Each is a single Gaia source whose motion curves under the pull of an unseen companion.

*Third stars (WBC15).* Every Gaia DR4 `all_source_astrometry` source within 30,000 AU (projected) of a host, G < 22,
parallax within 3σ of the host, proper-motion difference below 5σ or below the orbital-motion allowance
0.444 ϖ#super[1.5] θ#super[−0.5] + 2σ mas/yr, clean astrometry (DR4 quality flag 0, not unreliable, RUWE ≤ 1.2,
excess noise ≤ 0.5 mas, ipd multi-peak ≤ 10 %, ≥ 30 matched transits), and no NSS solution of its own. Masses from
absolute G. Newtonian-bound if v#sub[rel] < 42.1 (M#sub[tot]/s)#super[1/2] km/s (M in M#sub[☉], s in AU); bound only on the
a#sub[0] line if v#sub[rel] lies between that and √2 · 29.78 (M/s)#super[1/2] (1 + 1/y)#super[1/4] km/s, y = G M/(s#super[2] a#sub[0]),
a#sub[0] = 9.36 × 10#super[−11] m s#super[−2]. The host mass is from its absolute magnitude and does not include its unseen
companion, so the escape speeds are lower limits. WBC15 removed stars matched by Gaia id to published wide-binary
catalogues, within 5″ of a WDS position, or within 3″ of a González-Payo et al. 2023 entry; 118 remained.

= Checks

The criteria were fixed and committed before any result except an exploratory parallax count.

#block(breakable: false)[#table(columns: (3.2fr, 1fr), stroke: 0.4pt + gray, inset: 4pt,
  table.header([*check (118 candidates in)*], [*removed*]),
  [Parallax: host ϖ/σ ≥ 10 and ≥ 4.5 mas (NSS solution), companion ϖ/σ ≥ 5 (gaia_source), agreement < 3σ with 0.05 mas allowance], [5],
  [WDS: an entry within 60″ of the host whose last separation and position angle match C (|Δsep| ≤ max(1″, 15 %), |ΔPA| ≤ 15°)], [7],
  [SIMBAD (CfA mirror), 3″ around C: double-star designation (`**`, WDS, CCDM)], [1],
  [Gaia DR4 and DR3 id searched as exact strings in Zenodo, OpenAlex and Skydex], [1],
  [Own-field decoy screen: C recovered as bound in a fresh Gaia DR4 cone of its host], [0],
  [Pan-STARRS DR2 within 3″: position consistent with the Gaia DR4 motion], [6],
  [*version 1.0: pass every check above*], [*98*],
  [Catalogue recheck (version 1.1): listed before in at least one of the 29 lists], [56],
  [*in none of them*], [*42*],
)]

*Decoy control.* The identical screen in all 115 host fields with the host proper motion shifted by 10 or 20 km/s in
±RA and ±Dec (8 decoys) gives a mean of 0 chance co-movers per decoy against 124 real bound rows. Every target
was recovered in its own fresh field. The test establishes co-motion; it does not decide which gravity law binds the pairs.

*SIMBAD.* 24 of the 42 have no SIMBAD object within 3″; 18 have one, with no double-star designation.

#figure(image("WBC16_overview_v1_1.png", width: 100%),
  caption: [Left: relative speed on the sky, divided by the Newtonian escape speed, against projected separation for all 118 candidates. Blue circles: in none of the lists checked. Orange squares: listed before. Grey crosses: removed by an earlier check. Right: the 42 and the 56 on the sky.])

*Radial velocities.* Version 1.0 used none. Gaia DR4 has a usable velocity for the companion and for its host in 16 of the 98 systems, and the two agree in all of these. Among the 42 new companions it is 5 of 5. "Agree" means within 3σ + 1 km/s, plus the orbital speed of the host pair where only one of its stars has a velocity; one system of the version 1.0 list agrees only within its escape speed. The unseen inner companion can shift the host's velocity, and this was not removed.

= Examples

The 42 companions have G = 11.5 to 20.5 and lie 1.8 to 212.7″ (277 to 28,478 AU in projection) from their hosts, at 112 to 202 pc. Four of the 28 that are Newtonian-bound and not in a listed cluster or moving group:

#block(breakable: false)[#table(columns: 7, stroke: 0.4pt + gray, inset: 3.5pt, align: (left, right, right, right, right, right, right),
  [*of these, the*], [*Gaia DR4*], [*G*], [*d (pc)*], [*θ (″)*], [*s (AU)*], [*v/v#sub[esc]*],
  [brightest], [6072334679887915904], [12.12], [178], [4.80], [865], [0.959],
  [nearest], [5849893066595895552], [18.57], [112], [7.12], [800], [0.648],
  [widest], [6050634482180904704], [19.49], [134], [212.74], [26,445], [0.338],
  [most tightly bound], [3027216336046660736], [19.07], [176], [11.13], [2,045], [0.025],
)]

#grid(columns: 2, gutter: 6pt,
  image("wbc16-gaia-dr4-6072334679887915904.jpg"), image("wbc16-gaia-dr4-5849893066595895552.jpg"), image("wbc16-gaia-dr4-6050634482180904704.jpg"), image("wbc16-gaia-dr4-3027216336046660736.jpg"))
#text(size: 8.5pt)[*Figure 2.* The four examples in the order of the table. Left of each pair: the system on the sky, with Gaia DR4 proper motions as arrows. Right: relative speed against projected separation, with the escape speeds for the system's mass; grey dots are the other companions listed as new. The archive holds this figure for all 42.]

= Limits

- Boundness is projected and two-dimensional, except where radial velocities are given above.
- "Uncatalogued" means: in none of the 29 lists named here, not in the Washington Double Star Catalog as a companion of its host, as of 22 December 2026, and with no double-star entry in SIMBAD on 18 December 2026. Other lists may exist.
- *Two lists were read only in part,* through the public merged list of Zavada & Píška, which leaves out some pairs. It has 9,504 of the 10,358 pairs of Sapozhnikov et al. 2020, but those lie within 100 pc and the 42 companions lie farther away. It has 898,877 of the 900,842 pairs of Zavada & Píška 2021, which reach up to 15″ at galactic latitudes above 25°; two of the 42 companions are in that range. The merged list seems to leave out a pair where another of its source lists gives one of the two stars a different partner. The pairs of 2020, which we read in full, support this: of the 1,749 that it leaves out, 1,141 have such a partner in the lists at hand, and the other 608 all lie in the range of the two lists read in part, against 59 % of the pairs that it keeps. For these companions and their hosts we know of no such partner, so we expect none of them among the missing pairs. That is an inference; only the full lists can show it.
- The unseen inner companion adds mass, so the true escape speeds are higher than those used here.
- *Clusters.* Stars of one cluster share a motion without orbiting each other, and the decoy control, which shifts the motion by 10 or 20 km/s, cannot tell the two apart. In 11 of the 42 systems the companion or its host is a listed member of a star cluster or moving group (Hunt & Reffert 2024, A&A 686, A42): CWNU 1129 (moving group); HSC 2907 (open cluster); HSC 2919 (open cluster); IC 2602 (open cluster); NGC 2632 (open cluster); OC 0666 (moving group); OCSN 100 (open cluster); OCSN 91 (moving group); OCSN 98 (moving group); UPK 640 (open cluster). They are marked c in Appendix A.
- The 5 companions bound only on the a#sub[0] line depend on the gravity law assumed and on the unknown separation along the line of sight. They are listed as co-moving companions first.
- *The host stars move too.* Each host circles an unseen partner, and the groups do not allow for it. By Gaia's own acceleration solutions the velocity of the 95 hosts on the sky changed by 0.06 to 8.6 km/s (median 1.0) in the 5.5 years of DR4. The 5 companions of the a#sub[0] group exceed the Newtonian limit by at most 0.06 km/s, while the velocities of their hosts changed by 0.7 to 5.2 km/s. That group is therefore no evidence for that law. The star lists give this change for each host.
- No names are proposed here.

= Data and reproducibility

`WBC16_new_v1_1.csv` holds the 42 companions, `WBC16_listed_before_v1_1.csv` the 56 listed before, with every list that has them. Both give the exact DR4, DR3 and DR2 identifiers as text. The archive adds the catalogue recheck (scripts, identifier chains, every matching row, controls), the radial velocities, the source of this note, a figure for each of the 42, and all files of version 1.0 except its star figures. Data: ESA Gaia DR4, DR3 and DR2 (ESA Gaia archive); the lists of Table 1 (VizieR, CfA mirror, and their authors' pages); Washington Double Star Catalog, Pan-STARRS DR2 and SIMBAD (CfA mirrors); Zenodo and OpenAlex. Analysis by the author with AI coding assistants (Anthropic Claude, DeepSeek).

#set heading(numbering: none)
= Appendix A: the 42 companions in none of the lists checked

N: Newtonian-bound; a0: bound only on the a#sub[0] line; c: companion or host is a listed member of a cluster or moving group. Positions ICRS at J2017.5 (Gaia DR4); θ and s from the host.

#set text(size: 6.6pt)
#table(columns: 10, stroke: 0.3pt + gray, inset: 2pt, align: right,
  table.header([*Gaia DR4 (C)*], [*host*], [*RA (°)*], [*Dec (°)*], [*G*], [*ϖ (mas)*], [*θ (″)*], [*s (AU)*], [*v/v#sub[esc]*], [*tier*]),
  ..csv("table_new.csv").flatten())
#set text(size: 10pt)

= Appendix B: the 56 companions listed before

*In a catalogue that vetted the system (23).* "With another star" means that the list pairs the companion with a star that is not our host.

#set text(size: 6.6pt)
#table(columns: (auto, auto, auto, auto, 1fr), stroke: 0.3pt + gray, inset: 2pt, align: (right, right, right, right, left),
  table.header([*Gaia DR4 (C)*], [*G*], [*θ (″)*], [*s (AU)*], [*listed in*]),
  ..csv("table_vetted.csv").flatten())
#set text(size: 10pt)

*Only in lists of unvetted or candidate systems (33).*

#set text(size: 6.6pt)
#table(columns: (auto, auto, auto, auto, 1fr), stroke: 0.3pt + gray, inset: 2pt, align: (right, right, right, right, left),
  table.header([*Gaia DR4 (C)*], [*G*], [*θ (″)*], [*s (AU)*], [*listed in*]),
  ..csv("table_candidate.csv").flatten())
