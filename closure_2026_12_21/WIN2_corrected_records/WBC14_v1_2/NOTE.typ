#set document(title: "128 uncatalogued co-moving companions of Gaia DR4 resolved binaries", author: "Carl Zimmerman")
#set page(paper: "a4", margin: (x: 2cm, y: 2cm), numbering: "1")
#set text(font: "New Computer Modern", size: 10pt)
#set par(justify: true)
#set heading(numbering: "1.")

#align(center)[
  #text(size: 15pt, weight: "bold")[128 uncatalogued co-moving companions of Gaia DR4 resolved binaries]
  #v(4pt)
  Carl Zimmerman (Briar Creek Tech, independent researcher) \
  22 December 2026 · version 1.2 (corrects version 1.1: 134 of its 262 companions had been listed before)
]

#v(6pt)
#block(inset: 8pt, stroke: 0.5pt + gray, radius: 3pt)[*Abstract.* We searched the Gaia DR4 all-source astrometry around 191,477 resolved binaries of the Gaia DR4 `nss_resolved_pair` table (parallax 5–10 mas, separations 20–5,000 AU) for co-moving third stars. In 46 of its 192 sky chunks, 262 companions pass our checks of parallax, motion, imaging and chance alignment. Version 1.1 called all 262 uncatalogued. *That was wrong: 134 of the 262 had been listed before.* 82 are in a catalogue that vetted the system, most of them among the resolved triples of Shariat et al. 2025, and 52 more are only in lists of unvetted or candidate systems. *128 companions are in none of the 29 lists we have now checked:* 119 are bound in projection by the Newtonian escape speed, and 9 only by the higher escape speed of the a#sub[0] line (Section 2), which is no evidence for that law (Section 5). In 3 of the 128 systems the companion or its host is a listed member of a star cluster or moving group, where neighbours can share a motion without being bound to each other. The other 134 pass the same checks. The search found them without those lists, so they test it, but they are not new.]

= Correction to version 1.1

Version 1.1 (10.5281/zenodo.25397900) said that its 262 companions were absent from the published catalogues of wide pairs. For 134 of them that is not true. There were two faults, and both are ours:

+ *Identifiers.* The comparison used Gaia DR4 identifiers. The catalogues carry identifiers from DR1, DR2 or EDR3, and a star's identifier can change from one release to the next: 8 of the 262 companions have another identifier in DR2, and 1 in DR3. This hid three repeats in catalogues that we had searched.
+ *Lists not searched.* The other 131 repeats are only in lists that we had not searched: the resolved triples and quadruples of Shariat et al. 2025, SUPERWIDE's table of unvetted pairs, the pair and trinary candidates of Zavada & Píška, and smaller ones.

*What was done.* Every companion was looked up again in 29 lists (Table 1), in two ways that do not depend on each other: by all of its Gaia identifiers (DR4, and the DR3 and DR2 identifiers that Gaia's own cross-match tables give), and by its position, moved to each list's epoch, within 1″ (2″ to 5″ for lists with older positions) and with a matching magnitude where the list gives one. The pairs of Zavada & Píška 2021 and of Sapozhnikov et al. 2020 were read from a merged list that has identifiers only. A companion counts as listed if any list has it as a member of a pair, triple or quadruple, vetted or not, with our host or with another star. The older identifiers of the 23 companions of both our records whose identifier changed were also searched in Zenodo and OpenAlex, with no hit.

*Controls.* With all positions moved by 60″ and all identifiers altered, the search finds nothing. With DR4 identifiers alone it finds none of the 14 repeats that brought this fault to light. A second code, written separately, searched 28 of the 29 lists and finds the same 134 stars and no others.

*Washington Double Star Catalog.* It was searched again too. The published check compared its angles only with the direction from the host to the companion, but the catalogue normally measures from the brighter star, and 106 of the 262 companions are brighter than their hosts. Searched in both directions, with the first and the last measurement of each pair, the VizieR edition of October 2026 has no entry that fits any of the 262. As a control, the same code recovers the 25 pairs that our two published checks had removed, also with host and companion swapped.

#block(breakable: false)[#table(columns: (3.2fr, 0.8fr, 1.1fr, 1fr), stroke: 0.4pt + gray, inset: 4pt, align: (left, right, right, right),
  table.header([*companions of version 1.1*], [*stars*], [*Newtonian-bound*], [*a#sub[0] line only*]),
  [in none of the 29 lists: *still new*], [*128*], [*119*], [*9*],
  [only in lists of unvetted or candidate systems (Appendix B)], [52], [44], [8],
  [in a catalogue that vetted the system (Appendix B)], [82], [74], [8],
  [total], [262], [237], [25],
)]

*Left out by mistake.* Version 1.1 also leaves out ten companions because a look-up in Pan-STARRS had failed (Section 3). They are not in the present list either.

*Named stars.* None of the four nicknamed companions is new. Bandit (HD 108973) is in Shariat et al. 2025 and Kervella et al. 2022, Smokey in Shariat et al. 2025, Crispy Chicken in SUPERWIDE's unvetted pairs, and Fried Okra in SUPERWIDE's unvetted pairs. They pass every other check, so every star keeps its informal name, but a name here is only a label of this search. It is not a claim of discovery, and it is not an IAU or WDS designation.

#figure(table(columns: (2.6fr, 2.2fr, 0.7fr, 0.9fr), stroke: 0.4pt + gray, inset: 3.5pt, align: (left, left, right, right),
  table.header([*list*], [*what it holds*], [*vetted*], [*candidate only*]),
  [Shariat, El-Badry & Naoz 2025, PASP 137, 094201], [resolved triples and quadruples, DR3], [77], [13],
  [SUPERWIDE: Hartman & Lépine 2020, ApJS 247, 66], [pairs, DR2; vetted and unvetted lists], [2], [34],
  [Zavada & Píška 2020, AJ 159, 33], [pair candidates, DR2], [0], [25],
  [Zavada & Píška 2021, AJ 163, 33], [pair and trinary candidates, DR2], [0], [16],
  [Kervella, Arenou & Thévenin 2022, A&A 657, A7], [neighbours of Hipparcos and nearby stars, EDR3], [4], [2],
  [Multiple Star Catalog: Tokovinin 2018, ApJS 235, 6 (version of December 2023)], [hierarchical systems], [2], [0],
  [Andrews, Chanamé & Agüeros 2017, MNRAS 472, 675], [pairs, DR1], [1], [0],
  [El-Badry & Rix 2018, MNRAS 480, 4884], [pairs, DR2], [1], [0],
  [El-Badry, Rix & Heintz 2021, MNRAS 506, 2269], [pairs, EDR3], [1], [0],
  [SLoWPoKES-II: Dhital et al. 2015, AJ 150, 57], [low-mass pairs, SDSS], [0], [1],
  [Tian et al. 2020, ApJS 246, 4], [pairs, DR2], [1], [0],
), caption: [Table 1. Lists that hold any of the 262 companions, and how many. A companion can be in several.], supplement: none)

None of the 262 is counted from the other 18: Nagarajan & El-Badry 2024, PASP 136, 094203; Sapozhnikov et al. 2020, Astron. Rep. 64, 756; Jiménez-Esteban et al. 2019, AJ 157, 78; Oh et al. 2017, AJ 153, 257; Moschella et al. 2022, MNRAS 514, 1071; NESSI: Hartman et al. 2025, AJ 170, 91; Gaia Collaboration 2021, A&A 649, A6; Heintz et al. 2022, ApJ 934, 148; González-Payo et al. 2023, A&A 670, A102; Tokovinin 2022, ApJ 926, 1; SLoWPoKES: Dhital et al. 2010, AJ 139, 2566; GAMBLES: Oelkers et al. 2017, AJ 153, 259; Deacon et al. 2014, ApJ 792, 119; Medan & Lépine 2023, AJ 166, 218; CCDM: Dommanget & Nys 2002, VizieR I/274; Mugrauer 2019, MNRAS 490, 5088; Mugrauer & Michel 2020, AN 341, 996; Mugrauer & Michel 2021, AN 342, 840. Oh et al. and Jiménez-Esteban et al. list groups of stars many parsecs across; membership of such a group is noted in the tables but not counted. SIMBAD was searched on 18 December 2026, for version 1.0.

= Search

*Hosts.* All rows of the Gaia DR4 `nss_resolved_pair` table with 5 < ϖ < 10 mas and 20 < s < 5,000 AU,
ordered by the table's `bic` (221,477 pairs). The first 30,000 were searched in earlier campaigns. The
remaining 191,477 are split into 192 spatially coherent chunks; this note covers chunks 1–37, 39–43, 45, 46, 51
and 52, the ones complete on 18 December 2026.

*Third stars.* Every Gaia DR4 `all_source_astrometry` source within 30,000 AU (projected) of either host
component, G < 22, parallax within 3σ of the nearer host component, and proper-motion difference below
5σ or below the orbital-motion allowance 0.444 ϖ#super[1.5] θ#super[−0.5] + 2σ (mas/yr, ϖ in mas, θ in arcsec).
Masses from the absolute G magnitude. A third star is Newtonian-bound if its sky-plane relative velocity
v#sub[rel] is below v#sub[esc] = 42.1 (M#sub[tot]/s)#super[1/2] km/s (M in M#sub[☉], s in AU). It is
bound _only on the a#sub[0] line_ if v#sub[rel] ≥ v#sub[esc] but v#sub[rel] < √2 · 29.78 (M/s)#super[1/2]
(1 + 1/y)#super[1/4] km/s, with y = G M / (s#super[2] a#sub[0]) and a#sub[0] = 9.36 × 10#super[−11] m s#super[−2].
That tier is a reading of the 2-D velocities under that law; it is not a selection made by the search.

*Cleaning and quality.* Host parallaxes agree within 10 %, θ > 0.1″, s ≤ 32,000 AU, ϖ#sub[C] > 0;
the companion has Gaia DR4 quality flag 0, is not flagged unreliable, and has RUWE ≤ 1.2, excess noise
≤ 0.5 mas, ipd multi-peak ≤ 10 % and ≥ 30 matched transits. It has no Gaia DR4 NSS solution.

= Checks

All criteria were fixed and committed before any result of the check was computed. The literature search
was added afterwards, and so was the catalogue recheck of version 1.2. Both can only remove stars.

#block(breakable: false)[#table(columns: (3.2fr, 1fr), stroke: 0.4pt + gray, inset: 4pt,
  table.header([*check (354 candidates in)*], [*removed*]),
  [WDS: an entry within 60″ of a host whose last separation and position angle match C (|Δsep| ≤ max(1″, 15 %), |ΔPA| ≤ 15°)], [18],
  [SIMBAD (CfA mirror), 3″ around C: double-star designation (`**`, WDS, CCDM)], [0 beyond those 18],
  [Gaia DR4 and DR3 id searched as exact strings in Zenodo, OpenAlex and Skydex (positive control: BD+17 3346 C found)], [1],
  [Own-field decoy screen: C recovered as bound in a fresh Gaia DR4 cone of its host], [3],
  [Pan-STARRS DR2 within 3″: position consistent with the Gaia DR4 motion (residual < 200 mas)], [16 inconsistent, 12 not detected, ten of these by mistake (see below)],
  [Addendum B (v1.1), Gaia DR4 `gaia_source`: host ϖ/σ ≥ 10, host ϖ ≥ 4.5 mas, companion ϖ/σ ≥ 5, and |ϖ#sub[C] − ϖ#sub[host]| / (σ#sub[C]#super[2] + σ#sub[host]#super[2] + (0.05 mas)#super[2])#super[1/2] < 3], [42],
  [*version 1.1: pass every check above*], [*262*],
  [Catalogue recheck (version 1.2): listed before in at least one of the 29 lists], [134],
  [*in none of them*], [*128*],
)]

*Decoy control.* We ran the identical screen in all 344 target fields with the host proper motion
shifted by 10 or 20 km/s in ±RA and ±Dec (8 decoys). The real motion gives 330 reliable Newtonian-bound
rows and 48 bound only on the a#sub[0] line. The decoys give 1 and 0 rows in total over all eight shifts,
a mean of 0.125 and 0 per decoy. No target's own field holds a decoy row. The chance fraction in these
fields is about 4 × 10#super[−4]. An earlier run of the same 8 decoys on the 10,000 host cones of
the previous campaign gave the same answer. The test establishes co-motion. It does not decide which gravity law binds the pairs.

*Mismatches.* Most Pan-STARRS mismatches are bright stars (G < 12.6, saturated in PS1) or companions within
5″ of a host. They are removed here, not judged false. Of the 12 companions removed as not detected, ten were removed by mistake, because the first look-ups had failed: asked again on 22 December 2026, the Pan-STARRS archive has them at the expected places (`win2_ps1_recheck.csv` in the archive). They stay out of this list, because the later checks were not made for them.

*SIMBAD.* 92 of the 128 have no SIMBAD object within 3″; 36 have one, with no double-star designation.

#figure(image("WBC14_overview_v1_2.png", width: 100%),
  caption: [Left: relative speed on the sky, divided by the Newtonian escape speed, against projected separation for all 354 candidates. Blue circles: in none of the lists checked. Orange squares: listed before. Grey crosses: removed by an earlier check. Right: the 128 and the 134 on the sky.])

*Radial velocities.* Version 1.1 used none. Gaia DR4 has a usable velocity for the companion and for its host in 39 of the 262 systems, and the two agree in 38 of these. Among the 128 new companions it is 19 of 19. "Agree" means within 3σ + 1 km/s, plus the orbital speed of the host pair where only one of its stars has a velocity. The one that does not agree is Zimmerman 266 (Gaia DR4 1967171682449670016): −59.2 ± 1.3 km/s against −49.0 ± 0.7 km/s for its host pair. The host's own velocities are unreliable, because star A varies and stars A and B differ by 10 km/s. It stays in the list with this flag, now among the companions listed before.

= Examples

The 128 companions have G = 6.8 to 20.5 and lie 4.1 to 160.1″ (431 to 27,753 AU in projection) from their hosts, at 103 to 214 pc. Four of the 117 that are Newtonian-bound and not in a listed cluster or moving group:

#block(breakable: false)[#table(columns: 8, stroke: 0.4pt + gray, inset: 3.5pt, align: (left, left, right, right, right, right, right, right),
  [*of these, the*], [*name*], [*Gaia DR4*], [*G*], [*d (pc)*], [*θ (″)*], [*s (AU)*], [*v/v#sub[esc]*],
  [brightest], [Zimmerman 297], [2743594086137804672], [6.79], [175], [8.57], [1,496], [0.730],
  [nearest], [Zimmerman 139], [3768948774220203648], [7.50], [103], [4.68], [483], [0.285],
  [widest], [Zimmerman 237], [2055218030984967936], [15.01], [171], [160.14], [27,398], [0.938],
  [most tightly bound], [Zimmerman 193], [1368892255756001280], [16.79], [123], [4.53], [556], [0.098],
)]

#grid(columns: 2, gutter: 6pt,
  image("zimmerman-297-gaia-dr4-2743594086137804672.jpg"), image("zimmerman-139-gaia-dr4-3768948774220203648.jpg"), image("zimmerman-237-gaia-dr4-2055218030984967936.jpg"), image("zimmerman-193-gaia-dr4-1368892255756001280.jpg"))
#text(size: 8.5pt)[*Figure 2.* The four examples in the order of the table. Left of each pair: the system on the sky, with Gaia DR4 proper motions as arrows. Right: relative speed against projected separation, with the escape speeds for the system's mass; grey dots are the other companions listed as new. The archive holds this figure for all 128.]

= Limits

- Boundness is projected and two-dimensional, except where radial velocities are given above.
- "Uncatalogued" means: in none of the 29 lists named here, not in the Washington Double Star Catalog as a companion of its host, as of 22 December 2026, and with no double-star entry in SIMBAD on 18 December 2026. Other lists may exist.
- *Two lists were read only in part,* through the public merged list of Zavada & Píška, which leaves out some pairs. It has 9,504 of the 10,358 pairs of Sapozhnikov et al. 2020, but those lie within 100 pc and the 128 companions lie farther away. It has 898,877 of the 900,842 pairs of Zavada & Píška 2021, which reach up to 15″ at galactic latitudes above 25°; 25 of the 128 companions are in that range. The merged list seems to leave out a pair where another of its source lists gives one of the two stars a different partner. The pairs of 2020, which we read in full, support this: of the 1,749 that it leaves out, 1,141 have such a partner in the lists at hand, and the other 608 all lie in the range of the two lists read in part, against 59 % of the pairs that it keeps. For these companions and their hosts we know of no such partner, so we expect none of them among the missing pairs. That is an inference; only the full lists can show it.
- For 91 of the 128, Gaia DR3 does not separate all three stars. Lists of triples made from DR3 could not contain these systems as triples.
- *Clusters.* Stars of one cluster share a motion without orbiting each other, and the decoy control, which shifts the motion by 10 or 20 km/s, cannot tell the two apart. In 3 of the 128 systems the companion or its host is a listed member of a star cluster or moving group (Hunt & Reffert 2024, A&A 686, A42): CWNU 1015 (moving group); Melotte 20 (open cluster); NGC 2632 (open cluster). They are marked c in Appendix A.
- The 9 companions bound only on the a#sub[0] line depend on the gravity law assumed and on the unknown separation along the line of sight. They are listed as co-moving companions first.
- *The host stars move too.* The groups compare a companion with the nearer host star, which itself circles its partner. Compared with the centre of mass of the host pair instead (masses estimated from brightness), 5 of the 9 companions of the a#sub[0] group are ordinary Newtonian companions, 2 stay between the two limits and 2 exceed both. Of the 119 in the Newtonian group, 107 stay below the limit, 3 fall between the two and 9 exceed both. The a#sub[0] group is therefore no evidence for that law. The star lists give both readings.
- Parts of the search that finished after 18 December 2026 are not included.

= Data and reproducibility

`WBC14_new_v1_2.csv` holds the 128 companions, `WBC14_listed_before_v1_2.csv` the 134 listed before, with every list that has them. Both give the exact DR4, DR3 and DR2 identifiers as text. The archive adds the catalogue recheck (scripts, identifier chains, every matching row, controls), the radial velocities, the source of this note, a figure for each of the 128, and all files of version 1.1 except its star figures. Data: ESA Gaia DR4, DR3 and DR2 (ESA Gaia archive); the lists of Table 1 (VizieR, CfA mirror, and their authors' pages); Washington Double Star Catalog, Pan-STARRS DR2 and SIMBAD (CfA mirrors); Zenodo and OpenAlex. Analysis by the author with AI coding assistants (Anthropic Claude, DeepSeek).

#set heading(numbering: none)
= Appendix A: the 128 companions in none of the lists checked

N: Newtonian-bound; a0: bound only on the a#sub[0] line; c: companion or host is a listed member of a cluster or moving group. Positions ICRS at J2017.5 (Gaia DR4); θ to the nearer host component; host A as listed in Gaia DR4 `nss_resolved_pair`.

#set text(size: 6.6pt)
#table(columns: 11, stroke: 0.3pt + gray, inset: 2pt, align: right,
  table.header([*name*], [*Gaia DR4 (C)*], [*host A*], [*RA (°)*], [*Dec (°)*], [*G*], [*ϖ (mas)*], [*θ (″)*], [*s (AU)*], [*v/v#sub[esc]*], [*tier*]),
  ..csv("table_new.csv").flatten())
#set text(size: 10pt)

= Appendix B: the 134 companions listed before

*In a catalogue that vetted the system (82).* "With another star" means that the list pairs the companion with a star that is not our host.

#set text(size: 6.6pt)
#table(columns: (auto, auto, auto, auto, auto, 1fr), stroke: 0.3pt + gray, inset: 2pt, align: (left, right, right, right, right, left),
  table.header([*name*], [*Gaia DR4 (C)*], [*G*], [*θ (″)*], [*s (AU)*], [*listed in*]),
  ..csv("table_vetted.csv").flatten())
#set text(size: 10pt)

*Only in lists of unvetted or candidate systems (52).*

#set text(size: 6.6pt)
#table(columns: (auto, auto, auto, auto, auto, 1fr), stroke: 0.3pt + gray, inset: 2pt, align: (left, right, right, right, right, left),
  table.header([*name*], [*Gaia DR4 (C)*], [*G*], [*θ (″)*], [*s (AU)*], [*listed in*]),
  ..csv("table_candidate.csv").flatten())
#set text(size: 10pt)

= Appendix C: the 42 stars withdrawn in version 1.1

Parallaxes in mas from Gaia DR4 `gaia_source`; host = inverse-variance mean of its components; z as in addendum B.

#set text(size: 6.6pt)
#table(columns: 6, stroke: 0.3pt + gray, inset: 2pt, align: right,
  [*v1.0 name*], [*Gaia DR4 (C)*], [*ϖ#sub[C]*], [*ϖ#sub[host]*], [*z*], [*fails*],
  ..csv("table_withdrawn_v1_1.csv").flatten())
