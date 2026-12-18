#set document(title: "98 uncatalogued co-moving companions of Gaia DR4 stars with astrometric acceleration solutions: candidate hierarchical triples", author: "Carl Zimmerman")
#set page(paper: "a4", margin: (x: 2cm, y: 2cm), numbering: "1")
#set text(font: "New Computer Modern", size: 10pt)
#set par(justify: true)
#set heading(numbering: "1.")

#align(center)[
  #text(size: 14pt, weight: "bold")[98 uncatalogued co-moving companions of Gaia DR4 stars with astrometric acceleration solutions: candidate hierarchical triples]
  #v(4pt)
  Carl Zimmerman (Briar Creek Tech, independent researcher) \
  18 December 2026 · version 1.0
]

#v(6pt)
#block(inset: 8pt, stroke: 0.5pt + gray, radius: 3pt)[*Abstract.* We searched Gaia DR4 for co-moving companions of the 60,261 stars at parallax 5–10 mas whose DR4 astrometry needs an acceleration (or jerk) solution, the signature of an unseen close companion. The WBC15 sweep listed 118 bound third stars absent from the published wide-binary catalogues it checked. We tested each one against its parallax, the Washington Double Star Catalog by host, separation and position angle, SIMBAD, a search for its Gaia ids in Zenodo, OpenAlex and Skydex, Pan-STARRS DR2, and a proper-motion decoy test in its own Gaia field. *98 companions pass every check*: 88 are bound in projection by Newtonian escape speed and 10 only under the a#sub[0]-line escape speed. Because each host already has an unseen close companion, each system is a candidate hierarchical triple. Eight decoy motions in the same 115 fields give a mean of 0 chance co-movers against 124 real ones.]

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

#table(columns: (3.2fr, 1fr), stroke: 0.4pt + gray, inset: 4pt,
  [*check (118 candidates in)*], [*removed*],
  [Parallax: host ϖ/σ ≥ 10 and ≥ 4.5 mas (NSS solution), companion ϖ/σ ≥ 5 (gaia_source), agreement < 3σ with 0.05 mas allowance], [5],
  [WDS: an entry within 60″ of the host whose last separation and position angle match C (|Δsep| ≤ max(1″, 15 %), |ΔPA| ≤ 15°)], [7],
  [SIMBAD (CfA mirror), 3″ around C: double-star designation (`**`, WDS, CCDM)], [1],
  [Gaia DR4 and DR3 id searched as exact strings in Zenodo, OpenAlex and Skydex], [1],
  [Own-field decoy screen: C recovered as bound in a fresh Gaia DR4 cone of its host], [0],
  [Pan-STARRS DR2 within 3″: position consistent with the Gaia DR4 motion], [6],
  [*pass every check*], [*98*],
)

*Decoy control.* The identical screen in all 115 host fields with the host proper motion shifted by 10 or 20 km/s in
±RA and ±Dec (8 decoys) gives a mean of 0 chance co-movers per decoy against 124 real bound rows. Every target
was recovered in its own fresh field. The test establishes co-motion; it does not decide which gravity law binds the pairs.

*SIMBAD.* 56 of the 98 have no SIMBAD object within 3″; 42 have one with no double-star designation.

*Brightest new companions.* Gaia DR4 5750482651204410112 (G 6.66, 952 AU, 123 pc); Gaia DR4 792011558731092736 (G 8.57, 702 AU, 150 pc); Gaia DR4 5585278928890699264 (G 9.68, 7,320 AU, 195 pc); Gaia DR4 4838343163605429760 (G 10.20, 647 AU, 102 pc).

#figure(image("WBC16_overview.png", width: 100%),
  caption: [Left: v#sub[rel]/v#sub[esc] (Newtonian) against projected separation for all 118 candidates; blue: new and
  Newtonian-bound; orange: new and bound only on the a#sub[0] line; grey: removed by a check. Right: sky positions of the 98.])

= Limits

Boundness is projected and two-dimensional; no radial velocities were used. The unseen inner companion adds mass, so the
true escape speeds are higher than used here. The 10 companions bound only on the a#sub[0] line depend on the gravity law
and the unknown line-of-sight separation and are listed as co-moving companions first. "Not found" means not found in the
sources listed, on 18 December 2026. No names are proposed here.

= Data and reproducibility

The archive holds all 118 candidates with every check (`WBC16_final.csv`), the 98 new companions (`WBC16_new.csv`), the
parallax, WDS, SIMBAD, Pan-STARRS, literature and decoy tables, the frozen criteria, the scripts and a two-panel figure for each
of the 98. Data: ESA Gaia DR4 (ESA Gaia archive TAP), Washington Double Star Catalog and Pan-STARRS DR2 (VizieR, CfA mirror),
SIMBAD (CfA mirror), Zenodo and OpenAlex APIs. Analysis by the author with AI coding assistants (Anthropic Claude, DeepSeek).

#pagebreak()
= Appendix: the 98 new companions

N: Newtonian-bound; a0: bound only on the a#sub[0] line. Positions ICRS at J2017.5 (Gaia DR4); θ and s from the host.

#set text(size: 6.6pt)
#table(columns: 10, stroke: 0.3pt + gray, inset: 2pt, align: right,
  [*Gaia DR4 (C)*], [*host*], [*RA (°)*], [*Dec (°)*], [*G*], [*ϖ (mas)*], [*θ (″)*], [*s (AU)*], [*v/v#sub[esc]*], [*tier*],
  ..csv("table_new.csv").flatten())
