#set document(title: "304 uncatalogued co-moving companions of Gaia DR4 resolved binaries", author: "Carl Zimmerman")
#set page(paper: "a4", margin: (x: 2cm, y: 2cm), numbering: "1")
#set text(font: "New Computer Modern", size: 10pt)
#set par(justify: true)
#set heading(numbering: "1.")
#show link: set text(fill: rgb("#1d4ed8"))

#align(center)[
  #text(size: 15pt, weight: "bold")[304 uncatalogued co-moving companions of Gaia DR4 resolved binaries,\ including Bandit (HD 108973), Smokey, Crispy Chicken (HD 156924) and Fried Okra]
  #v(4pt)
  Carl Zimmerman (Briar Creek Tech, independent researcher) \
  18 December 2026 · version 1.0
]

#v(6pt)
#block(inset: 8pt, stroke: 0.5pt + gray, radius: 3pt)[
  *Abstract.* We searched the Gaia DR4 all-source astrometry around 191,477 resolved binaries of the
  Gaia DR4 `nss_resolved_pair` table (parallax 5–10 mas, separations 20–5,000 AU) for co-moving third
  stars. In 46 of its 192 sky chunks this gives 354 bound third stars that are absent from
  SUPERWIDE, Tian et al. 2020, El-Badry & Rix 2018, El-Badry et al. 2021, NESSI, Moschella et al. 2022,
  González-Payo et al. 2023 and the Gaia DR4 multiple-star tables. We then tested each one four more ways:
  the Washington Double Star Catalog by host, separation and position angle; SIMBAD; a search for its
  Gaia DR4 and DR3 identifiers in Zenodo, OpenAlex and Skydex; and Pan-STARRS DR2 imaging. A proper-motion
  decoy test was run in each target's own Gaia field. *304 companions pass every check*: 271 are bound
  in projection by Newtonian escape speed, and 33 more are bound only under the a#sub[0]-line escape speed.
  Eight decoy motions in the same 344 fields give a mean of 0.125 chance co-movers against 378 real ones, so
  these are physical co-moving companions. We list all 304 with informal names. Four have nicknames, and the
  rest are Zimmerman 2–301 (BD+17 3346 C, published earlier, is Zimmerman 1).
]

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
was added afterwards, and it can only remove stars.

#table(columns: (3.2fr, 1fr), stroke: 0.4pt + gray, inset: 4pt,
  [*check (354 candidates in)*], [*removed*],
  [WDS: an entry within 60″ of a host whose last separation and position angle match C (|Δsep| ≤ max(1″, 15 %), |ΔPA| ≤ 15°)], [18],
  [SIMBAD (CfA mirror), 3″ around C: double-star designation (`**`, WDS, CCDM)], [0 beyond those 18],
  [Gaia DR4 and DR3 id searched as exact strings in Zenodo, OpenAlex and Skydex (positive control: BD+17 3346 C found)], [1],
  [Own-field decoy screen: C recovered as bound in a fresh Gaia DR4 cone of its host], [3],
  [Pan-STARRS DR2 within 3″: position consistent with the Gaia DR4 motion (residual < 200 mas)], [16 inconsistent, 12 not detected],
  [*pass every check*], [*304*],
)

*Decoy control.* We ran the identical screen in all 344 target fields with the host proper motion
shifted by 10 or 20 km/s in ±RA and ±Dec (8 decoys). The real motion gives 330 reliable Newtonian-bound
rows and 48 bound only on the a#sub[0] line. The decoys give 1 and 0 rows in total over all eight shifts,
a mean of 0.125 and 0 per decoy. No target's own field holds a decoy row. The chance fraction in these
fields is about 4 × 10#super[−4]. An earlier run of the same 8 decoys on the 10,000 host cones of
the previous campaign gave the same answer. The test establishes co-motion. It does not decide which gravity law binds the pairs.

*Mismatches.* Most Pan-STARRS mismatches are bright stars (G < 12.6, saturated in PS1) or companions within
5″ of a host. They are removed here, not judged false.

*SIMBAD.* 229 of the 304 have no SIMBAD object within 3″. 75 have one with no double-star designation:
HD, BD, Tycho, 2MASS or Gaia names, including some white dwarfs and emission-line stars.

#figure(image("WBC14_overview.png", width: 100%),
  caption: [Left: v#sub[rel]/v#sub[esc] (Newtonian) against projected separation for all 354 candidates. Blue:
  new and Newtonian-bound; orange: new and bound only on the a#sub[0] line; grey: removed by a check. Right: sky
  positions of the 304 new companions.])

= The named companions

Names are informal and proposed by the author; they are not IAU or WDS designations. *Bandit* is the brightest
new companion, *Smokey* the widest Newtonian-bound one, *Crispy Chicken* the most tightly bound, and *Fried
Okra* the nearest Newtonian-bound one. In Bandit and Crispy Chicken the newly found member is a bright HD star,
and the "host" is a faint (G ≈ 17) resolved pair, so the discovery reads either way: each HD star has an
uncatalogued faint binary companion.

#table(columns: 9, stroke: 0.4pt + gray, inset: 3.5pt, align: right,
  [*name*], [*Gaia DR4 (C)*], [*other id*], [*G*], [*d (pc)*], [*θ (″)*], [*s (AU)*], [*v#sub[rel] (km/s)*], [*v#sub[rel]/v#sub[esc]*],
  [Bandit], [1533758183184133120], [HD 108973], [6.54], [160], [31.67], [5,038], [0.585], [0.55],
  [Smokey], [1582967856877986048], [TYC 4157-576-1], [11.83], [129], [222.84], [28,721], [0.262], [0.89],
  [Crispy Chicken], [1360196939846587136], [HD 156924], [9.84], [140], [7.19], [960], [0.020], [0.012],
  [Fried Okra], [1837130449376223232], [–], [16.30], [101], [9.82], [992], [0.606], [0.49],
)
Hosts (Gaia DR4, G): Bandit 1533758178889147008 (16.90) + 1533758183183664256 (17.82); Smokey
1582874157870496128 (16.11) + 1582874157871282560 (16.28); Crispy Chicken 1360196939845042944 (17.00) +
1360196939846587008 (17.06); Fried Okra 1837130445065795840 (15.67) + 1837130449379169792 (15.54).
All four are consistent with Pan-STARRS DR2.

#grid(columns: 2, gutter: 6pt,
  image("bandit-gaia-dr4-1533758183184133120.jpg"), image("smokey-gaia-dr4-1582967856877986048.jpg"),
  image("crispy-chicken-gaia-dr4-1360196939846587136.jpg"), image("fried-okra-gaia-dr4-1837130449376223232.jpg"))
#text(size: 8.5pt)[*Figure 2.* Each panel pair: the system on the sky with Gaia DR4 proper motions as arrows (left) and
v#sub[rel] against separation with the Newtonian (black) and a#sub[0]-line (blue dashed) escape-speed curves for
the system's mass; grey dots are the other new companions (right). The archive holds this figure for all 304.]

= Limits and what would confirm them

Boundness is projected and two-dimensional; no radial velocities were used. A ground-based radial velocity of C
and of the host pair, agreeing within about 1 km/s, would confirm each system in three dimensions. The
33 companions bound only on the a#sub[0] line are the most sensitive to the projection: their status depends on
the gravity law assumed and on the unknown line-of-sight separation, and they are listed as co-moving companions
first. Chunks of the sweep finished after 18 December 2026 are not included. "Not found" means not found in the
sources listed, on 18 December 2026.

= Data and reproducibility

The archive holds the full table of all 354 candidates with every check (`WBC14_final.csv`), the 304 new
companions (`WBC14_new.csv`), the decoy rows and counts, the WDS, SIMBAD, Pan-STARRS and literature tables, the
scripts that produced them, and a two-panel figure for each of the 304. Data: ESA Gaia DR4 (ESA Gaia archive TAP),
Washington Double Star Catalog and Pan-STARRS DR2 (VizieR, CfA mirror), SIMBAD (CfA mirror), Zenodo and OpenAlex
APIs. Analysis by the author with AI coding assistants (Anthropic Claude, DeepSeek), checked by independent re-runs.

#pagebreak()
= Appendix: the 304 new companions

N: Newtonian-bound; a0: bound only on the a#sub[0] line. Positions ICRS at J2017.5 (Gaia DR4); θ to the nearer host
component; host A as listed in Gaia DR4 `nss_resolved_pair`.

#set text(size: 6.6pt)
#table(columns: 11, stroke: 0.3pt + gray, inset: 2pt, align: right,
  [*name*], [*Gaia DR4 (C)*], [*host A*], [*RA (°)*], [*Dec (°)*], [*G*], [*ϖ (mas)*], [*θ (″)*], [*s (AU)*], [*v/v#sub[esc]*], [*tier*],
  ..csv("table_new.csv").flatten())
