// DRAFT for the Journal of Double Star Observations. Not submitted. Corrected 22 December 2026: the first draft called 262 stars new, and 134 of them had been listed before.
// Do not submit before version 1.2 of the data release is online: until then its public version still lists 262.
// Before submitting: check JDSO's current author instructions (format, length, table layout) and fill the
// author e-mail; ask the WDS team for a discoverer code and replace the informal-name column if they wish.
#set document(title: "128 New Common Proper Motion Companions to Gaia DR4 Resolved Binaries", author: "Carl Zimmerman")
#set page(paper: "us-letter", margin: (x: 2.2cm, y: 2.2cm), numbering: "1")
#set text(font: "New Computer Modern", size: 10.5pt)
#set par(justify: true)
#set heading(numbering: none)

#align(center)[
  #text(size: 15pt, weight: "bold")[128 New Common Proper Motion Companions to Gaia DR4 Resolved Binaries]
  #v(3pt)
  Carl Zimmerman \
  Briar Creek Tech (independent researcher), USA · [author e-mail]
]

#v(6pt)
*Abstract:* We report 128 previously uncatalogued stars that share the parallax and proper motion of
resolved binaries in the Gaia Data Release 4 (DR4) non-single-star resolved-pair table, making each system a
probable hierarchical triple. The companions lie 4.1″ to 160″ from the nearer binary component (430 to
28,000 AU projected) at distances of 100 to 215 pc, with G magnitudes from 6.8 to 20.5. Each was checked
against 29 published lists of pairs and multiple systems, against the Washington Double Star Catalog by position, separation and position angle in both directions, against SIMBAD,
Pan-STARRS DR2 and a literature search by Gaia identifier, and for parallax agreement with its host. A
decoy test with shifted proper motions in the same fields gives about 0.1 chance co-movers against 378 real
ones. We give separations and position angles at epoch 2017.5 for entry in the WDS.

= Introduction

Wide binaries are common, and many are really triples whose third star lies far out. Gaia DR4 resolves
hundreds of thousands of close pairs in its `nss_resolved_pair` table, but a third star tens of arcseconds
away is not part of that table and is often missing from double-star catalogues. We searched around the
Gaia DR4 resolved pairs for such companions and list those that no catalogue we checked contains.

= Method

*Host binaries.* Pairs from the Gaia DR4 `nss_resolved_pair` table with parallax 5–10 mas and projected
separation 20–5,000 AU, in the 46 of 192 sky regions whose search was complete on 18 December 2026.

*Candidate companions.* Gaia DR4 `all_source_astrometry` sources within 30,000 AU (projected) of either host
component with G < 22; parallax within 3σ of the nearer component; proper-motion difference below 5σ or below
the allowance for orbital motion, 0.444 ϖ#super[1.5] θ#super[−0.5] + 2σ mas/yr (ϖ in mas, θ in arcsec); clean
astrometry (RUWE ≤ 1.2, astrometric excess noise ≤ 0.5 mas, ≥ 30 matched transits, image-parameter multi-peak
≤ 10 %); and no DR4 non-single-star solution of its own.

*Physical association.* We call a companion projected-bound (N in Table 1) if its sky-plane velocity
relative to the host, v#sub[rel], is below the Newtonian escape speed for the total mass estimated from
absolute G magnitudes, v#sub[esc] = 42.1 (M/s)#super[1/2] km/s (M in solar masses, s in AU). 9
companions exceed that speed in projection but still share the motion within the selection limits; we list them
as common proper motion pairs (M) without a boundness claim.

*Parallax.* Each companion's and host's parallax was re-checked in Gaia DR4 `gaia_source`: host parallax at least
10 times its error and at least 4.5 mas, companion parallax at least 5 times its error, and the two agreeing within
3σ after adding 0.05 mas in quadrature for DR4 systematics.

= Checks

Starting from the 354 candidates left after a first match, by Gaia DR4 identifier, with published wide-binary catalogues and with the Gaia DR4
multiple-star tables:

#table(columns: (3.2fr, 1fr), stroke: 0.4pt + gray, inset: 4pt,
  [*check*], [*removed*],
  [WDS: an entry within 60″ of the host whose last separation and position angle match the candidate (|Δρ| ≤ max(1″, 15 %), |Δθ| ≤ 15°)], [18],
  [SIMBAD, 3″: double-star designation (`**`, WDS, CCDM)], [0 beyond the WDS 18],
  [Gaia DR4 and DR3 identifiers searched in Zenodo, OpenAlex and Skydex], [1],
  [Recovered in a fresh Gaia DR4 query of its own field], [3 not recovered],
  [Pan-STARRS DR2 within 3″, position consistent with the Gaia motion], [28 (ten of them by mistake, after a failed look-up)],
  [Parallax re-check (above)], [42],
  [Listed before as a member of a pair, triple or quadruple in at least one of 29 published lists, by Gaia DR4, DR3 and DR2 identifier or by position], [134],
  [*new companions*], [*128*],
)

*Earlier lists.* The 29 lists are named in the data release. An earlier version of that release called 262 stars uncatalogued. It had compared DR4
identifiers with catalogues that carry older ones, and it had not searched several lists. 134 of the 262 are in at least one list, 90 of them in the
resolved triples and quadruples of Shariat, El-Badry & Naoz (2025), and are left out here.

*Decoys.* The same selection, run in all target fields with the host proper motion shifted by 10 or 20 km/s in
each of four directions, finds 1 chance co-mover in eight runs (0.125 per run) against 378 real ones, a chance
rate near 4 × 10#super[−4]. The decoy test checks the proper-motion match; the parallax check above was added
after an earlier list of 304 was found to include 42 distant background stars, which are withdrawn here.

= Results

Table 1 lists the 128 companions: 119 projected-bound (N) and 9 common proper motion pairs (M). 92 have no SIMBAD
object within 3″; the others have an entry there without a double-star designation. Two examples
are shown in Figure 1. The brightest new companion is HD 223707 (G = 6.79), 8.6″ (1,496 AU) from a faint
(G ≈ 16) Gaia DR4 pair at 175 pc that shares its motion; the widest projected-bound one is Gaia DR4 2055218030984967936,
160″ (27,398 AU) from its host pair at 171 pc. In 3 systems the companion or its host is a listed member of a star
cluster or moving group (Hunt & Reffert 2024), where a shared motion alone does not show a bound system. The author's informal names (Zimmerman N) are given only for cross-reference with the data
release; they are not proposed as designations.

#figure(grid(columns: 1, gutter: 4pt, image("zimmerman-297-gaia-dr4-2743594086137804672.jpg", width: 92%), image("zimmerman-237-gaia-dr4-2055218030984967936.jpg", width: 92%)),
  caption: [HD 223707 (top) and Gaia DR4 2055218030984967936 (bottom). Left: positions relative to host A with Gaia DR4 proper motions
  as arrows (equal, parallel arrows show common motion). Right: sky-plane relative velocity against projected
  separation with the Newtonian escape speed for the system's mass (solid); grey points are the other new companions.])

= Discussion

All boundness here is projected and two-dimensional, and it compares the companion with the nearer host star, which itself circles its
partner. Compared with the centre of mass of the host pair instead (masses estimated from brightness), 107 of the 119 N companions and 5 of the 9 M companions
are slower than the escape speed. A radial velocity for the companion and the host that agree
within about 1 km/s would confirm each triple. Gaia DR4 gives a usable velocity for both in 19 of the 128 systems, and the two agree in all 19 (within 3σ + 1 km/s, plus the orbital speed
of the host pair where only one of its stars has a velocity). Separations and position angles in Table 1 are from Gaia DR4
positions at epoch 2017.5, measured from host component A as listed in the resolved-pair table.

= Data

The full table (positions, Gaia DR4 identifiers of all three stars, magnitudes, parallaxes, proper motions,
separations, position angles and every check), the scripts and a figure for each system are openly available:
Zimmerman (2026), Zenodo, doi:10.5281/zenodo.25392990 (version 1.2 or later).

= Acknowledgements

This work has made use of data from the European Space Agency mission Gaia, processed by the Gaia Data Processing
and Analysis Consortium; the Washington Double Star Catalog maintained at the U.S. Naval Observatory; the SIMBAD
database (CDS, Strasbourg); and the Pan-STARRS1 surveys. The analysis was done by the author with AI coding
assistants (Anthropic Claude, DeepSeek).

= References

Gaia Collaboration, 2026, Gaia Data Release 4 (documentation and release papers). \
Hunt, E. L., Reffert, S., 2024, _A&A_, *686*, A42. \
Mason, B. D., et al., 2001, _AJ_, *122*, 3466 (the Washington Double Star Catalog). \
Shariat, C., El-Badry, K., Naoz, S., 2025, _PASP_, *137*, 094201. \
Zimmerman, C., 2026, Zenodo, doi:10.5281/zenodo.25392990. The 29 lists are cited there.

#pagebreak()
= Table 1. New common proper motion companions

Position of host A gives the WDS-style coordinate (J2000, arcmin). ρ, θ: separation and position angle of the
companion C from host A, epoch 2017.5. G#sub[A], G#sub[C]: Gaia G magnitudes. ϖ: parallax of C. s: projected
separation from the nearer host component. Type: N projected-bound; M common proper motion only.
Gaia DR4 identifiers of A and C are in the machine-readable table.

#set text(size: 7pt)
#table(columns: 9, stroke: 0.3pt + gray, inset: 2pt, align: right,
  [*WDS coord*], [*informal name*], [*ρ (″)*], [*θ (°)*], [*G#sub[A]*], [*G#sub[C]*], [*ϖ (mas)*], [*s (AU)*], [*type*],
  ..csv("table_typ_v1_2.csv").flatten())
