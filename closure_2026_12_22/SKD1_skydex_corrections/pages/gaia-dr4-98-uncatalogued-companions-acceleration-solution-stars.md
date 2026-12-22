---
id: gaia-dr4-98-uncatalogued-companions-acceleration-solution-stars
name: "42 Uncatalogued Companions of Gaia DR4 Accelerating Stars"
batch_count: 42
short_description: "42 uncatalogued stars moving with Gaia DR4 stars that wobble, and 56 that older lists already had"
claim: "Gaia DR4 astrometry shows 98 co-moving wide companions of Gaia DR4 stars with astrometric acceleration solutions (each host already has an unseen close companion). 42 of them are in none of the 29 lists of double and multiple stars now checked. The other 56 had been listed before; the earlier claim that all 98 were uncatalogued is withdrawn. A proper-motion decoy test in the same 115 fields gives a mean of 0 chance co-movers against 124 real ones."
claim_type: new discovery
kind: wide binary companions (batch)
uat: [Wide binary stars, Trinary stars, Multiple stars, Astrometry]
moving: false
discoverer: "Carl Zimmerman (GitHub account as on the live page)"
discovered_date: "2026-12-18"
viewer: data-plot
identifiers:
  - "Brightest new one: Gaia DR4 4468625163227575936 (2MASS J18071442+0313521), companion of Gaia DR4 4470126443276113920"
summary_rows:
  - label: new companions
    value: "42 (37 Newtonian-bound, 5 bound only on the a0 line)"
  - label: listed before
    value: "56 (23 in vetted catalogues, 33 only as unvetted candidates)"
  - label: candidates checked
    value: "118 (5 parallax, 7 in WDS, 1 SIMBAD double star, 1 already on Skydex, 6 failed Pan-STARRS, 56 listed before)"
  - label: decoy control (8 shifted motions, 115 fields)
    value: "124 real vs 0 per decoy"
  - label: magnitude range of the new ones
    value: "G 11.5 - 20.5 (median 16.0)"
  - label: projected separation of the new ones
    value: "277 - 28,478 AU (median 2,114)"
viewer_data:
  export_pill: "42 new co-moving companions · 56 listed before · decoys 0 vs 124 real"
  plot:
    mode: scatter
    x_label: Projected separation (AU)
    y_label: v_rel / v_esc (Newtonian)
    x_log: true
    y_ref: 1.0
    legend_pos: top-left
    series:
    - label: in none of the lists, Newtonian-bound (37)
      color: '#2563eb'
      style: points
      points:
      - [1034, 0.9842]
      - [3648, 0.2986]
      - [1150, 0.9589]
      - [10501, 0.9517]
      - [1910, 0.3414]
      - [2184, 0.0248]
      - [1341, 0.4460]
      - [2045, 0.0246]
      - [1472, 0.7449]
      - [17941, 0.9227]
      - [13281, 0.9675]
      - [2244, 0.4768]
      - [865, 0.9590]
      - [5251, 0.8181]
      - [855, 0.4021]
      - [800, 0.6478]
      - [1064, 0.9238]
      - [965, 0.4800]
      - [1284, 0.3204]
      - [24471, 0.3895]
      - [948, 0.4488]
      - [8498, 0.8964]
      - [3486, 0.7911]
      - [26445, 0.3376]
      - [28478, 0.6080]
      - [1060, 0.9259]
      - [2463, 0.6456]
      - [277, 0.2032]
      - [6344, 0.0952]
      - [783, 0.0507]
      - [1019, 0.2954]
      - [1110, 0.3377]
      - [1786, 0.6074]
      - [8396, 0.4203]
      - [834, 0.4217]
      - [1078, 0.7075]
      - [6105, 0.1695]
    - label: in none of the lists, bound only on the a0 line (5)
      color: '#ea580c'
      style: points
      points:
      - [27823, 1.2481]
      - [9292, 1.0367]
      - [5474, 1.0081]
      - [14168, 1.0687]
      - [8992, 1.1170]
    - label: listed before (56)
      color: '#9ca3af'
      style: points
      points:
      - [2005, 0.7941]
      - [213, 0.3014]
      - [2507, 0.4991]
      - [647, 0.2817]
      - [1500, 0.4128]
      - [366, 0.2808]
      - [892, 0.9051]
      - [506, 0.4270]
      - [1597, 0.6268]
      - [28847, 1.5711]
      - [3941, 0.6505]
      - [178, 0.2832]
      - [8196, 0.1812]
      - [8104, 0.4575]
      - [3449, 0.6896]
      - [20929, 1.7139]
      - [12943, 0.7004]
      - [341, 0.6238]
      - [6228, 0.5543]
      - [944, 0.2496]
      - [10619, 0.9817]
      - [2152, 0.8564]
      - [1433, 0.5077]
      - [431, 0.8782]
      - [6967, 0.8661]
      - [623, 0.2098]
      - [7196, 0.7745]
      - [1662, 0.8979]
      - [764, 0.3278]
      - [20787, 1.0474]
      - [5783, 1.0463]
      - [2513, 0.7550]
      - [716, 0.8948]
      - [3659, 0.4907]
      - [781, 0.3219]
      - [7320, 0.5173]
      - [639, 0.7336]
      - [952, 0.5502]
      - [16453, 0.8686]
      - [2618, 0.9397]
      - [702, 0.1449]
      - [1292, 0.5585]
      - [1022, 0.8010]
      - [10539, 0.1182]
      - [29123, 0.7085]
      - [558, 0.1071]
      - [2425, 0.7465]
      - [20823, 1.7740]
      - [3019, 0.0782]
      - [1070, 0.4796]
      - [4278, 0.8253]
      - [1351, 0.4985]
      - [691, 0.6067]
      - [616, 0.4284]
      - [526, 0.2868]
      - [4024, 0.9706]
reproduce:
  command: "see Zenodo 10.5281/zenodo.25525251 (WBC16 archive: scripts, frozen criteria, check tables, decoy control, a figure per companion)"
  files:
    - path: findings/code/gaia-dr4-98-uncatalogued-companions-acceleration-solution-stars/catalog.csv
      label: All 98 companions, 42 new and 56 listed before (column status), with Gaia DR4/DR3 ids, host ids, positions, astrometry, separations, velocities, and where the others had been listed
    - path: findings/assets/gaia-dr4-98-uncatalogued-companions-acceleration-solution-stars/overview.jpg
      label: v_rel/v_esc vs separation for all 118 candidates (new, listed before, removed) and sky positions of the 42 and the 56
  data_inputs: "Gaia DR4 all_source_astrometry cones around the 60,261 Gaia DR4 acceleration/jerk-solution stars at parallax 5-10 mas (ESA Gaia TAP); full method, checks and tables in Zenodo 10.5281/zenodo.25525251"
credit:
  observed_by: "ESA Gaia; Pan-STARRS1"
  measured_by: "Gaia DR4 astrometry"
  found_by: "Carl Zimmerman"
data:
  survey: "Gaia"
  release: "DR4"
  usage_rules: "Public ESA Gaia archive data; Pan-STARRS DR2 public"
known_check:
  date: "2026-12-22"
  sources: ["WDS (by host, separation and PA, both directions)", "Shariat et al. 2025", "SUPERWIDE (vetted and unvetted)", "Zavada & Piska 2020", "Zavada & Piska 2021", "El-Badry et al. 2021", "Tian et al. 2020", "El-Badry & Rix 2018", "Kervella et al. 2022", "Nagarajan & El-Badry 2024", "Multiple Star Catalog", "Andrews et al. 2017", "Sapozhnikov et al. 2020", "Jimenez-Esteban et al. 2019", "Oh et al. 2017", "Moschella et al. 2022", "NESSI", "Gaia nearby-star catalogue", "Heintz et al. 2022", "Gonzalez-Payo et al. 2023", "Tokovinin 2022", "SLoWPoKES-II", "SLoWPoKES", "GAMBLES", "Deacon et al. 2014", "Medan & Lepine 2023", "CCDM", "Mugrauer 2019", "Mugrauer & Michel 2020", "Mugrauer & Michel 2021", "Gaia DR4 NSS tables", "SIMBAD", "Zenodo", "OpenAlex", "Skydex"]
  result: "Of the 98, 23 are in a catalogue that vetted the system and 33 only in lists of unvetted or candidate systems; 42 are in none of the 29 lists, searched by Gaia DR4, DR3 and DR2 id and by position. No WDS entry fits any of the 98. SIMBAD double-star entries were checked on 2026-12-18."
reported_to: "Zenodo 10.5281/zenodo.25525251 (version 1.1, 2026-12-22); not yet to WDS"
---
## Plain-language summary
Some stars wobble in Gaia's measurements because an unseen companion pulls on them. Our search found 98 more distant stars that move through space with such wobbling stars, so each system is probably a triple: a close unseen pair plus a wide third star. We first said that no catalogue listed any of them. That was wrong: 56 had been listed before. The other 42 are in none of the 29 lists we have now checked.

## Introduction
Gaia DR4 fits an acceleration (or jerk) to the motion of stars whose path curves under the pull of an unseen companion. A wide co-moving star around such a host makes a hierarchical triple, the kind of system that matters for wide-binary tests of gravity and for how close binaries form. We searched around the 60,261 acceleration-solution stars at parallax 5-10 mas (100-200 pc).

## Methods
Gaia DR4 all-source stars within 30,000 AU of each host with matching parallax (3 sigma), matching proper motion (5 sigma or the orbital allowance), clean astrometry, no NSS solution of their own, and sky-plane relative velocity below escape speed; 118 were absent, by Gaia DR4 number, from the wide-binary catalogues and WDS positions checked. Each was then checked for parallax quality and agreement with its host (host parallax/error >= 10 and >= 4.5 mas, companion parallax/error >= 5, within 3 sigma with a 0.05 mas allowance), against WDS by host, separation and position angle, SIMBAD, Pan-STARRS DR2, and Zenodo/OpenAlex/Skydex by Gaia id, and re-screened in a fresh Gaia field with 8 decoy motions (10 and 20 km/s in +/-RA, +/-Dec). The criteria were frozen before the checks ran. Version 1.1 looked every companion up again in 29 lists of double and multiple stars, by its Gaia DR4, DR3 and DR2 numbers and, separately, by its position at each list's epoch.

## Results
98 pass every check of parallax, motion, imaging and chance alignment. 42 of them are in none of the 29 lists: 37 are bound in projection by Newtonian escape speed and 5 only under the a0-line escape speed (a0 = 9.36e-11 m/s^2). 23 are in a catalogue that vetted the system and 33 only in lists of unvetted or candidate systems. In 11 of the 42 systems the companion or its host is a listed member of a star cluster or moving group, where neighbours can share a motion without being bound to each other. The decoys give a mean of 0 chance co-movers per run against 124 real ones in the same 115 fields, so these are physical co-movers. Host masses are from absolute magnitude and leave out the unseen companion, so the escape speeds used are lower limits. In catalog.csv the column status says which star is new and listed_in says where the others had been listed.

## Discussion
Boundness is projected and two-dimensional; radial velocities agreeing within about 1 km/s would confirm each wide pair in 3D. The 5 bound only on the a0 line depend on the gravity law and the unknown line-of-sight separation, and they are no evidence for that law: they exceed the Newtonian limit by at most 0.06 km/s, while their hosts, which circle an unseen partner, changed their own velocity by 0.7 to 5.2 km/s in the 5.5 years of DR4. With better star masses none of the 42 changes its group (columns v_ratio_better_masses and tier_better_masses). No names are proposed. Full note, scripts and figures: Zenodo 10.5281/zenodo.25525251. A companion search around Gaia DR4 resolved binaries is skydex.org/gaia-dr4-304-uncatalogued-companions-resolved-binaries.

## Corrections
- 2026-12-20: radial-velocity follow-up, no withdrawal. 16 of the 98 have Gaia DR4 radial velocities for both the companion and the host; all 16 are consistent with a Newtonian-bound pair in 3D (15 agree within 3 sigma + 1 km/s, 1 within the remaining escape-speed room); the hosts' inner orbits are not removed. Column rv_3d in catalog.csv gives the result per companion (blank: no RV for C or host).
- 2026-12-22: claim corrected. This page said that none of the 98 was in a published catalogue. 56 of them were: 23 in a catalogue that vetted the system and 33 only in lists of unvetted or candidate systems. HD 73997, named here as the brightest, was one of those 56. The first check had compared Gaia DR4 numbers with catalogues that carry DR1, DR2 or EDR3 numbers, and it had not searched several lists. 42 are still in none of the 29 lists checked. Counts, plot, figure and catalog.csv now tell the two apart. The page id keeps its original number. New version of the note: Zenodo 10.5281/zenodo.25525251 (version 1.1).
