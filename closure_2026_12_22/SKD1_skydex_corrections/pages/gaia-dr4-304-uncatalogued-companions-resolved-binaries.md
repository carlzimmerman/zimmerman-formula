---
id: gaia-dr4-304-uncatalogued-companions-resolved-binaries
name: "128 Uncatalogued Gaia DR4 Wide-Binary Companions"
batch_count: 128
short_description: "128 uncatalogued stars moving with Gaia DR4 binaries, and 134 that older lists already had"
claim: "Gaia DR4 astrometry shows 262 co-moving third stars of Gaia DR4 resolved binaries. 128 of them are in none of the 29 lists of double and multiple stars now checked. The other 134 had been listed before; the earlier claim that all 262 were uncatalogued is withdrawn. A proper-motion decoy test in the same fields gives a mean of 0.125 chance co-movers against 378 real ones."
claim_type: new discovery
kind: wide binary companions (batch)
uat: [Wide binary stars, Trinary stars, Multiple stars, Astrometry]
moving: false
discoverer: "Carl Zimmerman (GitHub account as on the live page)"
discovered_date: "2026-12-18"
viewer: data-plot
identifiers:
  - "Informal names: Bandit (HD 108973), Smokey, Crispy Chicken (Gaia DR4 3966667043935767168), Fried Okra (own Skydex pages; all four were listed before); the rest Zimmerman 2-301"
summary_rows:
  - label: new companions
    value: "128 (119 Newtonian-bound, 9 bound only on the a0 line)"
  - label: listed before
    value: "134 (82 in vetted catalogues, 52 only as unvetted candidates)"
  - label: candidates checked
    value: "354 (18 in WDS, 1 on Skydex, 3 not recovered, 28 failed Pan-STARRS, 42 failed the parallax check, 134 listed before)"
  - label: decoy control (8 shifted motions, 344 fields)
    value: "378 real vs 0.125 per decoy"
  - label: magnitude range of the new ones
    value: "G 6.8 - 20.5 (median 16.1)"
  - label: projected separation of the new ones
    value: "431 - 27,753 AU (median 1,727)"
viewer_data:
  export_pill: "128 new co-moving companions · 134 listed before · decoys 0.125 vs 378 real"
  plot:
    mode: scatter
    x_label: Projected separation (AU)
    y_label: v_rel / v_esc (Newtonian)
    x_log: true
    y_ref: 1.0
    legend_pos: top-left
    annotations:
    - x: 28721
      y: 0.8941
      text: "Smokey"
      align: left
      color: '#111827'
    - x: 5038
      y: 0.5525
      text: "Bandit (0.77 with its corrected mass)"
      align: left
      color: '#111827'
    - x: 992
      y: 0.4914
      text: "Fried Okra"
      align: left
      color: '#111827'
    - x: 5450
      y: 0.0614
      text: "Crispy Chicken"
      align: left
      color: '#111827'
    series:
    - label: in none of the lists, Newtonian-bound (119)
      color: '#2563eb'
      style: points
      points:
      - [3110, 0.8721]
      - [431, 0.7697]
      - [1320, 0.9555]
      - [1002, 0.8577]
      - [861, 0.7093]
      - [730, 0.3411]
      - [1048, 0.1979]
      - [6324, 0.4838]
      - [2075, 0.8626]
      - [990, 0.8328]
      - [1157, 0.2787]
      - [807, 0.5669]
      - [1145, 0.8406]
      - [1291, 0.9210]
      - [3221, 0.9863]
      - [4473, 0.2769]
      - [18596, 0.4714]
      - [2391, 0.8423]
      - [1050, 0.5026]
      - [1830, 0.6542]
      - [5213, 0.8133]
      - [1387, 0.8911]
      - [1606, 0.7093]
      - [654, 0.3604]
      - [1683, 0.4553]
      - [1810, 0.7372]
      - [901, 0.6425]
      - [3005, 0.9880]
      - [1789, 0.8729]
      - [1260, 0.7315]
      - [3915, 0.9861]
      - [16950, 0.6568]
      - [1229, 0.8443]
      - [19026, 0.6421]
      - [1003, 0.7978]
      - [5026, 0.9878]
      - [10848, 0.8318]
      - [774, 0.5075]
      - [847, 0.9507]
      - [918, 0.3416]
      - [2027, 0.9969]
      - [3251, 0.5380]
      - [1125, 0.5089]
      - [935, 0.5941]
      - [1463, 0.2597]
      - [939, 0.1917]
      - [1158, 0.6977]
      - [9756, 0.3599]
      - [1003, 0.2171]
      - [3970, 0.9755]
      - [3265, 0.9152]
      - [1480, 0.7395]
      - [1160, 0.2600]
      - [1019, 0.2255]
      - [1069, 0.4976]
      - [20654, 0.8725]
      - [860, 0.5275]
      - [1900, 0.8753]
      - [7697, 0.3559]
      - [11367, 0.7696]
      - [483, 0.2853]
      - [1548, 0.8046]
      - [2713, 0.5520]
      - [4439, 0.6651]
      - [3509, 0.1536]
      - [2089, 0.8208]
      - [8463, 0.8075]
      - [9772, 0.9110]
      - [6421, 0.8459]
      - [1072, 0.8223]
      - [3845, 0.4631]
      - [771, 0.9232]
      - [1144, 0.9101]
      - [1712, 0.1867]
      - [769, 0.2429]
      - [3391, 0.7120]
      - [556, 0.0980]
      - [1850, 0.5292]
      - [1658, 0.5986]
      - [7793, 0.4883]
      - [3868, 0.1715]
      - [13312, 0.8425]
      - [982, 0.9192]
      - [1200, 0.4362]
      - [3157, 0.4195]
      - [1513, 0.2202]
      - [1952, 0.9070]
      - [2049, 0.2472]
      - [1583, 0.9097]
      - [1791, 0.8610]
      - [909, 0.6665]
      - [4927, 0.5001]
      - [1353, 0.6993]
      - [2927, 0.9430]
      - [5121, 0.7695]
      - [1334, 0.7790]
      - [27398, 0.9375]
      - [1190, 0.6342]
      - [910, 0.4157]
      - [3998, 0.7232]
      - [3069, 0.1129]
      - [1438, 0.9426]
      - [1251, 0.8932]
      - [1742, 0.7534]
      - [693, 0.4868]
      - [564, 0.5472]
      - [1515, 0.5982]
      - [4739, 0.5601]
      - [3692, 0.2257]
      - [1469, 0.4171]
      - [1117, 0.4894]
      - [859, 0.9767]
      - [1093, 0.5780]
      - [10337, 0.8057]
      - [12461, 0.7060]
      - [8892, 0.9964]
      - [916, 0.6084]
      - [1593, 0.7409]
      - [1496, 0.7301]
    - label: in none of the lists, bound only on the a0 line (9)
      color: '#ea580c'
      style: points
      points:
      - [23537, 1.7795]
      - [16734, 1.3643]
      - [19137, 1.1705]
      - [23482, 1.3123]
      - [13387, 1.2223]
      - [26318, 1.2558]
      - [27753, 1.7631]
      - [17145, 1.4102]
      - [10696, 1.2105]
    - label: listed before (134)
      color: '#9ca3af'
      style: points
      points:
      - [20353, 0.5001]
      - [9987, 0.4505]
      - [2150, 0.5852]
      - [1186, 0.8833]
      - [3267, 0.5608]
      - [6877, 0.3446]
      - [7051, 0.0764]
      - [19703, 1.2139]
      - [20991, 0.6113]
      - [3316, 0.8815]
      - [7494, 0.3840]
      - [1158, 0.7516]
      - [2538, 0.5092]
      - [527, 0.1108]
      - [4072, 0.8970]
      - [3663, 0.8762]
      - [1057, 0.7748]
      - [2464, 0.7497]
      - [10944, 1.1062]
      - [2443, 0.7004]
      - [975, 0.7341]
      - [1427, 0.4196]
      - [2640, 0.2728]
      - [18080, 1.4986]
      - [10529, 1.1339]
      - [3750, 0.6848]
      - [1338, 0.8261]
      - [2458, 0.6513]
      - [4546, 0.5056]
      - [1719, 0.0747]
      - [15187, 0.9300]
      - [26813, 1.6504]
      - [11180, 0.7092]
      - [11516, 1.1662]
      - [3431, 0.4132]
      - [2574, 0.3149]
      - [12206, 0.7057]
      - [1516, 0.9156]
      - [3070, 0.7434]
      - [5920, 0.8927]
      - [656, 0.9668]
      - [1234, 0.5543]
      - [1349, 0.9294]
      - [28721, 0.8941]
      - [5038, 0.5525]
      - [635, 0.6900]
      - [1044, 0.4785]
      - [2145, 0.4257]
      - [12532, 0.8851]
      - [5676, 0.7895]
      - [5015, 1.0340]
      - [13861, 0.6433]
      - [1853, 0.0890]
      - [1442, 0.8219]
      - [8828, 0.9700]
      - [950, 0.3584]
      - [2502, 0.7247]
      - [2519, 0.6861]
      - [1712, 0.5787]
      - [605, 0.5226]
      - [716, 0.8387]
      - [8640, 0.9226]
      - [5759, 0.8439]
      - [626, 0.4808]
      - [3683, 0.5652]
      - [2849, 0.3202]
      - [945, 0.5241]
      - [2023, 0.3510]
      - [957, 0.4867]
      - [7877, 0.5958]
      - [5818, 1.0240]
      - [4680, 0.4590]
      - [12481, 0.7507]
      - [743, 0.1247]
      - [18946, 0.9383]
      - [1205, 0.7471]
      - [871, 0.5342]
      - [7205, 0.6460]
      - [1758, 0.9305]
      - [929, 0.2524]
      - [1590, 0.4974]
      - [589, 0.4506]
      - [1286, 0.6563]
      - [1702, 0.6316]
      - [967, 0.5559]
      - [13809, 1.3846]
      - [428, 0.1329]
      - [1548, 0.9737]
      - [3529, 0.9530]
      - [803, 0.4365]
      - [21209, 1.4681]
      - [17956, 0.4505]
      - [29052, 1.3029]
      - [2553, 0.1786]
      - [4129, 0.3245]
      - [1213, 0.8646]
      - [1014, 0.3058]
      - [24296, 0.6767]
      - [4605, 1.0305]
      - [27962, 0.9945]
      - [1074, 0.5687]
      - [3061, 0.7179]
      - [5450, 0.0614]
      - [1778, 0.6757]
      - [2347, 0.7172]
      - [15259, 1.0463]
      - [8243, 1.1468]
      - [3551, 0.7223]
      - [990, 0.3992]
      - [711, 0.7247]
      - [17887, 0.4973]
      - [719, 0.9530]
      - [6728, 0.9327]
      - [9014, 0.1824]
      - [1541, 0.8324]
      - [11555, 0.9464]
      - [795, 0.6081]
      - [992, 0.4914]
      - [4415, 0.7742]
      - [3867, 1.0016]
      - [1457, 0.5743]
      - [3605, 0.9853]
      - [1244, 0.4144]
      - [1143, 0.7951]
      - [696, 0.4219]
      - [891, 0.3560]
      - [3097, 0.2735]
      - [1021, 0.2751]
      - [1583, 0.1765]
      - [19979, 0.9493]
      - [3965, 0.7621]
      - [629, 0.7167]
      - [10506, 1.1647]
      - [680, 0.6724]
reproduce:
  command: "see Zenodo 10.5281/zenodo.25525206 (WBC14 archive: scripts, tables, decoy control, a figure per companion)"
  files:
    - path: findings/code/gaia-dr4-304-uncatalogued-companions-resolved-binaries/catalog.csv
      label: All 262 companions, 128 new and 134 listed before (column status), with names, Gaia DR4/DR3 ids, host ids, positions, astrometry, separations, velocities, and where the others had been listed
    - path: findings/assets/gaia-dr4-304-uncatalogued-companions-resolved-binaries/overview.jpg
      label: v_rel/v_esc vs separation for all 354 candidates (new, listed before, removed) and sky positions of the 128 and the 134
  data_inputs: "Gaia DR4 all_source_astrometry cones around 191,477 nss_resolved_pair binaries (ESA Gaia TAP); full method, checks and tables in Zenodo 10.5281/zenodo.25525206"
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
  result: "Of the 262, 82 are in a catalogue that vetted the system and 52 only in lists of unvetted or candidate systems; 128 are in none of the 29 lists, searched by Gaia DR4, DR3 and DR2 id and by position. No WDS entry fits any of the 262. SIMBAD double-star entries were checked on 2026-12-18."
reported_to: "Zenodo 10.5281/zenodo.25525206 (version 1.2, 2026-12-22); not yet to WDS"
---
## Plain-language summary
Many stars that look like pairs are really triples: a third star far out moves through space with the pair. Our search found 262 such third stars around Gaia DR4 double stars. We first said that no catalogue listed any of them. That was wrong: 134 had been listed before. The other 128 are in none of the 29 lists we have now checked.

## Introduction
Wide binaries and triples are used to test gravity at low accelerations, and unseen third stars bias those tests. We searched around 191,477 resolved binaries of Gaia DR4 (100-200 pc, 20-5,000 AU apart) for co-moving third stars.

## Methods
Gaia DR4 all-source stars within 30,000 AU of each binary with matching parallax (3 sigma), matching proper motion (5 sigma or the orbital allowance), clean astrometry and sky-plane relative velocity below escape speed; 354 were absent, by Gaia DR4 number, from SUPERWIDE, Tian+2020, El-Badry+2018/2021, NESSI, Moschella+2022, Gonzalez-Payo+2023 and the Gaia DR4 multiple-star tables. Each was then checked against WDS by host, separation and position angle, SIMBAD, Pan-STARRS DR2, and Zenodo/OpenAlex/Skydex by Gaia id, and re-screened in a fresh Gaia field with 8 decoy motions (10 and 20 km/s in +/-RA, +/-Dec). Version 1.1 then re-checked every companion and host parallax against Gaia DR4 gaia_source (host parallax/error >= 10 and >= 4.5 mas, companion parallax/error >= 5, agreement within 3 sigma with a 0.05 mas allowance). Version 1.2 looked every companion up again in 29 lists of double and multiple stars, by its Gaia DR4, DR3 and DR2 numbers and, separately, by its position at each list's epoch.

## Results
262 pass every check of parallax, motion, imaging and chance alignment. 128 of them are in none of the 29 lists: 119 are bound in projection by Newtonian escape speed and 9 only under the a0-line escape speed (a0 = 9.36e-11 m/s^2). 82 are in a catalogue that vetted the system, most of them among the resolved triples of Shariat et al. 2025, and 52 only in lists of unvetted or candidate systems. In 3 of the 128 systems the companion or its host is a listed member of a star cluster or moving group, where neighbours can share a motion without being bound to each other. The decoys give a mean of 0.125 chance co-movers per run against 378 real ones in the same 344 fields, so these are physical co-movers. The four with nicknames and their own pages, Bandit, Smokey, Crispy Chicken and Fried Okra, had all been listed before. In catalog.csv the column status says which star is new and listed_in says where the others had been listed.

## Discussion
Boundness is projected and two-dimensional; radial velocities agreeing within about 1 km/s would confirm each triple in 3D. The 9 bound only on the a0 line depend on the gravity law and on the unknown line-of-sight separation, and they are no evidence for that law: the host star also circles its partner, and against the centre of mass of the host pair 5 of the 9 are ordinary Newtonian companions, 2 stay between the two limits and 2 exceed both (of the 119: 107, 3 and 9). The escape speeds use masses from a brightness relation for normal stars, which is held constant for very faint and very bright stars. With better masses 6 of the 119 leave the Newtonian-bound group, 3 to the a0 line and 3 beyond both limits, and none of the 9 changes (columns v_ratio_better_masses and tier_better_masses; the groups and the plot keep the masses of the note). The decoy test shows co-motion; it does not decide which law binds them. Full note, scripts and figures: Zenodo 10.5281/zenodo.25525206.

## Corrections
- 2026-12-18: superseded counts withdrawn. Version 1.0 (Zenodo 10.5281/zenodo.25392991) listed 304 companions; its 3-sigma parallax test let distant background stars through where a host pair's parallax was poor. Version 1.1 (Zenodo 10.5281/zenodo.25397900) re-checks every parallax and withdraws 42 stars, listed with reasons in the note and in WBC14_parallax.csv; 262 remain (237 Newtonian-bound, 25 a0-line only). The page id keeps its original number. The version 1.0 Crispy Chicken (HD 156924, skydex.org/crispy-chicken-gaia-dr4-1360196939846587136) is withdrawn; the nickname moved to Gaia DR4 3966667043935767168.
- 2026-12-20: radial-velocity follow-up, no withdrawal. 39 of the 262 have Gaia DR4 radial velocities for both the companion and the host; 38 agree in 3D (within 3 sigma + 1 km/s; shuffled velocities agree only 34% of the time). Zimmerman 266 (Gaia DR4 1967171682449670016) differs by 10 km/s (6.9 sigma) from the host centre of mass, but host A's radial velocity varies (renormalised GOF 32.7, likely itself a spectroscopic binary), host B has 3 RV transits, and A and B differ by 10 km/s from each other; it stays listed with a flag. Column rv_3d in catalog.csv gives the result per companion (blank: no RV for C or host).
- 2026-12-22: claim corrected. This page said that none of the 262 was in a published catalogue. 134 of them were: 82 in a catalogue that vetted the system (most in Shariat et al. 2025, PASP 137, 094201) and 52 only in lists of unvetted or candidate systems (mostly SUPERWIDE's unvetted pairs and the candidates of Zavada & Piska 2020 and 2021). The first check had compared Gaia DR4 numbers with catalogues that carry DR1, DR2 or EDR3 numbers, and it had not searched several lists. 128 are still in none of the 29 lists checked. Counts, plot, figure and catalog.csv now tell the two apart. None of the four nicknamed stars is new. The page id keeps its original number. New version of the note: Zenodo 10.5281/zenodo.25525206 (version 1.2).
- 2026-12-22: three smaller points. (1) The list of names still gave HD 156924 as Crispy Chicken; that star was withdrawn on 2026-12-18. (2) A follow-up by Eric Sammons on Bandit showed that its mass was too high. All masses were redone; the effect on the groups is given under Discussion. (3) Ten of the 28 stars dropped for Pan-STARRS were dropped by mistake, because the first look-ups had failed. They are not in this list.
