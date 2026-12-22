# WBC14 — verification of the WBC13+ uncatalogued third stars

> **CORRECTION, version 1.2 (2026-12-22): 128 of the 262 are uncatalogued, not all of them.** 134 had been listed before: the
> comparison used Gaia DR4 identifiers against catalogues with older ones, and several lists had not been searched. None of the four
> nicknamed stars is new. Published as **10.5281/zenodo.25525206**; lists, checks and reasons in [WIN2](../../closure_2026_12_21/WIN2_corrected_records/README.md).


> **CORRECTION, version 1.1 (2026-12-18): 262 companions, not 304.** A parallax re-check (`ADDENDUM_B_PARALLAX.md`,
> `WBC14_parallax.py`) withdraws 42 of the 304: the screen's 3-sigma parallax test let distant background stars
> through where the host pair's parallax was poor. Rule: host parallax/error >= 10, host parallax >= 4.5 mas, companion
> parallax/error >= 5, |plx_C - plx_host| / sqrt(err_C^2 + err_host^2 + 0.05^2) < 3. **262 survive** (237 Newtonian-bound,
> 25 a0-only): `WBC14_new_v1_1.csv`; every check in `WBC14_parallax.csv`. Survivors keep their v1.0 names; withdrawn names
> are retired. Crispy Chicken (HD 156924) is withdrawn; the nickname moves to Gaia DR4 3966667043935767168 (ex-Zimmerman 149,
> G 16.5, 5,450 AU, v_rel/v_esc 0.061). Published as a new Zenodo version: **10.5281/zenodo.25397900** (v1.0 stays at
> 10.5281/zenodo.25392991). Receipt `note/WBC14_zenodo_record_v1_1.json`. The sections below describe v1.0.

Criteria: `FROZEN_CRITERIA.md` (committed alone before any result). Addendum A (literature search by Gaia id)
was added after the freeze, before the final tiers were computed; it can only remove stars.

**Input.** 354 unique third stars that the WBC13+ sweep listed as uncatalogued (waves 1, 2 partial and 3 partial
as of 2026-12-18 11:09; 318 Newtonian-bound, 36 bound only on the a0 line). WBC13+ had already removed every
star found by Gaia id in SUPERWIDE, Tian+2020, El-Badry & Rix 2018, El-Badry+2021, NESSI and Moschella+2022, by a
5" WDS cone around C and a 3" González-Payo cone.

**Result: 304 NEW** (271 Newtonian-bound, 33 bound only on the a0 line). 50 dropped:

| check | dropped | script / table |
|---|---|---|
| WDS by host, separation and position angle (C listed as a component of the host) | 18 | `WBC14_wds.py`, `WBC14_wds.csv` |
| SIMBAD 3" cone, double-star designation | 0 beyond those 18 (all 10 SIMBAD doubles are among them) | `WBC14_simbad.py`, `WBC14_simbad.csv` |
| Zenodo / OpenAlex / Skydex by DR4 and DR3 id | 1 (2077186823061026688, listed in a control table of another Skydex finding) | `WBC14_literature.py`, `WBC14_literature.csv` |
| not recovered as bound in its own DR4 field | 3 | `WBC14_fields.py`, `WBC14_targets_decoy.csv` |
| PS1 DR2 position inconsistent with the DR4 motion | 16 (mostly G < 12.6, saturated, or within 5" of a host) | `WBC10_ps1.py` (WBC10 lane), `WBC14_ps1.csv` |
| no PS1 detection within 3" | 12 | same |

**Decoy control in the targets' own fields** (344 DR4 cones, 30·ϖ" around each host pair, WBC10's screen):
reliable bound rows for the real host motion 330 Newtonian-bound + 48 bound only on the a0 line; for the 8 decoy
motions (10 and 20 km/s in ±RA, ±Dec) 1 row in total (mean 0.125 per decoy) and 0 respectively. No target's own
field holds any reliable decoy row in its tier (`BUSY_FIELD` 0). The chance fraction in these fields is about
4 × 10⁻⁴: the companions are physical co-movers. The test does not say which gravity law binds them; the a0-line
tier is a reading of the 2-D projected velocities, not a selection.

**SIMBAD among the 304.** 229 have no SIMBAD object within 3"; 75 have one with no double-star designation
(HD/BD/TYC/2MASS/Gaia names, some white dwarfs and emission-line stars).

**NEW companions:** G 6.5–20.9 (median 16.2), projected separation 428–29,052 AU (median 2,417).
`WBC14_new.csv` lists all 304; `WBC14_final.csv` carries every check per target.

**Informal names** (proposed by Carl, not IAU or WDS designations; BD+17 3346 C is Zimmerman 1):

| name | Gaia DR4 | G | separation | v_rel/v_esc | why |
|---|---|---|---|---|---|
| Bandit | 1533758183184133120 (HD 108973) | 6.54 | 5,038 AU | 0.55 | brightest new companion |
| Smokey | 1582967856877986048 | 11.83 | 28,721 AU | 0.89 | widest Newtonian-bound new companion |
| Crispy Chicken | 1360196939846587136 | 9.84 | 960 AU | 0.012 | most tightly bound |
| Fried Okra | 1837130449376223232 | 16.30 | 992 AU | 0.49 | nearest (ϖ 9.91 mas) Newtonian-bound |

Every other NEW star is Zimmerman 2, 3, … in order of right ascension (Zimmerman 2–301).

**Figures.** `WBC14_overview.png` (all 354, NEW highlighted, sky positions). `WBC14_figures.py` draws one
two-panel figure per NEW star (sky offsets with DR4 proper-motion arrows; v_rel against separation with the
Newtonian and a0-line escape-speed curves); the 304 figures go with the Zenodo record, not into this folder.

**Caveats.** Boundness is projected and two-dimensional (no radial velocities). Chunks of WBC13+ finished
after 11:09 on 2026-12-18 are not in this lane. Information only; adopts nothing; changes no gate word.

**Published.** Zenodo 10.5281/zenodo.25392991 (2026-12-18): NOTE.pdf, WBC14_new.csv, WBC14_final.csv and
WBC14_archive.zip (scripts, tables, note source, 304 figures); receipt `note/WBC14_zenodo_record.json`;
decision `note/CARL_DECISION_2026-12-18_ZENODO.md`.

**Skydex.** Submitted 2026-12-18 as one pull request (macrogrants/skydex #2278): the batch finding
`gaia-dr4-304-uncatalogued-companions-resolved-binaries` (all 304, interactive v_rel/v_esc plot, catalog CSV,
overview figure) and four individual pages for Bandit, Smokey, Crispy Chicken and Fried Okra, generated by
`WBC14_skydex.py`. Skydex asks for one batch entry rather than a page per object, so the other 300 are only on the
batch page.

**Radial velocities (WBC17, 2026-12-20).** 39 of the 262 have Gaia DR4 RVs for C and host: 38 agree in 3D; Zimmerman 266
is 6.9σ off a host whose own RVs are unreliable and stays listed with a flag (closure_2026_12_20/WBC17_rv_3d_check).
