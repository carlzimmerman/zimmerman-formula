#!/usr/bin/env python3
"""Write one Skydex batch finding for the WBC16 new companions (findings/<id>.md, catalog.csv, overview.jpg).

Usage: SKYDEX_AUTHOR='Name (@handle)' python3 WBC16_skydex.py SKYDEX_REPO_DIR    (run in the lane folder)
Every number on the page is computed from WBC16_new.csv, WBC16_final.csv and WBC16_field_control_summary.csv.
"""
import os
import sys
from pathlib import Path

import pandas as pd
from PIL import Image

DOI = "10.5281/zenodo.25400156"
AUTHOR = os.environ.get("SKYDEX_AUTHOR", "")


def q(s):
    return '"' + str(s).replace('"', "'") + '"'


def main():
    if not AUTHOR:
        sys.exit("set SKYDEX_AUTHOR")
    repo = Path(sys.argv[1])
    N = pd.read_csv("WBC16_new.csv")
    F = pd.read_csv("WBC16_final.csv")
    C = pd.read_csv("WBC16_field_control_summary.csv").set_index("tier")
    n, nin = len(N), len(F)
    nb, fw = N[N.tier != "framework_only"], N[N.tier == "framework_only"]
    real = int(C.real.sum()); dmean = float(C.decoy_mean.sum()); fields = int(C.fields.iloc[0])
    fails = F.fail.fillna("").value_counts()
    ps1 = int(sum(v for k, v in fails.items() if str(k).startswith("PS1")))
    removed = f"{int(fails.get('parallax', 0))} parallax, {int(fails.get('WDS', 0))} in WDS, {int(fails.get('SIMBAD double', 0))} SIMBAD double star, {int(fails.get('already published', 0))} already on Skydex, {ps1} failed Pan-STARRS"
    fid = f"gaia-dr4-{n}-uncatalogued-companions-acceleration-solution-stars"
    code = repo / "findings" / "code" / fid; code.mkdir(parents=True, exist_ok=True)
    cat = N[["third_sid", "dr3_source_id", "tier", "sid_A", "ra", "dec", "G", "plx", "pmra", "pmdec", "th_min", "sep_AU",
             "v_rel", "v_esc", "v_esc_fw", "v_ratio", "simbad_id"]].sort_values("ra").copy()
    cat = cat.rename(columns={"third_sid": "gaia_dr4_companion", "dr3_source_id": "gaia_dr3_companion", "sid_A": "gaia_dr4_host"})
    cat["tier"] = cat.tier.map({"clean_pending_simbad": "newtonian_bound", "framework_only": "a0_line_only"})
    for c in ("gaia_dr4_companion", "gaia_dr4_host"):
        cat[c] = cat[c].astype("int64")
    cat["gaia_dr3_companion"] = cat.gaia_dr3_companion.astype("Int64")
    cat.to_csv(code / "catalog.csv", index=False, float_format="%.6g")
    a = repo / "findings" / "assets" / fid; a.mkdir(parents=True, exist_ok=True)
    im = Image.open("WBC16_overview.png").convert("RGB"); im.thumbnail((1400, 1400))
    for qq in (85, 75, 65):
        im.save(a / "overview.jpg", "JPEG", quality=qq, optimize=True)
        if (a / "overview.jpg").stat().st_size <= 150_000:
            break
    N["simbad_id"] = N.simbad_id.str.split().str.join(" ")
    b = N.sort_values("G").iloc[0]

    def pts(d):
        return "\n".join(f"      - [{x:.0f}, {y:.4f}]" for x, y in zip(d.sep_AU, d.v_ratio))
    y = f"""---
id: {fid}
name: {q(f'{n} Uncatalogued Companions of Gaia DR4 Accelerating Stars')}
batch_count: {n}
short_description: "{n} uncatalogued stars moving with Gaia DR4 stars that already have an unseen companion: candidate triples"
claim: {q(f'Gaia DR4 astrometry reveals {n} co-moving wide companions of Gaia DR4 stars with astrometric acceleration solutions (each host already has an unseen close companion) that none of the checked double-star catalogues or publication searches lists; a proper-motion decoy test in the same {fields} fields gives a mean of {dmean:g} chance co-movers against {real} real ones.')}
claim_type: new discovery
kind: wide binary companions (batch)
uat: [Wide binary stars, Trinary stars, Multiple stars, Astrometry]
moving: false
discoverer: {q(AUTHOR)}
discovered_date: "2026-12-18"
viewer: data-plot
identifiers:
  - "Brightest: Gaia DR4 {int(b.third_sid)} ({b.simbad_id}), companion of Gaia DR4 {int(b.sid_A)}"
summary_rows:
  - label: new companions
    value: "{n} ({len(nb)} Newtonian-bound, {len(fw)} bound only on the a0 line)"
  - label: candidates checked
    value: "{nin} ({removed})"
  - label: decoy control (8 shifted motions, {fields} fields)
    value: "{real} real vs {dmean:g} per decoy"
  - label: magnitude range
    value: "G {N.G.min():.1f} - {N.G.max():.1f} (median {N.G.median():.1f})"
  - label: projected separation
    value: "{N.sep_AU.min():,.0f} - {N.sep_AU.max():,.0f} AU (median {N.sep_AU.median():,.0f})"
viewer_data:
  export_pill: "{n} new co-moving companions of accelerating Gaia DR4 stars · decoys {dmean:g} vs {real} real"
  plot:
    mode: scatter
    x_label: Projected separation (AU)
    y_label: v_rel / v_esc (Newtonian)
    x_log: true
    y_ref: 1.0
    legend_pos: top-left
    series:
    - label: Newtonian-bound ({len(nb)})
      color: '#2563eb'
      style: points
      points:
{pts(nb)}
    - label: bound only on the a0 line ({len(fw)})
      color: '#ea580c'
      style: points
      points:
{pts(fw)}
reproduce:
  command: {q('see Zenodo ' + DOI + ' (WBC16 archive: scripts, frozen criteria, check tables, decoy control, a figure per companion)')}
  files:
    - path: findings/code/{fid}/catalog.csv
      label: All {n} new companions with Gaia DR4/DR3 ids, host id, positions, astrometry, separations and velocities
    - path: findings/assets/{fid}/overview.jpg
      label: v_rel/v_esc vs separation for all {nin} candidates (new vs removed) and sky positions of the {n}
  data_inputs: {q('Gaia DR4 all_source_astrometry cones around the 60,261 Gaia DR4 acceleration/jerk-solution stars at parallax 5-10 mas (ESA Gaia TAP); full method, checks and tables in Zenodo ' + DOI)}
credit:
  observed_by: "ESA Gaia; Pan-STARRS1"
  measured_by: "Gaia DR4 astrometry"
  found_by: "Carl Zimmerman"
data:
  survey: "Gaia"
  release: "DR4"
  usage_rules: "Public ESA Gaia archive data; Pan-STARRS DR2 public"
known_check:
  date: "2026-12-18"
  sources: ["WDS (by host, separation and PA)", "SUPERWIDE", "El-Badry et al. 2021", "Tian et al. 2020", "Gonzalez-Payo et al. 2023", "Gaia DR4 NSS tables", "SIMBAD", "Zenodo", "OpenAlex", "Skydex"]
  result: "{nin} candidates in; {int(fails.get('WDS', 0))} listed in WDS as a companion of the host, {int(fails.get('SIMBAD double', 0))} with a SIMBAD double-star designation, {int(fails.get('already published', 0))} already on Skydex; no publication found for the {n} under their Gaia DR4 or DR3 ids."
reported_to: {q('Zenodo ' + DOI + ' (2026-12-18); not yet to WDS')}
---
## Plain-language summary
Some stars wobble in Gaia's measurements because an unseen companion pulls on them. We found {n} more distant stars that move through space with such wobbling stars and that no catalogue lists, so each system is probably a triple: a close unseen pair plus a wide third star. The brightest is {b.simbad_id} (G {b.G:.1f}), {b.sep_AU:,.0f} AU from its host.

## Introduction
Gaia DR4 fits an acceleration (or jerk) to the motion of stars whose path curves under the pull of an unseen companion. A wide co-moving star around such a host makes a hierarchical triple, the kind of system that matters for wide-binary tests of gravity and for how close binaries form. We searched around the 60,261 acceleration-solution stars at parallax 5-10 mas (100-200 pc).

## Methods
Gaia DR4 all-source stars within 30,000 AU of each host with matching parallax (3 sigma), matching proper motion (5 sigma or the orbital allowance), clean astrometry, no NSS solution of their own, and sky-plane relative velocity below escape speed; {nin} were absent from the wide-binary catalogues and WDS positions checked. Each was then checked for parallax quality and agreement with its host (host parallax/error >= 10 and >= 4.5 mas, companion parallax/error >= 5, within 3 sigma with a 0.05 mas allowance), against WDS by host, separation and position angle, SIMBAD, Pan-STARRS DR2, and Zenodo/OpenAlex/Skydex by Gaia id, and re-screened in a fresh Gaia field with 8 decoy motions (10 and 20 km/s in +/-RA, +/-Dec). The criteria were frozen before the checks ran.

## Results
{n} pass every check: {len(nb)} are bound in projection by Newtonian escape speed and {len(fw)} only under the a0-line escape speed (a0 = 9.36e-11 m/s^2). The decoys give a mean of {dmean:g} chance co-movers per run against {real} real ones in the same {fields} fields, so these are physical co-movers. Host masses are from absolute magnitude and leave out the unseen companion, so the escape speeds used are lower limits.

## Discussion
Boundness is projected and two-dimensional; radial velocities agreeing within about 1 km/s would confirm each wide pair in 3D. The {len(fw)} bound only on the a0 line depend on the gravity law and the unknown line-of-sight separation and are listed as co-movers first. No names are proposed. Full note, scripts and a figure per companion: Zenodo {DOI}. A companion search around Gaia DR4 resolved binaries is skydex.org/gaia-dr4-304-uncatalogued-companions-resolved-binaries.
"""
    (repo / "findings" / f"{fid}.md").write_text(y)
    print("wrote", fid)


if __name__ == "__main__":
    main()
