#!/usr/bin/env python3
"""Write one Skydex finding per WBC14 NEW companion (findings/<id>.md + findings/assets/<id>/figure.jpg).

Usage: SKYDEX_AUTHOR='Name (@handle)' python3 WBC14_skydex.py FIGURE_DIR SKYDEX_REPO_DIR [--batch] [--only NAME ...] [--v1.1]
--v1.1: the corrected list after addendum B (WBC14_new_v1_1.csv, 262), Zenodo 10.5281/zenodo.25397900, with a ## Corrections section.
Run in the lane folder.  Reads WBC14_final.csv and WBC14_masses.csv; Zenodo DOI below.
"""
import os
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd

V11 = "--v1.1" in sys.argv
DOI = "10.5281/zenodo.25397900" if V11 else "10.5281/zenodo.25392991"
NNEW, NNB, NFW = (262, 237, 25) if V11 else (304, 271, 33)
TODAY = "2026-12-18"
CORR_PAGE = (f"\n## Corrections\n- {TODAY}: version 1.1 of the search (Zenodo 10.5281/zenodo.25397900) re-checked every companion's and host's Gaia DR4 parallax and withdrew 42 of the 304 version 1.0 companions as background stars. This one passes. Counts on this page now refer to the 262 survivors; version 1.0 is Zenodo 10.5281/zenodo.25392991.\n") if V11 else ""
BATCH_ID = "gaia-dr4-304-uncatalogued-companions-resolved-binaries"
AUTHOR = os.environ.get("SKYDEX_AUTHOR", "")  # discoverer line, e.g. "Name (@github-handle)"
WHY = {"Bandit": f"the brightest of the {NNEW} new companions", "Smokey": "the widest Newtonian-bound new companion",
       "Crispy Chicken": "the most tightly bound new companion", "Fried Okra": "the nearest Newtonian-bound new companion"}


def slug(name, sid):
    return f"{name.lower().replace(' ', '-')}-gaia-dr4-{sid}"


def q(s):
    return '"' + str(s).replace('"', "'") + '"'


def page(r, Hg):
    sid = int(r.third_sid)
    fid = slug(r["name"], sid)
    d = 1000 / r.plx
    fw = r.tier == "framework_only"
    bound = ("bound only under the a0-line escape speed (v_rel/v_esc,Newton = %.2f)" % r.v_ratio) if fw else ("Newtonian-bound in projection (v_rel/v_esc = %.2f)" % r.v_ratio)
    other = r.simbad_id if isinstance(r.simbad_id, str) and not r.simbad_id.startswith("Gaia DR3") else ""
    gA, gB = Hg.get(int(r.sid_A), np.nan), Hg.get(int(r.sid_B), np.nan)
    why = f" It is {WHY[r['name']]} of the search." if r["name"] in WHY else ""
    ids = [f"Gaia DR4 {sid}"]
    if r.dr3_source_id:
        ids.append(f"Gaia DR3 {int(r.dr3_source_id)}")
    if other:
        ids.append(other)
    ids += [f"Gaia DR4 {int(r.sid_A)} (host A)", f"Gaia DR4 {int(r.sid_B)} (host B)", f"Informal name: {r['name']}"]
    short = f"Uncatalogued co-moving companion {r.sep_AU:,.0f} AU from a Gaia DR4 resolved binary"
    if other:
        short = f"{other}: uncatalogued co-moving companion of a faint Gaia DR4 binary" if r.G < min(gA, gB) else short
    y = ["---", f"id: {fid}", f"name: {q(r['name'] + ' (Gaia DR4 ' + str(sid) + ')')}", f"short_description: {q(short)}",
         f"claim: {q(f'Gaia DR4 {sid} is a co-moving third star of the Gaia DR4 resolved binary {int(r.sid_A)} + {int(r.sid_B)}, {r.th_min:.2f} arcsec ({r.sep_AU:,.0f} AU projected) away, {bound}, absent from WDS, SUPERWIDE, El-Badry et al. 2021, Tian et al. 2020 and SIMBAD double-star entries.')}",
         "claim_type: new discovery", "kind: wide binary companion", "uat: [Wide binary stars, Trinary stars, Multiple stars, Astrometry]", "moving: false",
         f"discoverer: {q(AUTHOR)}", 'discovered_date: "2026-12-18"', "viewer: figure", "images:",
         f"  figure: findings/assets/{fid}/figure.jpg",
         f"  figure_caption: {q('Left: the system on the sky with Gaia DR4 proper motions (parallel arrows = co-motion). Right: sky-plane relative velocity vs projected separation with Newtonian (black) and a0-line (blue dashed) escape-speed curves for this system; grey dots are the other ' + str(NNEW - 1) + ' new companions.')}",
         f"  fov_arcsec: {max(36, int(np.ceil(2.6 * r.th_min)))}", "  survey: auto", '  blink_surveys: ["dss2", "ps1", "unwise"]',
         f"  scale_label: {q(f'{r.th_min:.1f} arcsec = {r.sep_AU:,.0f} AU at {d:.0f} pc')}",
         "coords:", f"  ra_deg: {r.ra:.7f}", f"  dec_deg: {r.dec:.7f}", "identifiers:"] + [f"  - {q(i)}" for i in ids] + [
         "summary_rows:",
         f"  - label: separation from nearer host\n    value: {q(f'{r.th_min:.2f} arcsec ({r.sep_AU:,.0f} AU projected)')}",
         f"  - label: G (C / A / B)\n    value: {q(f'{r.G:.2f} / {gA:.2f} / {gB:.2f}')}",
         f"  - label: parallax (C)\n    value: {q(f'{r.plx:.3f} mas ({d:.0f} pc)')}",
         f"  - label: proper motion (C)\n    value: {q(f'({r.pmra:.3f}, {r.pmdec:.3f}) mas/yr')}",
         f"  - label: v_rel / v_esc (Newtonian)\n    value: {q(f'{r.v_rel:.3f} / {r.v_esc:.3f} km/s = {r.v_ratio:.2f}')}",
         f"  - label: tier\n    value: {q('bound only on the a0 line' if fw else 'Newtonian-bound')}",
         "  - label: Pan-STARRS DR2\n    value: \"detected at the position predicted by the Gaia DR4 motion\"",
         "reproduce:", f"  command: {q('see Zenodo ' + DOI + ' (WBC14 archive: scripts, tables, decoy control)')}",
         f"  data_inputs: {q('Gaia DR4 all_source_astrometry cones around 191,477 nss_resolved_pair binaries (ESA Gaia TAP); full method, checks and tables in Zenodo ' + DOI)}",
         "credit:", '  observed_by: "ESA Gaia; Pan-STARRS1"', '  measured_by: "Gaia DR4 astrometry"', '  found_by: "Carl Zimmerman"',
         "data:", '  survey: "Gaia"', '  release: "DR4"', '  usage_rules: "Public ESA Gaia archive data; Pan-STARRS DR2 public"',
         "known_check:", '  date: "2026-12-18"',
         '  sources: ["WDS (by host, separation and PA)", "SUPERWIDE", "El-Badry & Rix 2018", "El-Badry et al. 2021", "Tian et al. 2020", "NESSI", "Moschella et al. 2022", "Gonzalez-Payo et al. 2023", "Gaia DR4 NSS tables", "SIMBAD", "Zenodo", "OpenAlex", "Skydex"]',
         f"  result: {q('No catalogue lists C as a companion of this binary; no publication found under its Gaia DR4 or DR3 id.')}",
         f"reported_to: {q('Zenodo ' + DOI + ' (2026-12-18); not yet to WDS')}", "---", ""]
    body = f"""## Plain-language summary
A star {r.sep_AU:,.0f} AU from the Gaia DR4 double star {int(r.sid_A)} moves through space with it, so the pair is really a triple. No catalogue of double or multiple stars lists it.{why}

## Introduction
Wide binaries and triples are used to test gravity at low accelerations, and unseen third stars bias those tests. We searched around 191,477 Gaia DR4 resolved binaries for co-moving third stars that no catalogue lists.

## Methods
We selected Gaia DR4 all-source stars within 30,000 AU of each binary with matching parallax (within 3 sigma) and proper motion (within 5 sigma or the orbital-motion allowance), clean astrometry, and sky-plane relative velocity below the escape speed. The same search with the host motion shifted by 10 or 20 km/s (8 decoys) gives a mean of 0.125 chance co-movers in the 344 target fields against 378 real ones. Each candidate was checked against WDS by host, separation and position angle, SIMBAD, Pan-STARRS DR2, and Zenodo/OpenAlex/Skydex by Gaia id{', and its and its host\'s parallaxes were re-checked against Gaia DR4 (precision cuts and 3-sigma agreement with a 0.05 mas allowance)' if V11 else ''}; {NNEW} of 354 pass.

## Results
C has G = {r.G:.2f} and parallax {r.plx:.3f} mas ({d:.0f} pc). It lies {r.th_min:.2f} arcsec ({r.sep_AU:,.0f} AU projected) from the nearer host component, with v_rel = {r.v_rel:.3f} km/s against a Newtonian escape speed of {r.v_esc:.3f} km/s ({'bound only under the a0-line escape speed, ' + f'{r.v_esc_fw:.3f} km/s' if fw else 'bound in projection'}). Pan-STARRS DR2 detects it where the Gaia DR4 motion predicts.

## Discussion
Boundness is projected and two-dimensional; a radial velocity of C and the host agreeing within about 1 km/s would confirm the triple in 3D. The name {r['name']} is informal (proposed by the discoverer, not an IAU or WDS designation). Full method, checks and the table of all {NNEW} companions: Zenodo {DOI} and the batch page skydex.org/{BATCH_ID}.
"""
    return fid, "\n".join(y) + body


def batch_page(N, repo):
    """One batch finding for all 304: data-plot of v_rel/v_esc vs separation, catalog CSV, overview figure."""
    fid = BATCH_ID
    lead = N[N["name"] == "Bandit"].iloc[0]
    code = repo / "findings" / "code" / fid
    code.mkdir(parents=True, exist_ok=True)
    cat = N[["name", "third_sid", "dr3_source_id", "tier", "sid_A", "sid_B", "ra", "dec", "G", "plx", "pmra", "pmdec", "th_min",
             "sep_AU", "v_rel", "v_esc", "v_esc_fw", "v_ratio", "simbad_id"]].sort_values("ra").copy()
    cat["tier"] = cat.tier.map({"clean_pending_simbad": "newtonian_bound", "framework_only": "a0_line_only"})
    cat.to_csv(code / "catalog.csv", index=False, float_format="%.6g")
    from PIL import Image
    a = repo / "findings" / "assets" / fid
    a.mkdir(parents=True, exist_ok=True)
    im = Image.open("WBC14_overview_v1_1.png" if V11 else "WBC14_overview.png").convert("RGB")
    im.thumbnail((1400, 1400))
    for qq in (85, 75, 65):
        im.save(a / "overview.jpg", "JPEG", quality=qq, optimize=True)
        if (a / "overview.jpg").stat().st_size <= 150_000:
            break

    def pts(d):
        return "\n".join(f"      - [{x:.0f}, {y:.4f}]" for x, y in zip(d.sep_AU, d.v_ratio))
    nb = N[(N.tier != "framework_only") & ~N["name"].isin(list(WHY))]
    fw = N[(N.tier == "framework_only") & ~N["name"].isin(list(WHY))]
    nm = N[N["name"].isin(list(WHY))]
    ann = "\n".join(f"    - x: {r.sep_AU:.0f}\n      y: {r.v_ratio:.4f}\n      text: {q(r['name'])}\n      align: left\n      color: '#111827'" for _, r in nm.iterrows())
    BATCH_CORR = (f"\n## Corrections\n- {TODAY}: superseded counts withdrawn. Version 1.0 (Zenodo 10.5281/zenodo.25392991) listed 304 companions; its 3-sigma parallax test let distant background stars through where a host pair's parallax was poor. Version 1.1 (Zenodo 10.5281/zenodo.25397900) re-checks every parallax and withdraws 42 stars, listed with reasons in the note and in WBC14_parallax.csv; 262 remain (237 Newtonian-bound, 25 a0-line only). The page id keeps its original number. The version 1.0 Crispy Chicken (HD 156924, skydex.org/crispy-chicken-gaia-dr4-1360196939846587136) is withdrawn; the nickname moved to Gaia DR4 3966667043935767168.\n") if V11 else ""
    y = f"""---
id: {fid}
name: {q(f'{len(N)} Uncatalogued Gaia DR4 Wide-Binary Companions')}
batch_count: {len(N)}
short_description: "{len(N)} uncatalogued stars moving with Gaia DR4 binaries, turning them into triples"
claim: {q(f'Gaia DR4 astrometry reveals {len(N)} co-moving third stars of Gaia DR4 resolved binaries that none of the checked double-star catalogues or publication searches lists; a proper-motion decoy test in the same fields gives a mean of 0.125 chance co-movers against 378 real ones.')}
claim_type: new discovery
kind: wide binary companions (batch)
uat: [Wide binary stars, Trinary stars, Multiple stars, Astrometry]
moving: false
discoverer: {q(AUTHOR)}
discovered_date: "2026-12-18"
viewer: data-plot
identifiers:
  - "Informal names: Bandit (HD 108973), Smokey, Crispy Chicken (HD 156924), Fried Okra (own Skydex pages); the rest Zimmerman 2-301"
summary_rows:
  - label: new companions
    value: "{len(N)} ({NNB} Newtonian-bound, {NFW} bound only on the a0 line)"
  - label: candidates checked
    value: "354 (18 in WDS, 1 on Skydex, 3 not recovered, 28 failed Pan-STARRS)"
  - label: decoy control (8 shifted motions, 344 fields)
    value: "378 real vs 0.125 per decoy"
  - label: magnitude range
    value: "G 6.5 - 20.9 (median 16.2)"
  - label: projected separation
    value: "428 - 29,052 AU (median 2,417)"
viewer_data:
  export_pill: "{len(N)} new co-moving companions · decoys 0.125 vs 378 real"
  plot:
    mode: scatter
    x_label: Projected separation (AU)
    y_label: v_rel / v_esc (Newtonian)
    x_log: true
    y_ref: 1.0
    legend_pos: top-left
    annotations:
{ann}
    series:
    - label: Newtonian-bound ({len(nb) + int((nm.tier != 'framework_only').sum())})
      color: '#2563eb'
      style: points
      points:
{pts(nb)}
    - label: bound only on the a0 line ({len(fw)})
      color: '#ea580c'
      style: points
      points:
{pts(fw)}
    - label: named (Bandit, Smokey, Crispy Chicken, Fried Okra)
      color: '#111827'
      style: points
      points:
{pts(nm)}
reproduce:
  command: {q('see Zenodo ' + DOI + ' (WBC14 archive: scripts, tables, decoy control, a figure per companion)')}
  files:
    - path: findings/code/{fid}/catalog.csv
      label: All {len(N)} new companions with names, Gaia DR4/DR3 ids, host ids, positions, astrometry, separations and velocities
    - path: findings/assets/{fid}/overview.jpg
      label: v_rel/v_esc vs separation for all 354 candidates (new vs removed) and sky positions of the {len(N)}
  data_inputs: {q('Gaia DR4 all_source_astrometry cones around 191,477 nss_resolved_pair binaries (ESA Gaia TAP); full method, checks and tables in Zenodo ' + DOI)}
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
  sources: ["WDS (by host, separation and PA)", "SUPERWIDE", "El-Badry & Rix 2018", "El-Badry et al. 2021", "Tian et al. 2020", "NESSI", "Moschella et al. 2022", "Gonzalez-Payo et al. 2023", "Gaia DR4 NSS tables", "SIMBAD", "Zenodo", "OpenAlex", "Skydex"]
  result: "354 candidates in; 18 listed in WDS as a component of the host, 1 in a Skydex table; no publication found for the {len(N)} under their Gaia DR4 or DR3 ids."
reported_to: {q('Zenodo ' + DOI + ' (2026-12-18); not yet to WDS')}
---
## Plain-language summary
Many stars that look like pairs are really triples: a third star far out moves through space with the pair. We found {len(N)} such third stars around Gaia DR4 double stars that no catalogue of double or multiple stars lists, from a naked-eye-bright HD star (Bandit) to faint red dwarfs.

## Introduction
Wide binaries and triples are used to test gravity at low accelerations, and unseen third stars bias those tests. We searched around 191,477 resolved binaries of Gaia DR4 (100-200 pc, 20-5,000 AU apart) for co-moving third stars.

## Methods
Gaia DR4 all-source stars within 30,000 AU of each binary with matching parallax (3 sigma), matching proper motion (5 sigma or the orbital allowance), clean astrometry and sky-plane relative velocity below escape speed; 354 were absent from SUPERWIDE, Tian+2020, El-Badry+2018/2021, NESSI, Moschella+2022, Gonzalez-Payo+2023 and the Gaia DR4 multiple-star tables. Each was then checked against WDS by host, separation and position angle, SIMBAD, Pan-STARRS DR2, and Zenodo/OpenAlex/Skydex by Gaia id, and re-screened in a fresh Gaia field with 8 decoy motions (10 and 20 km/s in +/-RA, +/-Dec){". Version 1.1 then re-checked every companion and host parallax against Gaia DR4 gaia_source (host parallax/error >= 10 and >= 4.5 mas, companion parallax/error >= 5, agreement within 3 sigma with a 0.05 mas allowance)" if V11 else ""}.

## Results
{len(N)} pass every check: {NNB} are bound in projection by Newtonian escape speed and {NFW} only under the a0-line escape speed (a0 = 9.36e-11 m/s^2). The decoys give a mean of 0.125 chance co-movers per run against 378 real ones in the same 344 fields, so these are physical co-movers. Four have nicknames and their own pages: Bandit (brightest), Smokey (widest), Crispy Chicken (most tightly bound), Fried Okra (nearest); {"the rest keep their version 1.0 names Zimmerman N (numbers of withdrawn stars are retired)" if V11 else "the rest are Zimmerman 2-301 in order of right ascension"}.

## Discussion
Boundness is projected and two-dimensional; radial velocities agreeing within about 1 km/s would confirm each triple in 3D. The {NFW} bound only on the a0 line depend on the gravity law and on the unknown line-of-sight separation and are listed as co-movers first. The decoy test shows co-motion; it does not decide which law binds them. Full note, scripts and a figure per companion: Zenodo {DOI}.
{BATCH_CORR}"""
    (repo / "findings" / f"{fid}.md").write_text(y)
    return fid


def main():
    if not AUTHOR:
        sys.exit("set SKYDEX_AUTHOR")
    figdir, repo = Path(sys.argv[1]), Path(sys.argv[2])
    only = [x for x in sys.argv[sys.argv.index("--only") + 1:] if not x.startswith("--")] if "--only" in sys.argv else None
    F = pd.read_csv("WBC14_final.csv")
    N = F[F.NEW == True].copy()  # noqa: E712
    if V11:
        V = pd.read_csv("WBC14_new_v1_1.csv", dtype={"third_sid": str})[["third_sid", "name"]]
        N["third_sid_s"] = N.third_sid.astype("int64").astype(str)
        N = N.drop(columns="name").merge(V.rename(columns={"third_sid": "third_sid_s"}), on="third_sid_s").drop(columns="third_sid_s")
        assert len(N) == 262, len(N)
    Z = np.load(Path.home() / ".hermes/cache/scratch/wbc2/stage_A_wbc13.npz")
    Hg = dict(zip(Z["source_id"].astype(np.int64).tolist(), Z["phot_g_mean_mag"].astype(float).tolist()))
    n = 0
    for _, r in N.iterrows():
        r = r.copy(); r["third_sid"] = int(N.at[_, "third_sid"]); r["sid_A"] = int(N.at[_, "sid_A"]); r["sid_B"] = int(N.at[_, "sid_B"])
        r["dr3_source_id"] = int(N.at[_, "dr3_source_id"]) if pd.notna(N.at[_, "dr3_source_id"]) else 0
        if only and r["name"] not in only:
            continue
        fid, text = page(r, Hg)
        if V11:
            text = text.rstrip("\n") + "\n" + CORR_PAGE
            if r["name"] == "Crispy Chicken":
                text = text.replace("This one passes.", "The version 1.0 Crispy Chicken (HD 156924, skydex.org/crispy-chicken-gaia-dr4-1360196939846587136) was withdrawn, and the nickname moved here: this is the most tightly bound of the 262 survivors (it was Zimmerman 149 in version 1.0).")
        (repo / "findings" / f"{fid}.md").write_text(text)
        a = repo / "findings" / "assets" / fid; a.mkdir(parents=True, exist_ok=True)
        shutil.copy(figdir / f"{fid}.jpg", a / "figure.jpg")
        n += 1
    if "--batch" in sys.argv:
        print("batch:", batch_page(N, repo))
    print(f"wrote {n} findings")


if __name__ == "__main__":
    main()
