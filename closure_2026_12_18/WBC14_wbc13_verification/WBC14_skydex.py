#!/usr/bin/env python3
"""Write one Skydex finding per WBC14 NEW companion (findings/<id>.md + findings/assets/<id>/figure.jpg).

Usage: SKYDEX_AUTHOR='Name (@handle)' python3 WBC14_skydex.py FIGURE_DIR SKYDEX_REPO_DIR [--only NAME ...]
Run in the lane folder.  Reads WBC14_final.csv and WBC14_masses.csv; Zenodo DOI below.
"""
import os
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd

DOI = "10.5281/zenodo.25392991"
AUTHOR = os.environ.get("SKYDEX_AUTHOR", "")  # discoverer line, e.g. "Name (@github-handle)"
WHY = {"Bandit": "the brightest of the 304 new companions", "Smokey": "the widest Newtonian-bound new companion",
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
         f"  figure_caption: {q('Left: the system on the sky with Gaia DR4 proper motions (parallel arrows = co-motion). Right: sky-plane relative velocity vs projected separation with Newtonian (black) and a0-line (blue dashed) escape-speed curves for this system; grey dots are the other 303 new companions.')}",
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
We selected Gaia DR4 all-source stars within 30,000 AU of each binary with matching parallax (within 3 sigma) and proper motion (within 5 sigma or the orbital-motion allowance), clean astrometry, and sky-plane relative velocity below the escape speed. The same search with the host motion shifted by 10 or 20 km/s (8 decoys) gives a mean of 0.125 chance co-movers in the 344 target fields against 378 real ones. Each candidate was checked against WDS by host, separation and position angle, SIMBAD, Pan-STARRS DR2, and Zenodo/OpenAlex/Skydex by Gaia id; 304 of 354 pass.

## Results
C has G = {r.G:.2f} and parallax {r.plx:.3f} mas ({d:.0f} pc). It lies {r.th_min:.2f} arcsec ({r.sep_AU:,.0f} AU projected) from the nearer host component, with v_rel = {r.v_rel:.3f} km/s against a Newtonian escape speed of {r.v_esc:.3f} km/s ({'bound only under the a0-line escape speed, ' + f'{r.v_esc_fw:.3f} km/s' if fw else 'bound in projection'}). Pan-STARRS DR2 detects it where the Gaia DR4 motion predicts.

## Discussion
Boundness is projected and two-dimensional; a radial velocity of C and the host agreeing within about 1 km/s would confirm the triple in 3D. The name {r['name']} is informal (proposed by the discoverer, not an IAU or WDS designation). Full method, checks and the table of all 304 companions: Zenodo {DOI}.
"""
    return fid, "\n".join(y) + body


def main():
    if not AUTHOR:
        sys.exit("set SKYDEX_AUTHOR")
    figdir, repo = Path(sys.argv[1]), Path(sys.argv[2])
    only = sys.argv[sys.argv.index("--only") + 1:] if "--only" in sys.argv else None
    F = pd.read_csv("WBC14_final.csv")
    N = F[F.NEW == True].copy()  # noqa: E712
    Z = np.load(Path.home() / ".hermes/cache/scratch/wbc2/stage_A_wbc13.npz")
    Hg = dict(zip(Z["source_id"].astype(np.int64).tolist(), Z["phot_g_mean_mag"].astype(float).tolist()))
    n = 0
    for _, r in N.iterrows():
        r = r.copy(); r["third_sid"] = int(N.at[_, "third_sid"]); r["sid_A"] = int(N.at[_, "sid_A"]); r["sid_B"] = int(N.at[_, "sid_B"])
        r["dr3_source_id"] = int(N.at[_, "dr3_source_id"]) if pd.notna(N.at[_, "dr3_source_id"]) else 0
        if only and r["name"] not in only:
            continue
        fid, text = page(r, Hg)
        (repo / "findings" / f"{fid}.md").write_text(text)
        a = repo / "findings" / "assets" / fid; a.mkdir(parents=True, exist_ok=True)
        shutil.copy(figdir / f"{fid}.jpg", a / "figure.jpg")
        n += 1
    print(f"wrote {n} findings")


if __name__ == "__main__":
    main()
