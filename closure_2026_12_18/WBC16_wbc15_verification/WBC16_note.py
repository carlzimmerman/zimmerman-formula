#!/usr/bin/env python3
"""Write note/NOTE.typ, note/table_new.csv and note/WBC16_zenodo.json from the WBC16 outputs (every number from the data).
Run after WBC16_final.py and WBC16_figures.py.  Usage: python3 WBC16_note.py"""
import json
import pandas as pd

F = pd.read_csv("WBC16_final.csv")
N = F[F.NEW].copy()
C = pd.read_csv("WBC16_field_control_summary.csv").set_index("tier")
S = pd.read_csv("WBC16_simbad.csv")
n, nN, nF = len(N), int((N.tier != "framework_only").sum()), int((N.tier == "framework_only").sum())
fails = F.fail.fillna("").value_counts()
cnt = lambda k: int(fails.get(k, 0))  # noqa: E731
ps1_bad = int(sum(v for k, v in fails.items() if str(k).startswith("PS1")))
sim = S.set_index("third_sid").status.reindex(N.third_sid)
no_entry, entry = int((sim == "NO_ENTRY").sum()), int((sim == "ENTRY_NOT_DOUBLE").sum())
real = int(C.loc["N_bound_R", "real"] + C.loc["FW_only_R", "real"])
dmean = float(C.loc["N_bound_R", "decoy_mean"] + C.loc["FW_only_R", "decoy_mean"])
fields = int(C.loc["N_bound_R", "fields"])
rng = lambda c, f: f"{f.format(N[c].min())}–{f.format(N[c].max())}"  # noqa: E731
d_lo, d_hi = 1000 / N.plx.max(), 1000 / N.plx.min()
N["d_pc"] = 1000 / N.plx
bright = N.sort_values("G").head(4)

t = N.sort_values("ra")
pd.DataFrame(dict(c=t.third_sid.astype(str), h=t.sid_A.astype(str), ra=t.ra.map("{:.5f}".format), dec=t.dec.map("{:.5f}".format),
                  G=t.G.map("{:.2f}".format), plx=t.plx.map("{:.3f}".format), th=t.th_min.map("{:.2f}".format),
                  s=t.sep_AU.round().astype(int), v=t.v_ratio.map("{:.2f}".format),
                  tier=t.tier.map({"clean_pending_simbad": "N", "framework_only": "a0"}))).to_csv("note/table_new.csv", index=False, header=False)

title = f"{n} uncatalogued co-moving companions of Gaia DR4 stars with astrometric acceleration solutions: candidate hierarchical triples"
abstract = (f"We searched Gaia DR4 for co-moving companions of the 60,261 stars at parallax 5–10 mas whose DR4 astrometry needs an "
            f"acceleration (or jerk) solution, the signature of an unseen close companion. The WBC15 sweep listed 118 bound "
            f"third stars absent from the published wide-binary catalogues it checked. We tested each one against its parallax, "
            f"the Washington Double Star Catalog by host, separation and position angle, SIMBAD, a search for its Gaia ids in "
            f"Zenodo, OpenAlex and Skydex, Pan-STARRS DR2, and a proper-motion decoy test in its own Gaia field. *{n} companions "
            f"pass every check*: {nN} are bound in projection by Newtonian escape speed and {nF} only under the a#sub[0]-line "
            f"escape speed. Because each host already has an unseen close companion, each system is a candidate hierarchical "
            f"triple. Eight decoy motions in the same {fields} fields give a mean of {dmean:.3g} chance co-movers against {real} real ones.")
rows = [("Parallax: host ϖ/σ ≥ 10 and ≥ 4.5 mas (NSS solution), companion ϖ/σ ≥ 5 (gaia_source), agreement < 3σ with 0.05 mas allowance", cnt("parallax")),
        ("WDS: an entry within 60″ of the host whose last separation and position angle match C (|Δsep| ≤ max(1″, 15 %), |ΔPA| ≤ 15°)", cnt("WDS")),
        ("SIMBAD (CfA mirror), 3″ around C: double-star designation (`**`, WDS, CCDM)", cnt("SIMBAD double")),
        ("Gaia DR4 and DR3 id searched as exact strings in Zenodo, OpenAlex and Skydex", cnt("already published")),
        ("Own-field decoy screen: C recovered as bound in a fresh Gaia DR4 cone of its host", cnt("not recovered") + cnt("busy field")),
        ("Pan-STARRS DR2 within 3″: position consistent with the Gaia DR4 motion", ps1_bad)]
table_rows = ",\n  ".join(f"[{a}], [{b}]" for a, b in rows)
br = "; ".join(f"Gaia DR4 {int(r.third_sid)} (G {r.G:.2f}, {r.sep_AU:,.0f} AU, {r.d_pc:.0f} pc)" for r in bright.itertuples())

typ = f'''#set document(title: "{title}", author: "Carl Zimmerman")
#set page(paper: "a4", margin: (x: 2cm, y: 2cm), numbering: "1")
#set text(font: "New Computer Modern", size: 10pt)
#set par(justify: true)
#set heading(numbering: "1.")

#align(center)[
  #text(size: 14pt, weight: "bold")[{title}]
  #v(4pt)
  Carl Zimmerman (Briar Creek Tech, independent researcher) \\
  18 December 2026 · version 1.0
]

#v(6pt)
#block(inset: 8pt, stroke: 0.5pt + gray, radius: 3pt)[*Abstract.* {abstract}]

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
  {table_rows},
  [*pass every check*], [*{n}*],
)

*Decoy control.* The identical screen in all {fields} host fields with the host proper motion shifted by 10 or 20 km/s in
±RA and ±Dec (8 decoys) gives a mean of {dmean:.3g} chance co-movers per decoy against {real} real bound rows. Every target
was recovered in its own fresh field. The test establishes co-motion; it does not decide which gravity law binds the pairs.

*SIMBAD.* {no_entry} of the {n} have no SIMBAD object within 3″; {entry} have one with no double-star designation.

*Brightest new companions.* {br}.

#figure(image("WBC16_overview.png", width: 100%),
  caption: [Left: v#sub[rel]/v#sub[esc] (Newtonian) against projected separation for all 118 candidates; blue: new and
  Newtonian-bound; orange: new and bound only on the a#sub[0] line; grey: removed by a check. Right: sky positions of the {n}.])

= Limits

Boundness is projected and two-dimensional; no radial velocities were used. The unseen inner companion adds mass, so the
true escape speeds are higher than used here. The {nF} companions bound only on the a#sub[0] line depend on the gravity law
and the unknown line-of-sight separation and are listed as co-moving companions first. "Not found" means not found in the
sources listed, on 18 December 2026. No names are proposed here.

= Data and reproducibility

The archive holds all 118 candidates with every check (`WBC16_final.csv`), the {n} new companions (`WBC16_new.csv`), the
parallax, WDS, SIMBAD, Pan-STARRS, literature and decoy tables, the frozen criteria, the scripts and a two-panel figure for each
of the {n}. Data: ESA Gaia DR4 (ESA Gaia archive TAP), Washington Double Star Catalog and Pan-STARRS DR2 (VizieR, CfA mirror),
SIMBAD (CfA mirror), Zenodo and OpenAlex APIs. Analysis by the author with AI coding assistants (Anthropic Claude, DeepSeek).

#pagebreak()
= Appendix: the {n} new companions

N: Newtonian-bound; a0: bound only on the a#sub[0] line. Positions ICRS at J2017.5 (Gaia DR4); θ and s from the host.

#set text(size: 6.6pt)
#table(columns: 10, stroke: 0.3pt + gray, inset: 2pt, align: right,
  [*Gaia DR4 (C)*], [*host*], [*RA (°)*], [*Dec (°)*], [*G*], [*ϖ (mas)*], [*θ (″)*], [*s (AU)*], [*v/v#sub[esc]*], [*tier*],
  ..csv("table_new.csv").flatten())
'''
open("note/NOTE.typ", "w").write(typ)
desc = (f"<p>{abstract.replace('*', '').replace('#sub[0]', '0')}</p>"
        f"<p>Checks (118 in): " + "; ".join(f"{a.split(':')[0]} ({b} removed)" for a, b in rows) + f". {n} pass.</p>"
        f"<p>Boundness is projected and two-dimensional; no radial velocities were used. The hosts' unseen companions add mass, so the "
        f"escape speeds used are lower limits. No names are proposed.</p>"
        f"<p>Files: the note (PDF, with the table of all {n}); WBC16_new.csv; WBC16_final.csv (all 118 with every check); and an archive "
        f"with the scripts, frozen criteria, every check table and a two-panel figure per companion. Data: ESA Gaia DR4, Washington Double "
        f"Star Catalog, Pan-STARRS DR2, SIMBAD. Analysis by the author with AI coding assistants (Anthropic Claude, DeepSeek).</p>")
meta = {"metadata": {"title": title, "upload_type": "publication", "publication_type": "other",
                     "creators": [{"name": "Zimmerman, Carl", "affiliation": "Briar Creek Tech (independent researcher)"}],
                     "description": desc,
                     "keywords": ["wide binaries", "Gaia DR4", "hierarchical triples", "co-moving stars", "astrometric acceleration",
                                  "stellar multiplicity", "discovery"],
                     "license": "cc-by-4.0", "access_right": "open", "language": "eng", "version": "1.0",
                     "related_identifiers": [{"identifier": "10.5281/zenodo.25397900", "relation": "references", "resource_type": "publication-other"}]}}
json.dump(meta, open("note/WBC16_zenodo.json", "w"), indent=1, ensure_ascii=False)
print(f"note written: {n} new ({nN} N, {nF} a0); decoys {dmean:.3g} vs {real}; SIMBAD none {no_entry}, entry {entry}")
