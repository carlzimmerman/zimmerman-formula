#!/usr/bin/env python3
"""TWV1 deposit kit: every number the note prints, read from the lane's committed result files (results/*.json).

  python3 -I -B closure_2026_12_02/TWV1_hidden_triple_veto_variant/deposit/TWV1_sources.py   -> facts as JSON on stdout

Information only. kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 stays ADOPTED. Adopts nothing.
"""
import json, os, sys

HERE = os.path.dirname(os.path.abspath(__file__)); LANE = os.path.dirname(HERE); ROOT = os.path.abspath(os.path.join(LANE, "..", ".."))
REL = os.path.relpath(LANE, ROOT)
SOURCES = [f"{REL}/results/{f}" for f in ("fits.json", "a1_fits.json", "a2_fits.json")]
FT = (("canonical", "c"), ("alt", "a"))


def facts(root=ROOT):
    J = {os.path.basename(p): json.load(open(os.path.join(root, p))) for p in SOURCES}
    v, a1, a2 = J["fits.json"], J["a1_fits.json"], J["a2_fits.json"]
    F = {"n_pairs": v["n_pairs"]}
    for f, s in FT:
        F[f"ref.g.{s}"], F[f"ref.e.{s}"] = v["ref"][f]
        if a1["ref"][f] != v["ref"][f] or a2["ref"][f] != v["ref"][f]: raise SystemExit("reference lines differ between runs")
    def row(tag, d):
        F[f"{tag}.kept"] = d.get("n_kept", d.get("kept", d.get("n")))
        if "n_removed" in d or "removed" in d: F[f"{tag}.removed"] = d.get("n_removed", d.get("removed"))
        for f, s in FT:
            F[f"{tag}.g.{s}"], F[f"{tag}.e.{s}"] = d["fit"][f]
            if f"{f}_word" in d: F[f"{tag}.word.{s}"] = d[f"{f}_word"]
    row("V1", v["V1"]); F["V1.frac"] = v["V1"]["fraction_removed"]
    row("R1", a1["R1"]); row("R2", a1["R2"])
    for tag in ("I2", "I3", "I4", "I5"): row(tag, a2[tag])
    F["I1.removed"] = a2["I1"]["removed"]
    for tag, d in (("V3", v["V3"]), ("R4", a1["R4"]), ("I6", a2["I6"])):
        F[f"{tag}.n"] = d["keep_n"]
        for f, s in FT:
            g = [x[f][0] for x in d["draws"]]
            F[f"{tag}.min.{s}"], F[f"{tag}.max.{s}"] = min(g), max(g)
    return F


if __name__ == "__main__":
    os.chdir(ROOT); json.dump(facts(), sys.stdout, indent=1, sort_keys=True)
