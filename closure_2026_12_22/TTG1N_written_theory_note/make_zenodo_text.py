#!/usr/bin/env python3
"""Writes TTG1N.zenodo.json: the title, summary, licence and links of the Zenodo record of this paper. No network. Nothing is published by this file.  python3 -B make_zenodo_text.py"""
import json, os
H = os.path.dirname(os.path.abspath(__file__))
P = [
"<b>AI-assisted research programme; not peer reviewed.</b> The programs, the text and the reviews were made by language models working under the author's direction. The limits each number is judged by were fixed before the number was worked out.",
"<b>The question.</b> Stars and gas in galaxies feel more pull than visible matter supplies. One way to read this is that gravity has an extra pull that listens to ordinary matter only. The early universe also needs a cold component that clumps, which this programme calls cold dark energy (never a particle). Can both live in one written theory, with no amount of the cold component put in by hand for any galaxy?",
"<b>What we find.</b> It can be written: one action, one metric for matter and light, and in the linear count no wave beyond gravity's two and the matter. It has a price for any action of this kind: if the cold component does not cause the extra pull, it cannot feel it, so stars and the cold component fall differently (proved, also in Lean 4). Worked out, the theory fails. The amounts of the cold component that follow from the equations are ordinary full halos, and together with the extra pull they are too much for rotation curves, the Milky Way and clusters. The extra pull also acts on the thin web of matter between galaxies: cosmic shear excludes the theory, even with half of the extra pull, and the microwave background is missed for both values of a0, on one of them not by much. In some models of massive, compact young galaxies the equations have two answers, and nothing in the theory says which one holds.",
"<b>What is not claimed.</b> This is one written theory, not every theory of its kind, and no verdict on the law of galaxies itself. The law's shape, its constant with kappa = 1/2, and the cosmic ratio 5.41 of cold to ordinary matter are inputs, fitted and not derived. The two values of a0 (canonical and alt) are given side by side and never combined.",
"<b>Files.</b> The paper (PDF, eight pages). An archive with its source, the theory's limits as fixed in advance, the programs, their outputs, the reviews and the referee's report, the Lean proofs with a deliberately false twin, and a script that checks every number of the paper against the stored pages and outputs.",
]
def ref(i, t="publication-article", r="references"): return dict(identifier=i, relation=r, resource_type=t)
meta = dict(upload_type="publication", publication_type="workingpaper", language="eng",
    title="Gravity's Extra Pull from Ordinary Matter Alone: One Written Theory, What Its Equations Give, and Where It Breaks", version="1.0",
    creators=[dict(name="Zimmerman, Carl P.", affiliation="Briar Creek Tech", orcid="0009-0008-3508-7982")], description="".join(f"<p>{p}</p>" for p in P),
    keywords=["modified gravity", "radial acceleration relation", "cold dark energy", "equivalence principle", "cosmic shear", "cosmic microwave background", "Lean 4"], license="cc-by-4.0",
    related_identifiers=[ref("arXiv:0911.5464"), ref("arXiv:1407.1207"), ref("arXiv:1409.0012"), ref("10.5281/zenodo.25688914", "publication-workingpaper")])
json.dump(dict(metadata=meta, built_from=dict(record="TTG1N paper version 1.0: a new record, not a new version of anything", status="text of the record")), open(os.path.join(H, "TTG1N.zenodo.json"), "w"), indent=1, ensure_ascii=False)
print(len(meta["description"]), "characters of summary,", len(meta["related_identifiers"]), "links")
