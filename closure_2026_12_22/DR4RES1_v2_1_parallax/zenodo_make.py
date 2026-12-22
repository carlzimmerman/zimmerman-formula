"""Writes zenodo.json for DR4RES1 version 2.1 from version 2.0's metadata. Usage: python3 -B zenodo_make.py"""
import json, os
H = os.path.dirname(os.path.abspath(__file__)); K = os.path.join(H, "..", "..", "closure_2026_12_02", "DR4RES1_results_deposit"); d = json.load(open(os.path.join(K, "DR4RES1.zenodo.json"))); m = d["metadata"]; t = m["description"]
def swap(a, b):
    global t
    assert t.count(a) == 1, (t.count(a), a); t = t.replace(a, b)
NEW = ("<p><b>Version 2.1 (22 December 2026) adds something version 2.0 did not say.</b> The wide-binary numbers use Gaia's parallaxes as published. Gaia DR4 also gives a correction for each star's parallax, "
       "about -0.06 mas for these stars, and the registered pipeline does not apply it. With the correction the same 7,416 pairs give gamma-hat 1.1100 +- 0.0462 (canonical) and 1.1450 +- 0.0450 (alt), statistical errors only, "
       "instead of the registered 1.1375 +- 0.0475 and 1.1575 +- 0.0487. The registered values and labels stand; with the registered systematic errors the corrected values would also read UNDECIDED on both footings. "
       "The correction was made after the data. The choice of pairs, the systematic errors, the ratio R and the post hoc section were not redone. Also new: the full comparison of the neighbour files, owed in version 2.0, has finished; "
       "both files hold the same rows and values. The archive and the two early notes stay with version 2.0 (10.5281/zenodo.24763220).</p>")
swap("the departures of release day with the owner's words", "the departures of release day"); swap("Files: the note (PDF) and an archive of the result files, lanes, decisions and kit, with the sha256 of every data product.", "Files: the note (PDF) and an archive of the two parallax lanes and the finished comparison.")
swap(" Both earlier versions of this record stay in it.", ""); swap("<b>Erratum to the previous version (early note with figures):</b>", "<b>Erratum to version 1.1 (early note with figures):</b>"); m["description"] = NEW + t; m["version"] = "2.1"
d["built_from"] = {"record": "DR4RES1 version 2.1, a NEW VERSION of deposition 24763220 (version 2.0; concept DOI 10.5281/zenodo.24760340)"}; json.dump({"metadata": m, "built_from": d["built_from"]}, open(os.path.join(H, "zenodo.json"), "w"), indent=1); print(m["version"], len(t), [k for k in m], json.dumps(m.get("related_identifiers", []))[:900])
