#!/usr/bin/env python3
"""WBC18: one verdict per star from the evidence tables in this folder (order and labels of FROZEN_CRITERIA.md). No network.

Writes WBC18_verdicts.csv (185 rows), WBC18_clean_list.csv (stars that pass) and prints every count quoted in README.md.
Usage: python3 -I wbc18_final.py
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from wbc18_catalogues import EXTRA, FIVE  # noqa: E402
from wbc18_common import HERE, WIN1, is_id, num, read_csv, write_csv  # noqa: E402

OWN = ("gaia-dr4-uncatalogued-wide-companions",)  # Skydex entry of this programme
ORDER = ["PARALLAX", "IN_PUBLISHED_LIST", "CATALOGUED", "CATALOGUED_WDS", "SIMBAD_DOUBLE", "ALREADY_PUBLIC", "CATALOGUED_EXTRA",
         "NOT_RECOVERED", "BUSY_FIELD", "PANSTARRS"]


def table(name):
    return {r["third_sid"]: r for r in read_csv(HERE / f"WBC18_{name}.csv")}


def main():
    V = {r["source_id"]: r for r in read_csv(HERE / "WBC18_gaia_dr4.csv")}
    PX, PL, WD, SI, SN, LI, DE, PS, RV, GR = (table(k) for k in ("parallax", "published_lists", "wds", "simbad", "simbad_by_name", "literature", "decoy", "ps1", "rv", "groups"))
    YG = table("young_groups") if (HERE / "WBC18_young_groups.csv").exists() else {}  # addendum E, a warning only
    H, ADD, ADC, ADF = {}, {}, {}, {}
    for f, d in (("WBC18_catalogue_hits.csv", H), ("WBC18_catalogue_hits_addendum_A.csv", ADD), ("WBC18_catalogue_hits_addendum_C.csv", ADC), ("WBC18_catalogue_hits_addendum_F.csv", ADF)):
        for r in read_csv(HERE / f):
            if r["counts"] == "yes":
                d.setdefault(r["third_sid"], []).append(r)
    out = []
    for c in read_csv(WIN1 / "win1_candidates_185.csv"):
        s, why, pend = c["third_sid"], {}, []
        h = H.get(s, [])
        five, extra = [r for r in h if r["table"] in FIVE], [r for r in h if r["table"] in EXTRA]
        lab = lambda R: "; ".join(sorted({r["catalogue"] + (" (tables 7+8)" if r["table"] == "superwide78" else "") for r in R}))  # noqa: E731
        if PX[s]["PASS"] != "yes":
            why["PARALLAX"] = PX[s]["fail"]
        if PL[s]["in_published_list"] == "yes":
            why["IN_PUBLISHED_LIST"] = PL[s]["where"]
        if five:
            why["CATALOGUED"] = lab(five)
        if WD[s]["CATALOGUED_WDS"] == "yes":
            why["CATALOGUED_WDS"] = WD[s]["match_host"] or WD[s]["match_reversed"] or WD[s]["match_position"]
        if SI[s]["status"] == "CATALOGUED_SIMBAD":
            why["SIMBAD_DOUBLE"] = SI[s]["double_ids"]
        elif SN[s]["by_name"] == "DOUBLE_BY_NAME":  # addendum B
            why["SIMBAD_DOUBLE"] = "by name: " + SN[s]["double_ids"]
        if LI[s]["already_public"] == "yes":
            f = [x for x in LI[s]["skydex_files"].split("; ") if x]
            own = [x for x in f if any(o in x for o in OWN)]
            why["ALREADY_PUBLIC"] = "; ".join(filter(None, [LI[s]["zenodo_works"], LI[s]["openalex_works"], "Skydex, this programme's own entry" if own else "",
                                                            "Skydex: " + ", ".join(x for x in f if x not in own) if len(own) < len(f) else ""]))
        more, eight, z20 = ADD.get(s, []), ADC.get(s, []), ADF.get(s, [])
        if extra or more or eight or z20:
            why["CATALOGUED_EXTRA"] = "; ".join(filter(None, [lab(extra), "addendum A: " + lab(more) if more else "", "addendum C: " + lab(eight) if eight else "", "addendum F: " + lab(z20) if z20 else ""]))
        if DE[s]["field"] == "missing":
            pend.append("FIELD")
        elif DE[s]["recovered"] != "yes":
            why["NOT_RECOVERED"] = "not in the screened field"
        elif DE[s]["BUSY_FIELD"] == "yes":
            why["BUSY_FIELD"] = f"{DE[s]['own_field_decoys_same_group']} chance star(s) under shifted motions"
        if PS[s]["status"] in ("INCONSISTENT", "NO_DETECTION"):
            why["PANSTARRS"] = f"{PS[s]['status']}, {PS[s]['resid_pm_mas']} mas off" if PS[s]["resid_pm_mas"] else PS[s]["status"]
        if PS[s]["status"] == "PS1_PENDING":
            pend.append("PANSTARRS")
        if LI[s]["pending"] == "yes":
            pend.append("LITERATURE")
        first = next((k for k in ORDER if k in why), "")
        verdict = first or ("PENDING_" + pend[0] if pend else "PASS_SIMBAD_PENDING" if SI[s]["status"] == "SIMBAD_PENDING" else "NEW")
        rest = {k for k in why if k != "CATALOGUED_EXTRA"}
        only78 = bool(five) and all(r["table"] == "superwide78" for r in five)
        g, v = GR[s], V[s]
        weak = bool(extra) and not more and not eight and not z20 and all(r["table"].startswith("kervella") and not (r["partners"].startswith("host") and "bound 1" in r["note"]) for r in extra)
        out.append(dict(
            third_sid=s, verdict=verdict, group=g["group"], reasons=" | ".join(f"{k}: {why[k]}" for k in ORDER if k in why),
            flag="; ".join(filter(None, ["velocity disagrees with the host (NOT_BOUND_3D)" if RV[s]["rv_class"] == "NOT_BOUND_3D" else "",
                                         "not bound to the centre of mass of the host pair (S1)" if g["S1_group"] == "not_bound" else "",
                                         f"may be another member of the same star group (addendum E, share at risk {YG[s]['share_at_risk']})" if "AT_RISK" in YG.get(s, {}).get("word", "") else "",
                                         "only listed as an unrelated neighbour in Kervella+2022" if weak and set(why) == {"CATALOGUED_EXTRA"} else ""])),
            sid_A=c["sid_A"], sid_B=c["sid_B"], lane=c["lane"], ra=v["ra"], dec=v["dec"], G=f"{num(v['phot_g_mean_mag']):.3f}", parallax=f"{num(v['parallax']):.4f}",
            parallax_error=f"{num(v['parallax_error']):.4f}", pmra=f"{num(v['pmra']):.4f}", pmdec=f"{num(v['pmdec']):.4f}", sep_AU=g["sep_AU"], sep_AB_AU=g["sep_AB_AU"],
            v_rel=g["v_rel"], v_rel_err=g["v_rel_err"], v_esc=g["v_esc"], v_esc_fw=g["v_esc_fw"], group_alt_a0=g["group_alt"], S1_group=g["S1_group"], S1_v_rel=g["S1_v_rel"], S1_v_esc=g["S1_v_esc"],
            S2_group_minus2s=g["S2_group_minus2s"], S2_group_plus2s=g["S2_group_plus2s"], S3_group=g["S3_group"], rv_class=RV[s]["rv_class"], simbad=SI[s]["status"], simbad_id=SI[s].get("main_id", ""), simbad_by_name=SN[s]["by_name"], other_names=SN[s]["names"],
            panstarrs=PS[s]["status"], field=DE[s]["field"], passes_without_addendum_A="yes" if not pend and (not why or set(why) == {"CATALOGUED_EXTRA"} and not extra and not eight and not z20) else "no", passes_without_extra_catalogues="yes" if not rest and not pend else "no",
            passes_without_superwide78_and_extra="yes" if not (rest - ({"CATALOGUED"} if only78 else set())) and not pend else "no"))
    bad = [r["third_sid"] for r in out if not all(is_id(r[k]) for k in ("third_sid", "sid_A", "sid_B"))]
    if bad or len(out) != 185 or len({r["third_sid"] for r in out}) != 185:
        sys.exit("ids damaged or rows missing")
    write_csv(HERE / "WBC18_verdicts.csv", out)
    ok = [r for r in out if r["verdict"] in ("NEW", "PASS_SIMBAD_PENDING")]
    drop = ("reasons", "passes_without_addendum_A", "passes_without_extra_catalogues", "passes_without_superwide78_and_extra")
    write_csv(HERE / "WBC18_clean_list.csv", sorted(ok, key=lambda r: (r["group"] != "newtonian", num(r["ra"]))), [k for k in out[0] if k not in drop])
    n = lambda R, k: {v: sum(r[k] == v for r in R) for v in sorted({r[k] for r in R})}  # noqa: E731
    print("verdicts:", n(out, "verdict"))
    print("every reason (a star can have several):", {k: sum(k + ":" in r["reasons"] for r in out) for k in ORDER if any(k + ":" in r["reasons"] for r in out)})
    p = [r for r in out if not r["reasons"].startswith("PARALLAX")]
    print(len(p), "pass the parallax rule; of these pass:", len(ok), n(ok, "group"), "| with a flag:", sum(bool(r["flag"]) for r in ok))
    print("  SIMBAD by name:", n(ok, "simbad_by_name"))
    print("  pass and velocity not in conflict:", sum("NOT_BOUND_3D" not in r["flag"] for r in ok), "| velocity classes", n(ok, "rv_class"))
    print("  centre-of-mass test (S1) by group:", {(r["group"], r["S1_group"]): sum((x["group"], x["S1_group"]) == (r["group"], r["S1_group"]) for x in ok) for r in ok})
    print("  measurement error (S2):", {k: n(ok, k) for k in ("S2_group_minus2s", "S2_group_plus2s")}, "| S3", n(ok, "S3_group"), "| alternative a0", n(ok, "group_alt_a0"))
    for k in ("passes_without_addendum_A", "passes_without_extra_catalogues", "passes_without_superwide78_and_extra"):
        q = [r for r in out if r[k] == "yes"]
        print(k, len(q), n(q, "group"))
    print("flags:", [(r["third_sid"], r["verdict"], r["flag"]) for r in out if r["flag"]])
    return 0


if __name__ == "__main__":
    sys.exit(main())
