#!/usr/bin/env python3
"""MWS1: CFG553's sealed prediction script re-run on a different stellar census (read-only exec, three substitutions).

  python3 -B mws1_tab.py <tag>      tag in mcm, N1, N2, N3 (mws1_common.CENSUS); writes run/tab_<tag>[_MUTATE1].json / .out

The five census variants B1_s-, B1_s-/2, B1_s1, B1_s+/2, B1_s+ become s = (M_c + k sigma) / 5.43e10, k = -1, -1/2, 0, 1/2, 1,
in units of McMillan 2017's stellar component (shape unchanged: bulge, thin and thick discs scaled together; gas unchanged).
Substitutions (each asserted to occur exactly once): (1) the census line; (2) the output paths; (3) CFG532's external
compilation line (comparator curve C3 only), the placeholder KAP1 and KZD1 already use. Nothing in CFG553 or CFG532 is edited.
At tag 'mcm' (5.43e10, 0.57e10) the output must equal the sealed cfg553_predictions.json (control C0).
"""
import os, sys, io, contextlib
import mws1_common as MC

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
C553 = os.path.join(ROOT, "campaign_fresh_gravity", "CFG553_sealed_gaia_dr4_predictions")
MCM = 5.43e10
SUF = "_MUTATE1" if MC.MUT == "1" else ""


def build_source(tag, mc, me):
    src = open(os.path.join(C553, "cfg553_predict.py")).read()
    subs = [
        ("S_LIST = [1 - DS, 1 - DS / 2, 1.0, 1 + DS / 2, 1 + DS]",
         f"S_LIST = [({mc!r} + _k * {me!r}) / {MCM!r} for _k in (-1.0, -0.5, 0.0, 0.5, 1.0)]  # MWS1 census '{tag}'"),
        ('jpath = os.path.join(HERE, f"cfg553_predictions{TAG}.json")',
         f'jpath = os.path.join({HERE!r}, "tab_{tag}{SUF}.json")'),
        ('open(os.path.join(HERE, f"cfg553_predict{TAG}.out"), "w")',
         f'open(os.path.join({HERE!r}, "tab_{tag}{SUF}.out"), "w")'),
        ("src = open(SRC532).read()",
         "src = open(SRC532).read(); assert src.count(_LINE) == 1; src = src.replace(_LINE, _PH)"),
    ]
    for i, (a, b) in enumerate(subs):
        assert src.count(a) == 1, a
        if MC.MUT == "1" and i == 0:
            continue                      # MUTATE 1: the census substitution silently skipped (K6 must fail)
        src = src.replace(a, b)
    # the census pair itself is printed into the JSON settings; write the census actually used
    a = "MSTAR, MSTAR_ERR = 5.43e10, 0.57e10"
    assert src.count(a) == 1
    src = src.replace(a, f"MSTAR, MSTAR_ERR = 5.43e10, 0.57e10\nCENSUS_USED = ({mc!r}, {me!r})")
    a = "census_stars=MSTAR, census_err=MSTAR_ERR,"
    assert src.count(a) == 1
    src = src.replace(a, "census_stars=CENSUS_USED[0], census_err=CENSUS_USED[1], mcmillan_stars=MSTAR,")
    return src


if __name__ == "__main__":
    tag = sys.argv[1]; mc, me = MC.CENSUS[tag]
    src = build_source(tag, mc, me)
    NS = {"__file__": os.path.join(C553, "cfg553_predict.py"), "__name__": "__main__",
          "_LINE": "CR, CV, CE = parse_compilation(REVIEW_TEX)",
          "_PH": "CR, CV, CE = np.array([10.0, 20.0]), np.array([220.0, 200.0]), np.array([5.0, 5.0])  # MWS1 placeholder (as KZD1)"}
    os.environ.pop("CFG553_MUTATE", None)
    try:
        exec(compile(src, "cfg553_predict[MWS1]", "exec"), NS)
    except SystemExit as e:
        print(f"MWS1 tab {tag}: CFG553 script exit {e.code}")
