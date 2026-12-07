"""MWS1 shared pieces: the frozen censuses (MWS1_CRITERIA.md section 2) and a read-only exec helper with asserted substitutions."""
import json, os
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
MCM, MCM_ERR = 5.43e10, 0.57e10
MUT = os.environ.get("MWS1_MUTATE", "0")
_IN = json.load(open(os.path.join(HERE, "mws1_inputs.json")))["census"]
CENSUS = {"mcm": (MCM, MCM_ERR),
          "N1": (_IN["N1_Lian2025_total"]["M"], _IN["N1_Lian2025_total"]["err"]),
          "N2": (_IN["N2_components"]["M"], _IN["N2_components"]["err"]),
          "N3": (_IN["N3_local_anchor"]["M"], _IN["N3_local_anchor"]["err"])}
OLD_SLIST = "S_LIST = [1 - DS, 1 - DS / 2, 1.0, 1 + DS / 2, 1 + DS]"


def s_list(tag):
    mc, me = CENSUS[tag]
    return [(mc + k * me) / MCM for k in (-1.0, -0.5, 0.0, 0.5, 1.0)]


def new_slist(tag):
    mc, me = CENSUS[tag]
    return f"S_LIST = [({mc!r} + _k * {me!r}) / {MCM!r} for _k in (-1.0, -0.5, 0.0, 0.5, 1.0)]  # MWS1 census {tag}"


def sub(src, pairs, mutate_skip=()):
    """apply (old, new, count) substitutions, each asserted; under MWS1_MUTATE=1 the census ones (named in mutate_skip) are skipped."""
    for i, (a, b, n) in enumerate(pairs):
        assert src.count(a) == n, (a, src.count(a), n)
        if MUT == "1" and i in mutate_skip:
            continue
        src = src.replace(a, b)
    return src


def outdir(tag):
    d = os.path.join(HERE, f"{tag}" + ("_MUTATE1" if MUT == "1" else ""))
    os.makedirs(d, exist_ok=True)
    return d
