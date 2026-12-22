#!/usr/bin/env python3
"""MBF8 matched-core check (FROZEN_LINES.md, POST HOC): run MBF8's solver, unchanged, with MBF7's 0.3 r_M held core.

Usage: python3 run_matched_core.py <tag>   (one run; the tags are listed in RUNS)
The lane's mbf8.py is loaded from ../MBF8_circular_blind after its sha256 sums are checked; only its output folder is
pointed here (module global HERE, read by main() for out/). Specs are the lane's own graded specs with core 0.3.
Information only; adopts nothing; moves no gate word; footings never pooled.
"""
import hashlib, importlib.util, json, os, sys

HERE = os.path.dirname(os.path.abspath(__file__))
LANE = os.path.join(HERE, "..", "MBF8_circular_blind")
SHA = {
    "mbf8.py": "9e567f1c8407dbb592a14265dac8ac30382e2269c49069d78c0c7ac9ddafad76",
    "mbf8core.c": "375d14d7420216f5d9601a83e41119926edf4c16d831df0d48db5b428cdb64fe",
    "mbf8core.so": "51d1d1c0a46631daada482629e7e72ed02f427ac53dc66be1fff5a19a91e439e",
}
# tag here -> the lane's graded spec it copies (core changed to 0.3 only)
RUNS = {
    "MC03_C_WB_can_MS": "C_WB_can_MS",
    "MC03_C_WB_alt_MS": "C_WB_alt_MS",
    "MC03_P_WB_can_MS": "P_WB_can_MS",
    "MC03_P_WB_alt_MS": "P_WB_alt_MS",
}
CORE = 0.3


def check_sums():
    for f, want in SHA.items():
        got = hashlib.sha256(open(os.path.join(LANE, f), "rb").read()).hexdigest()
        if got != want:
            sys.exit(f"sha256 of {f} is {got}, not the frozen {want}")


def make_spec(tag):
    base = json.load(open(os.path.join(LANE, "out", "specs", RUNS[tag] + ".json")))
    s = dict(base)
    s["tag"] = tag
    s["core"] = CORE
    changed = sorted(k for k in set(base) | set(s) if base.get(k) != s.get(k))
    assert changed == ["core", "tag"], changed
    os.makedirs(os.path.join(HERE, "specs"), exist_ok=True)
    p = os.path.join(HERE, "specs", tag + ".json")
    json.dump(s, open(p, "w"), indent=1)
    return p


def main(tag):
    if os.environ.get("MBF8_MUTATE", "0") != "0":
        sys.exit("MBF8_MUTATE must be unset")
    check_sums()
    specfile = make_spec(tag)
    sp = importlib.util.spec_from_file_location("mbf8", os.path.join(LANE, "mbf8.py"))
    m = importlib.util.module_from_spec(sp)
    sp.loader.exec_module(m)
    m.HERE = HERE      # main() writes to os.path.join(HERE, "out"); nothing else reads HERE after import
    m.main(specfile)


if __name__ == "__main__":
    main(sys.argv[1])
