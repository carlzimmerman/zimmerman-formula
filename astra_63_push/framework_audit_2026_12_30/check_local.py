"""Regrade archived EVP1 candidates and recount LTF1. Requires local caches."""

import argparse
import hashlib
import json
import math
import os
import sys
from functools import lru_cache
from pathlib import Path
from statistics import mean

from check_record import EVP, FOOTINGS, KEYS, LTF, ROOT, TRIPLE, WITNESSES
from check_record import main as check_record
from check_record import meets, read, require


DATA = ROOT / "_external_data"
MASSES = ("1e11", "3e10")
DRAWS = {"round500": 4, "o1500_300": 6, "o1000_150": 4}
ROWS = (("1e11", "o1000_150"), ("3e10", "round500"))


def check_evp():
    # The project library imports other graders. Do not invoke evp1.py's CLI,
    # which overwrites archived scorecards and searches.
    sys.path.insert(0, str(EVP))
    cwd = os.getcwd()
    try:
        os.chdir(EVP)
        import evp1_lib as lib
    finally:
        os.chdir(cwd)
    import numpy as np

    results = {}
    for foot in FOOTINGS:
        result = results[foot] = {}
        for kind, name in WITNESSES.items():
            record = read(EVP / f"evp1_{kind}_{foot}.json")[name]
            scores, raw = lib.grade(record["set"], foot, raw=True)
            values = {k: float(scores[k]) for k in KEYS}
            require(meets(values, TRIPLE), (foot, kind, values))
            require([k for k, v in values.items() if v > 1] == ["p7"], values)
            require(all(math.isfinite(x) and x >= 0 for x in values.values()), values)
            misses = lib.part1b(record["set"], foot)[0] / lib.EB
            result[kind] = {
                "full_ratios": {k: round(x, 8) for k, x in values.items()},
                "dwarfs_above_2_errors": int(raw["n1b"]),
                "largest_positive_dwarf_residual_in_errors": round(float(max(misses)), 5),
            }
        # Compare the archived coarse objective to the stated largest excess.
        # Keep row 1b separate as in EVP1's first search.
        with np.load(DATA / "evp1" / f"search_{foot}.npz", allow_pickle=False) as cache:
            v = cache["V"]
        require(v.shape == (20000, 10) and np.isfinite(v).all(), v.shape)
        local = read(EVP / f"evp1_search_{foot}.json")["all of 1 to 8 and 19"]
        random_max = v[:, :9].max(axis=1)
        i = int(random_max.argmin())
        require(random_max[i] < max(local["values"][:9]), "review the objective comparison")
        require((v[:, 6] > 1).all(), "a random set passes the light test")
        result["coarse"] = {
            "number_of_sets": len(v),
            "number_meeting_part7": int((v[:, 6] <= 1).sum()),
            "best_random_index_zero_based": i,
            "best_random_worst_ratio": round(float(random_max[i]), 6),
            "reported_local_worst_ratio": round(max(local["values"][:9]), 6),
        }
    return results


@lru_cache(None)
def run(model, mass, orbit, draw, n=80000, no_meet=False, first=False):
    folder = DATA / "ltf1"
    if first:
        require(model == "P" and no_meet, "the archived K3 comparison uses P")
        path = folder / "k3" / f"first_{mass}_{orbit}_d{draw}_l8.json"
    else:
        suffix = "_nomeet" if no_meet else ""
        path = folder / "runs8" / f"{model}_{mass}_{orbit}_{n}_d{draw}{suffix}.json"
    data = read(path)
    identity = tuple(data[k] for k in ("set", "gal", "orb", "draw", "N"))
    require(identity == (model, mass, orbit, draw, n), path.name)
    if first:
        require(data["opts"]["L"] == 8 and not data["opts"]["meets"], path.name)
    else:
        require(data["nomeet"] == no_meet, path.name)
    samples = data["out"]
    require(len(samples) == 51, path.name)
    parts = ("stars", "g", "c", "b") if first else ("stars", "G", "C", "X")
    logs = []
    for index, sample in enumerate(samples):
        require(abs(sample["t"] - index / 10) < 1e-6, path.name)
        total = math.fsum(sample[key][0] for key in parts)
        require(math.isfinite(total) and total > 0, path.name)
        if not first:
            require(math.isclose(total, sample["all"][0], rel_tol=1e-9), path.name)
        logs.append(math.log10(total))
    count, fraction = 0, 0.0
    if model == "J":
        count = samples[-1]["guard_n"]
        fraction = samples[-1]["guard_E"] / data["U0"]
        require(count >= 0 and math.isfinite(fraction) and fraction >= 0, path.name)
    return logs, count, fraction


def difference(model, mass, orbit, draw, **options):
    in_cluster = run(model, mass, orbit, draw, **options)[0]
    alone = run(model, mass, "alone", draw, **options)[0]
    return mean(x - y for x, y in zip(in_cluster[-5:], alone[-5:]))


def check_ltf():
    # K2 is a check of the recorded log, not an independent force calculation.
    log = (LTF / "second_check.out").read_text().splitlines()
    failed = [line.split()[1] for line in log if line.startswith("FAIL ")]
    passed = [line.split()[1] for line in log if line.startswith("PASS ")]
    require(failed == ["C1e"] and len(passed) == 22 and "C1b" in passed, failed)
    require({s[:2] for s in passed} == {f"C{i}" for i in range(1, 7)}, passed)

    gaps = {}
    for mass in MASSES:
        for orbit in DRAWS:
            older = [difference("P", mass, orbit, d, no_meet=True, first=True) for d in (2, 3)]
            newer = [difference("P", mass, orbit, d, no_meet=True) for d in (1, 2)]
            gaps[f"{mass}_{orbit}"] = mean(newer) - mean(older)
    require(max(map(abs, gaps.values())) <= 0.05 and abs(mean(gaps.values())) <= 0.03, gaps)
    results = {
        "K2_extra_failure": failed,
        "K3_no_meetings_P_only": {k: round(v, 7) for k, v in gaps.items()},
    }
    for model in ("P", "J"):
        k1, votes, orbits, fractions = {}, [], {}, []
        for mass in MASSES:
            curves = []
            for d in range(1, 7):
                alone = run(model, mass, "alone", d)[0]
                curves.append([v - alone[0] for v in alone])
            avg = max(abs(mean(col)) for col in zip(*curves))
            single = max(abs(v) for row in curves for v in row)
            require(avg <= 0.02 and single <= 0.04, (model, mass, avg, single))
            k1[mass] = [round(avg, 7), round(single, 7)]
            for orbit, count in DRAWS.items():
                draws = range(1, count + 1)
                scores = [difference(model, mass, orbit, d) for d in draws]
                guards = [run(model, mass, orbit, d)[1:] for d in draws]
                energy = [e for _, e in guards]
                require(-0.035 <= mean(scores) <= 0.045 and mean(energy) < 0.01, scores)
                votes.extend(scores)
                fractions.extend(energy)
                orbits[f"{mass}_{orbit}"] = {
                    "draws": count, "mean_dex": round(mean(scores), 7),
                    "max_reset_count": max(c for c, _ in guards),
                    "mean_discarded_fraction": float(f"{mean(energy):.6g}"),
                }
        rows = [difference(model, m, o, 1, n=160000) for m, o in ROWS]
        def outside(v):
            return v < -0.095 or v > 0.105

        require(len(votes) == 28 and sum(map(outside, votes)) <= 1, votes)
        require(not any(map(outside, rows)), rows)
        require(read(LTF / "final_grade.json")[model] == "CLEAN PASS", model)
        results[model] = {
            "K1_max_mean_and_single_dex": k1,
            "orbits": orbits,
            "votes": len(votes), "outside": sum(map(outside, votes)),
            "mean_dex": round(mean(votes), 7),
            "rows_160k_dex": [round(v, 7) for v in rows],
            "max_run_discarded_fraction": float(f"{max(fractions):.7g}"),
        }
    require(run.cache_info().currsize == 120, run.cache_info())
    return results


def local_inputs():
    # Explicit cache files for the search and the two independent cluster programs.
    for foot in FOOTINGS:
        yield DATA / "evp1" / f"search_{foot}.npz"
    yield from sorted((DATA / "ltf1/runs8").glob("*.json"))
    yield from sorted((DATA / "ltf1/k3").glob("first_*_l8.json"))


def digest():
    h = hashlib.sha256()
    for path in local_inputs():
        h.update(path.relative_to(ROOT).as_posix().encode() + b"\0")
        h.update(hashlib.sha256(path.read_bytes()).digest())
    return h.hexdigest()


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--save", type=Path, help="also run the record checks and save to a new JSON file")
    args = parser.parse_args()
    if args.save:
        check_record()
    before = digest()
    report = {"cache_sha256": before, "EVP1": check_evp(), "LTF1": check_ltf()}
    require(before == digest(), "local archive changed during check")
    result = json.dumps(report, indent=2, allow_nan=False)
    if args.save:
        with args.save.open("x", encoding="utf-8") as out:
            print(result, file=out)
        print("Regraded four candidates and checked 120 cluster and control files.")
    else:
        print(result)
