#!/usr/bin/env python3
"""Read-only consistency check of the December 2026 Gaia wide-binary record.

Python 3.9+, standard library only. Run from any directory. The public tables
allow distance and significance checks. Local G3 FITS files add a direct
check of selected stars and projected motions. No downloads, authentication
of the archive, reconstruction of selection cuts or refitting of the model.
"""

import argparse
import csv
import hashlib
import json
import math
import statistics
import struct
import sys
from pathlib import Path


DAY = "dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/"
FREEZE = "closure_2026_12_02/DR4FRZ_freeze_proof/freeze_proof.json"
BIAS = "closure_2026_12_22/PZA1_star_by_star_parallax/pza1_bias.csv"
SEEDS = "astra_63_push/claude_sabotage_events/seed_fits.csv"
# SHA-256 of the exact inputs inspected. These anchor the comparison even
# when local and published Git history use different commit IDs.
INPUTS = {
    FREEZE: "5b07f9790db980cb898a387dabe527380b5195af8dd67d8054744d51b8e5ef85",
    DAY + "G3_chunk_sha256.txt": "b0821a5359725fe6f7faff15bd39aacdc61c2231ec52445f990abc020529be79",
    DAY + "wide_binaries_dr4.csv": "43badf73ec687097dc86704e1d50af59937986f01d47ffe19eec28b4a04727b3",
    DAY + "outcome_map_dr4.json": "1c0f802e5a9fe543d12fc43f0f19c8ea13b4f173cc5ae5e18d86e6a272d95564",
    BIAS: "ebd4cd5c0640eda68e0381a4d86b1628e51a9b2f760983aa59cce4ef14ea0d1e",
    SEEDS: "0ba9a30b48b9189576c2af43f8b3158287781769a6fadc3a7c48cf2493744076",
}
# Differences from the release-day inventory at the audited revision.
CHANGES = {
    "closure_2026_12_01/VET1_dr4_information_vetoes/vet1_spec_dr4.json":
        "5bf27ff6bfa66cdea2a24712ed0c96868a9399a488d7520c83c25d58c58e208f",
    "dr4_push_2026_11_05/DP3_release_day/OWNER_APPROVAL_DR4.md":
        "768b49d278af4cf82e3d08564a525c398f66efeaa2abdfe4903cbf8bc5fb3aa0",
    "dr4_push_2026_11_05/DP5_dr4_fetchers/fetch_nss_dr4.py":
        "60249369f659b071c6383af753537976b68f8a0f25842f295292097c5f5bf76a",
}


def require(condition, message):
    if not condition:
        raise ValueError(message)


def digest(path):
    h = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def check_inventory(root):
    for name, expected in INPUTS.items():
        actual = digest(root / name)
        print(f"SHA256 {actual}  {name}")
        require(actual == expected, f"Audit input changed: {name}")
    frozen = json.loads((root / FREEZE).read_text())
    hashes = {item["path"]: digest(root / item["path"]) for item in frozen["files"]}
    pins = frozen["pins"]
    for pin in pins:
        require(hashes[pin["path"]] == pin["want"], f"Pin mismatch: {pin['path']}")
    print(f"Matched {len(pins)} pins on {len({p['path'] for p in pins})} distinct paths.")
    changed = {r["path"]: hashes[r["path"]] for r in frozen["files"]
               if hashes[r["path"]] != r["sha256"]}
    print(f"Release-day inventory unchanged: {len(hashes) - len(changed)}/{len(hashes)}")
    for path, sha in changed.items():
        print(f"Changed {sha}  {path}")
    require(changed == CHANGES, "Inventory differences have changed since the audit.")


def read_csv(path):
    with path.open(newline="", encoding="utf-8") as stream:
        return list(csv.DictReader(stream))


def check_public(root):
    rows = read_csv(root / DAY / "wide_binaries_dr4.csv")
    pairs = [(int(r["source_id1"]), int(r["source_id2"])) for r in rows]
    stars = {sid for pair in pairs for sid in pair}
    biases = read_csv(root / BIAS)
    plx = {int(r["source_id"]): float(r["parallax"]) for r in biases}
    require(len(stars) == 2 * len(pairs) == len(biases) and stars == plx.keys(),
            "Duplicate or mismatched component IDs")
    median = statistics.median(float(r["tentative_parallax_bias"]) for r in biases)
    stricter = sum(float(r["R_chance"]) < 0.001 for r in rows)
    print(f"{len(rows)} pairs, {len(stars)} distinct stars, {stricter} pairs with R_chance < 0.001")
    print(f"All IDs match PZA1. Median parallax bias {median:.8f} mas.")
    delta = max(abs(500 * (1 / plx[a] + 1 / plx[b]) - float(r["d_pc"]))
                for (a, b), r in zip(pairs, rows))
    print(f"Max distance difference from PZA1 uncorrected parallaxes: {delta:.4g} pc")
    require(delta < 1e-9, "Distance mismatch")
    outcome = json.loads((root / DAY / "outcome_map_dr4.json").read_text())
    draws = read_csv(root / SEEDS)
    require([int(r["offset"]) for r in draws] == list(range(1, 201)), "Expected 200 seed offsets")
    for name, f in outcome["footings"].items():
        sigma = math.hypot(f["sigma_fit"], f["sigma_sys"]["b"])
        z = (f["gamma"] - 1) / sigma
        below = (f["anchor"] - f["gamma"]) / sigma
        print(f"{name}: gamma={f['gamma']:.4f} +/- {sigma:.6f}, {z:.3f} sigma above unity, "
              f"{below:.3f} below Arm A, recorded label {f['label']}")
        require(math.isclose(z, f["z_from_newton"]) and math.isclose(below, f["z_below_anchor"])
                and max(z, below) < outcome["k"], f"Unexpected significance for {name}")
        for case in ("raw", "parallax", "vector", "both"):
            values = [float(r[f"{case}_{name}"]) for r in draws]
            n = sum(v >= f["gamma"] - 1e-9 for v in values)
            print(f"  {case}: mean {statistics.mean(values):.6f}, seed SD {statistics.stdev(values):.6f}, "
                  f"at or above registered estimate {n}/{len(values)}")
    return rows, pairs, plx


def raw_rows(path):
    """Read only the fixed, hash-verified G3 layout. Skip unused columns."""
    record = struct.Struct(">qdddfdd34x")  # ID, RA, Dec, parallax, error, pmra, pmdec
    with path.open("rb") as stream:
        stream.seek(2880)  # Empty primary HDU
        cards = {}
        while True:
            card = stream.read(80)
            require(len(card) == 80, "Incomplete FITS header")
            if card.startswith(b"END "):
                break
            cards[card[:8].strip()] = card[10:30].strip()
        require(int(cards[b"NAXIS1"]) == record.size, "Unexpected G3 record width")
        stream.seek((-stream.tell()) % 2880, 1)
        remaining = int(cards[b"NAXIS2"])
        while remaining:
            count = min(remaining, 10000)
            yield from record.iter_unpack(stream.read(count * record.size))
            remaining -= count


def kinematics(a, b):
    # build_catalog.py lines 311–322 use the first star for separation,
    # but the mean of both distances for the transverse speed.
    h = (math.sin(math.radians(a[2] - b[2]) / 2) ** 2 +
         math.cos(math.radians(a[2])) * math.cos(math.radians(b[2])) *
         math.sin(math.radians(a[1] - b[1]) / 2) ** 2)
    arcsec = 3600 * math.degrees(2 * math.asin(math.sqrt(h)))
    distance = 500 * (1 / a[3] + 1 / b[3])
    speed = 0.00474047 * distance * math.hypot(a[5] - b[5], a[6] - b[6])
    return arcsec / a[3], distance, speed


def check_raw(root, rows, pairs, plx, required):
    manifest = (root / DAY / "G3_chunk_sha256.txt").read_text().splitlines()
    stars = {}
    missing = []
    total = 0
    for line in manifest:
        expected, name = line.split()
        path = root / name
        if not path.is_file():
            missing.append(path.name)
            continue
        sha = digest(path)
        print(f"SHA256 {sha}  {path.name}")
        require(sha == expected, f"G3 checksum mismatch: {path.name}")
        for record in raw_rows(path):
            total += 1
            sid = record[0]
            if sid in plx:
                require(sid not in stars and record[3] == plx[sid], "Duplicate ID or parallax mismatch")
                stars[sid] = record
    print(f"G3 matched {len(manifest) - len(missing)}/{len(manifest)} hashes, "
          f"{total} source rows, {len(stars)}/{len(plx)} selected stars.")
    if missing:
        print("SKIP full kinematic check. Missing " + ", ".join(missing))
        require(not required, "All G3 chunks requested.")
        return
    require(stars.keys() == plx.keys(), "Missing selected stars")
    cols = ("sep_kAU", "d_pc", "v_perp_kms")
    worst = [0.0] * len(cols)
    for (a, b), row in zip(pairs, rows):
        for i, value in enumerate(kinematics(stars[a], stars[b])):
            error = abs(value - float(row[cols[i]]))
            require(math.isfinite(error), "Nonfinite kinematic difference")
            worst[i] = max(worst[i], error)
    print(f"Max absolute differences for {len(rows)} pairs: " +
          ", ".join(f"{key}={error:.4g}" for key, error in zip(cols, worst)))
    require(max(worst) < 1e-9, "Kinematic difference above numerical tolerance")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=Path(__file__).resolve().parents[2],
                        help="repository root (defaults to the checkout containing this script)")
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--public-only", action="store_true", help="skip local G3 FITS files")
    mode.add_argument("--require-raw", action="store_true", help="fail if any G3 chunk is absent")
    args = parser.parse_args()
    check_inventory(args.root)
    public = check_public(args.root)
    if args.public_only:
        print("SKIP G3 FITS and kinematics by request.")
    else:
        check_raw(args.root, *public, required=args.require_raw)


if __name__ == "__main__":
    try:
        main()
    except OSError as exc:
        sys.exit(f"Cannot read {Path(exc.filename).name if exc.filename else 'input'}: {exc.strerror}")
    except (ValueError, KeyError, struct.error) as exc:
        sys.exit(f"Check failed: {exc}")
