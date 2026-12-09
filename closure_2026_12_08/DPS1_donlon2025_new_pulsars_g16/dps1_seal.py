#!/usr/bin/env python3
"""DPS1 sealed look-up (criteria section 6). Splits Donlon et al. 2025's catalogue (v3/data.csv, the README's final
version) into an OPEN file (names, positions, distances, errors, presence flags; no measured value) and a SEALED file
outside the repository (every column that holds a measured period derivative, spin-down or acceleration, plus BSURF and
CHAR_AGE, which are built from the observed spin-down). Prints counts and the sealed file's sha256 only.

  python3 -I dps1_seal.py <catalogue csv> <open csv out> <sealed csv out>
Adopts nothing.
"""
import csv, hashlib, sys

OPEN = ["NAME", "GL", "GB", "PX", "PX_ERR", "DIST", "DIST_ERR", "PMTOT", "PMTOT_ERR", "PS", "PS_ERR", "PB", "PB_ERR",
        "PSDOT_OBS_ERR", "PSDOT_SHK_ERR", "PSDOT_B_ERR", "MODEL_PSDOT_B_ERR", "ALOS_PS_ERR",
        "PBDOT_ERR", "PBDOT_SHK_ERR", "PBDOT_GR_ERR", "ALOS_PB_ERR"]
SEALED = ["PSDOT_OBS", "PSDOT_SHK", "PSDOT_B", "MODEL_PSDOT_B", "ALOS_PS", "PBDOT", "PBDOT_SHK", "PBDOT_GR", "ALOS_PB",
          "BSURF", "BSURF_ERR", "CHAR_AGE", "CHAR_AGE_ERR"]


def present(v):
    v = (v or "").strip()
    return v not in ("", "nan", "NaN", "--", "None", "*")


def main(src, openp, sealp):
    rows = list(csv.DictReader(open(src, newline="")))
    cols = list(rows[0].keys())
    missing = [c for c in OPEN + SEALED if c not in cols]
    extra = [c for c in cols if c not in OPEN + SEALED]
    if missing or extra:
        raise SystemExit(f"column mismatch: missing {missing}, unexpected {extra} (stop: nothing written)")
    with open(openp, "w", newline="") as fh:
        w = csv.writer(fh); w.writerow(OPEN + ["HAS_ALOS_PS", "HAS_ALOS_PB"])
        for r in rows:
            w.writerow([r[c] for c in OPEN] + [int(present(r["ALOS_PS"])), int(present(r["ALOS_PB"]))])
    with open(sealp, "w", newline="") as fh:
        w = csv.writer(fh); w.writerow(["NAME"] + SEALED)
        for r in rows:
            w.writerow([r["NAME"]] + [r[c] for c in SEALED])
    h = hashlib.sha256(open(sealp, "rb").read()).hexdigest()
    n_ps = sum(present(r["ALOS_PS"]) for r in rows); n_pb = sum(present(r["ALOS_PB"]) for r in rows)
    n_any = sum(present(r["ALOS_PS"]) or present(r["ALOS_PB"]) for r in rows)
    print(f"rows {len(rows)}; with ALOS_PS {n_ps}; with ALOS_PB {n_pb}; with either {n_any}")
    print(f"open file written; sealed file sha256 {h}")


if __name__ == "__main__":
    if len(sys.argv) != 4:
        raise SystemExit(__doc__)
    main(*sys.argv[1:])
