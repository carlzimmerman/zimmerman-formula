#!/usr/bin/env python3
"""PSR1: build the graded measured table from the look-up agent's sealed file (opened after the gate and K1 commits).

  python3 -I psr1_unseal.py <lane dir>

Checks the sealed file's sha256 against the hash committed with the open inputs, then writes psr1_measured.csv
(compilation, name, a_m_s2) for the two graded compilations. Units as departure 1. Adopts nothing.
"""
import csv, hashlib, os, sys

SHA = "f4f260caf8845fef2acdb3e48f77c5db1815fdfa4a983b0a2edc8e7dcd7af59a"
UNIT = {"1e-10 m/s^2": 1.0e-10, "mm/s/yr": 1.0e-3 / 3.15576e7}


def main(lane):
    p = os.path.join(lane, "psr1_sealed_measured_as_received.csv")
    h = hashlib.sha256(open(p, "rb").read()).hexdigest()
    if h != SHA:
        raise SystemExit(f"sealed file hash mismatch: {h}")
    rows = [r for r in csv.DictReader(open(p)) if r["quantity"] == "a_los" and r["compilation"] in ("Moran2024", "Donlon2024")]
    with open(os.path.join(lane, "psr1_measured.csv"), "w", newline="") as fh:
        w = csv.writer(fh); w.writerow(["compilation", "name", "a_m_s2"])
        for r in rows:
            w.writerow([r["compilation"], r["pulsar"], f"{float(r['value']) * UNIT[r['units']]:.6e}"])
    print(f"psr1_unseal: hash ok; {len(rows)} measured accelerations written "
          f"({sum(r['compilation'] == 'Moran2024' for r in rows)} Moran2024, {sum(r['compilation'] == 'Donlon2024' for r in rows)} Donlon2024)")


if __name__ == "__main__":
    main(sys.argv[1])
