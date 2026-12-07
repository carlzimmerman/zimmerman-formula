#!/usr/bin/env python3
"""PSR1: build the graded position / error table from the look-up agent's OPEN file, by departure 1's rules.

  python3 -I psr1_prepare.py <lane dir>

Reads psr1_open_lookup.csv (names, positions, distances, errors, methods, flags; NO measured acceleration).
Writes psr1_positions.csv: one row per (compilation, pulsar) with l, b, d, sigma in m/s^2, kept flag and the
red-team flags r1 (no measured pulsar parallax), r2 (dropped by Donlon et al. 2025), r3 (distance differs between
the two graded compilations by more than a factor 1.2). Reads no measured value. Adopts nothing.
"""
import csv, math, os, sys

SUN_X_PC, SUN_Z_PC = 8122.0, 20.8          # the primary's own convention, recovered from open positions (departure 1)
MMSYR = 1.0e-3 / 3.15576e7                 # 1 mm/s/yr in m/s^2
EXCLUDED = {"B1259-63": "Be-star companion, mass transfer (flagged by Donlon et al. 2024)",
            "J2339-0533": "redback (flagged by Donlon et al. 2024)"}
R1 = {"J0348+0432"}                        # companion parallax with a prior, no measured pulsar parallax
R2 = {"J2043+1711"}                        # removed by Donlon et al. 2025


def main(lane):
    rows = list(csv.DictReader(open(os.path.join(lane, "psr1_open_lookup.csv"))))
    mor = {r["pulsar"]: r for r in rows if r["compilation"] == "Moran2024"}
    don = {r["pulsar"]: r for r in rows if r["compilation"] == "Donlon2024"}
    pos = {}
    for n, r in mor.items():
        X, Y, Z = SUN_X_PC - float(r["x_gc_pc"]), float(r["y_gc_pc"]), float(r["z_gc_pc"]) - SUN_Z_PC
        d = math.sqrt(X * X + Y * Y + Z * Z)
        pos[n] = (math.degrees(math.atan2(Y, X)) % 360.0, math.degrees(math.asin(Z / d)), d / 1e3)
    r3 = {n for n in don if abs(math.log(pos[n][2] / float(don[n]["distance_kpc"]))) > math.log(1.2)}
    out = []
    for n in sorted(mor):
        l, b, d = pos[n]; r = mor[n]
        assert r["sigma_units"] == "1e-10 m/s^2"
        out.append(["Moran2024", n, f"{l:.4f}", f"{b:.4f}", f"{d:.5f}", f"{float(r['sigma_a_los']) * 1e-10:.6e}",
                    0 if n in EXCLUDED else 1, EXCLUDED.get(n, ""), int(n in R1), int(n in R2), int(n in r3)])
    for n in sorted(don):
        l, b, _ = pos[n]; r = don[n]
        assert r["sigma_units"] == "mm/s/yr"
        out.append(["Donlon2024", n, f"{l:.4f}", f"{b:.4f}", f"{float(r['distance_kpc']):.5f}",
                    f"{float(r['sigma_a_los']) * MMSYR:.6e}", 0 if n in EXCLUDED else 1, EXCLUDED.get(n, ""),
                    int(n in R1), int(n in R2), int(n in r3)])
    with open(os.path.join(lane, "psr1_positions.csv"), "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["compilation", "name", "l_deg", "b_deg", "d_kpc", "sigma_m_s2", "kept", "excluded_why", "r1", "r2", "r3"])
        w.writerows(out)
    k = lambda c: sum(1 for o in out if o[0] == c and o[6] == 1)
    print(f"psr1_prepare: Moran2024 {len(mor)} rows, kept {k('Moran2024')}; Donlon2024 {len(don)} rows, kept {k('Donlon2024')}; "
          f"r3 (distance factor > 1.2): {', '.join(sorted(r3))}")


if __name__ == "__main__":
    main(sys.argv[1])
