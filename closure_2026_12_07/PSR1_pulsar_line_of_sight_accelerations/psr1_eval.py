#!/usr/bin/env python3
"""PSR1 evaluation: predicted line-of-sight acceleration differences for pulsars, from the committed field tables.

  python3 -I psr1_eval.py <repo root> <csv: name,l_deg,b_deg,d_kpc> <out csv> [--mutate-los] [--zsun-kpc Z]

For each pulsar and each table in psr1_fields/ (model, footing where relevant, census row) it writes
  dalos       = [g(x_pulsar) - g(x_Sun)] . n   (m/s^2; n = unit vector from the Sun to the pulsar;
                positive = the pulsar accelerates away from the Sun relative to the Sun)
  dalos_vert  = the part from the vertical components only, (g_z(pulsar) - g_z(Sun)) n_z
  dalos_plane = the part from the in-plane components only (dalos = dalos_vert + dalos_plane)
A pulsar outside the field grid (R 1 to 16 kpc, |z| <= 5 kpc; criteria) gets status NOT COVERED and empty values.
--mutate-los reverses n in the projection (the frozen MUTATE control); the output name gets '_MUTATE' before its
extension, so it never overwrites the primary output.
Sun at (R0, 0, z_Sun) with R0 = 8.122 kpc (MWC1 / CFG514) and z_Sun = 0 by default (the census models are symmetric
about the plane and state no z_Sun; --zsun-kpc is information only). Galactocentric frame: x from the centre to the Sun,
y toward l = 90 deg, z toward b = 90 deg. Reads no pulsar measurement. Adopts nothing.
"""
import csv, json, math, os, sys
import numpy as np
from scipy.interpolate import RegularGridInterpolator

R0 = 8.122
LANE = os.path.join("closure_2026_12_07", "PSR1_pulsar_line_of_sight_accelerations", "psr1_fields")
RMIN, RMAX, ZMAX = 1.0, 16.0, 5.0


def load_fields(root):
    d = os.path.join(root, LANE); out = {}
    for fn in sorted(os.listdir(d)):
        if not fn.endswith(".npz"):
            continue
        z = np.load(os.path.join(d, fn))
        meta = json.loads(str(z["meta"]))
        R, zz = z["R"], z["z"]
        out[fn[:-4]] = dict(meta=meta, iR=RegularGridInterpolator((R, zz), z["g_R"], bounds_error=True),
                            iz=RegularGridInterpolator((R, zz), z["g_z"], bounds_error=True))
    if not out:
        raise SystemExit(f"no field tables in {d}")
    return out


def _g(F, x, y, z):
    R = math.hypot(x, y)
    p = np.array([[R, z]])
    gR, gz = float(F["iR"](p)[0]), float(F["iz"](p)[0])
    return np.array([gR * x / R, gR * y / R, gz])


def delta_a(F, l_deg, b_deg, d_kpc, mutate=False, zsun=0.0):
    l, b = math.radians(l_deg), math.radians(b_deg)
    n = np.array([-math.cos(b) * math.cos(l), math.cos(b) * math.sin(l), math.sin(b)])
    S = np.array([R0, 0.0, zsun]); X = S + d_kpc * n
    R, z = math.hypot(X[0], X[1]), X[2]
    res = dict(R=R, z=z, covered=(RMIN <= R <= RMAX) and abs(z) <= ZMAX)
    if not res["covered"]:
        return res
    D = _g(F, *X) - _g(F, *S)
    m = -n if mutate else n
    res.update(dalos=float(D @ m), vert=float(D[2] * m[2]), plane=float(D[0] * m[0] + D[1] * m[1]))
    return res


def main(argv):
    args = [a for a in argv[1:]]
    mutate = "--mutate-los" in args
    zsun = 0.0
    if "--zsun-kpc" in args:
        i = args.index("--zsun-kpc"); zsun = float(args[i + 1]); del args[i:i + 2]
    args = [a for a in args if a != "--mutate-los"]
    if len(args) != 3:
        raise SystemExit(__doc__)
    root, inp, outp = args
    if mutate:
        stem, ext = os.path.splitext(outp); outp = stem + "_MUTATE" + (ext or ".csv")
    FL = load_fields(root)
    rows = list(csv.DictReader(open(inp)))
    cols = ["name", "l_deg", "b_deg", "d_kpc", "R_kpc", "z_kpc", "model", "footing", "census", "census_label", "status",
            "dalos_m_s2", "dalos_vert_m_s2", "dalos_plane_m_s2"]
    with open(outp, "w", newline="") as fh:
        w = csv.writer(fh); w.writerow(cols)
        for r in rows:
            l, b, d = float(r["l_deg"]), float(r["b_deg"]), float(r["d_kpc"])
            for key, F in FL.items():
                m = F["meta"]; res = delta_a(F, l, b, d, mutate=mutate, zsun=zsun)
                base = [r["name"], l, b, d, f"{res['R']:.6f}", f"{res['z']:.6f}", m["model"], m["footing"] or "-", m["census"], m["census_label"]]
                if res["covered"]:
                    w.writerow(base + ["COVERED", f"{res['dalos']:.6e}", f"{res['vert']:.6e}", f"{res['plane']:.6e}"])
                else:
                    w.writerow(base + ["NOT COVERED", "", "", ""])
    print(f"psr1_eval: {len(rows)} pulsars x {len(FL)} tables -> {outp}{' (MUTATE: n reversed)' if mutate else ''}; z_Sun {zsun} kpc")


if __name__ == "__main__":
    main(sys.argv)
