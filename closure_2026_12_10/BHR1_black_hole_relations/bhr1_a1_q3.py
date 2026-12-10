"""BHR1 addendum A1, Q3: co-mover cones (frozen selection) + 5 offset cones per system (control K-b).
  BHR1_RAW=<raw dir> python3 -I bhr1_a1_q3.py <query dir>
Runs bhr1_tap.py once per cone, sequentially (one connection)."""
import sys, math, subprocess, json
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
import bhr1_a1_common as C

qdir = Path(sys.argv[1]); qdir.mkdir(parents=True, exist_ok=True)
plan = []
for s in C.systems():
    d_kpc = 1 / s["plx"]
    rM = C.r_M_AU(s["M_BH"], C.A0["canonical"])
    theta = 5 * rM / (d_kpc * 1e3) / 3600  # deg (AU / pc = arcsec)
    dmu = 5 / (4.74 * d_kpc)
    for k in range(6):
        ddec = 0 if k == 0 else 3 * theta * [1, -1, 0, 0, 2][k - 1]
        dra = 0 if k == 0 else 3 * theta * [0, 0, 1, -1, 0][k - 1] / math.cos(math.radians(s["dec"]))
        ra0, de0 = s["ra"] + dra, s["dec"] + ddec
        q = (f"SELECT source_id, ra, dec, parallax, parallax_error, pmra, pmra_error, pmdec, pmdec_error, phot_g_mean_mag, "
             f"bp_rp, ruwe, radial_velocity, radial_velocity_error FROM gaiadr4.gaia_source WHERE "
             f"1 = CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {ra0:.8f}, {de0:.8f}, {theta:.8f})) "
             f"AND ABS(parallax - {s['plx']:.6f}) < 3 * SQRT(parallax_error * parallax_error + {s['plx_err']**2:.8f}) + 0.1 "
             f"AND SQRT((pmra - {s['pmra']:.6f}) * (pmra - {s['pmra']:.6f}) + (pmdec - {s['pmdec']:.6f}) * (pmdec - {s['pmdec']:.6f})) < {dmu:.6f}")
        nm = f"q3_{s['source_id']}_{k}"
        (qdir / f"{nm}.adql").write_text(q + "\n")
        plan.append(nm)
print(f"{len(plan)} cone queries"); sys.stdout.flush()
tap = Path(__file__).resolve().parent / "bhr1_tap.py"
for nm in plan:
    if (C.RAW / f"{nm}.csv").exists(): continue
    for attempt in range(3):
        r = subprocess.run([sys.executable, "-I", str(tap), nm, str(qdir / f"{nm}.adql"), str(C.RAW)], capture_output=True, text=True)
        if r.returncode == 0: print(r.stdout.strip()); break
        print(f"{nm} attempt {attempt} failed: {r.stderr.strip()[-200:]}")
    sys.stdout.flush()
