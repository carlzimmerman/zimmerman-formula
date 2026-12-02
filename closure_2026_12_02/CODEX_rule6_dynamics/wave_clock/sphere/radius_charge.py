"""Find sampled crossing brackets for the native radius and cold mass independently."""
import hashlib
import json
import math
from pathlib import Path
from scipy.constants import c, electron_volt, hbar, parsec

HERE = Path(__file__).resolve().parent
TARGETS = HERE.parents[1] / "curvature_clock/patch/fold_stock.json"
CASES = ("base", "high", "higher", "largebox", "eps025_refined",
         "cmb_extended", "cmb_double", "radial_baryons")


def summarize(path, radius, mass):
    data = json.loads(path.read_text())
    supplied_mass = data["fixed_target_fraction"] * data["cold_mass_Msun"]
    assert math.isclose(supplied_mass, mass, rel_tol=5e-13)
    points = []
    for state in data["samples"]:
        if state["points_across"] < 8:
            continue
        radius_ratio = state["r3"] * data["R0_kpc"] / radius
        mass_ratio = state["cold_fraction"] * data["cold_mass_Msun"] / mass
        assert math.isclose(mass_ratio, state["cold_over_fixed"], rel_tol=5e-13)
        points.append(dict(t=state["time"], radius=radius_ratio, mass=mass_ratio,
                           force=state["force_over_local_law"]))
    def brackets(quantity):
        return [[left, right] for left, right in zip(points, points[1:])
                if left[quantity] < 1 <= right[quantity]]
    return dict(n=data["n"], epsilon=data["eps"], energy_drift=data["max_fractional_energy_drift"],
                time_unit_Gyr=data["time_unit_Gyr"], native_radius_crossings=brackets("radius"),
                native_mass_crossings=brackets("mass"))


def main():
    targets = json.loads(TARGETS.read_text())
    radius = targets["native_today_r3_kpc"]
    mass = targets["targets"]["compact"]["target_Msun"]
    inputs = [HERE / "run" / (case + ".json") for case in CASES]
    rows = {p.stem: summarize(p, radius, mass) for p in inputs}
    for name in ("base", "high", "higher", "largebox"):
        radius_pair, = rows[name]["native_radius_crossings"]
        mass_pair, = rows[name]["native_mass_crossings"]
        assert mass_pair[1]["t"] < radius_pair[0]["t"]
        assert min(row["mass"] for row in radius_pair) > 1.45
    primary = json.loads((HERE / "run/higher.json").read_text())
    speed = primary["v_unit_kms"] * 1000
    wavelength_pc = 2*math.pi*hbar*c**2 / (1e-20*electron_volt*speed*parsec)
    box_pc = primary["outer"] * primary["R0_kpc"] * 1000
    nyquist = dict(mass_eV=1e-20, speed_km_s=speed/1000, wavelength_pc=wavelength_pc,
                   box_pc=box_pc, minimum_intervals=math.ceil(2*box_pc/wavelength_pc),
                   speed_nyquist_km_s_at_65536_intervals=speed/1000*wavelength_pc*65536/(2*box_pc))
    digests = {p.name: hashlib.sha256(p.read_bytes()).hexdigest()
               for p in inputs + [TARGETS, Path(__file__)]}
    print(json.dumps(dict(radius_kpc=radius, target_cold_Msun=mass,
                          contract="first and later upward crossings of each target in all sampled resolved folds",
                          heavy_wave_nyquist=nyquist, cases=rows, sha256=digests), indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
