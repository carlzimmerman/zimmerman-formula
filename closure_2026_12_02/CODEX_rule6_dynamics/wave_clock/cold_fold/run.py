"""Reproduce the isolated two-species cold-sheet comparison in a scratch directory."""
import argparse
import hashlib
import json
import math
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

import numpy as np
from scipy.constants import c, electron_volt, hbar, parsec
from scipy.optimize import brentq

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "sphere"))
from sphere import A0, G, INPUT, R0_KPC, STOCK, X, mass_fraction, seed_cold_mass

M = seed_cold_mass()
stock = json.loads(STOCK.read_text())
T = stock["targets"]["compact"]["target_Msun"] / M
R = stock["native_today_r3_kpc"] / R0_KPC
B_COMPACT = 10**10.45 / M
A = A0 * R0_KPC**2 / (G*M)
velocity = math.sqrt(G*M/R0_KPC)
time_unit = R0_KPC * 1e3 * parsec / (1e3 * velocity) / (365.25*86400*1e9)
epsilon = hbar * c**2 / (1e-20 * electron_volt * R0_KPC * 1e3 * parsec * velocity * 1000)

# Conservative rank solver: labels per species, softening, base steps, end, sample stride.
CASES = {
    "rank_a": (4000, .01, 10800, 2.7, 20),
    "rank_b": (8000, .005, 21600, 2.7, 40),
    "rank_cnew": (16000, .0025, 43200, 2.7, 80),
    "rank_c_labels": (32000, .0025, 43200, 2.7, 80),
    "rank_c_time": (16000, .0025, 86400, 2.7, 160),
    "rank_d": (32000, .00125, 86400, 2.7, 160),
    "rank_f": (64000, .000625, 104000, 2.6, 200),
    # Continuous material elements and force mesh: grid cells, labels, steps, end, stride.
    "mesh_fin": (4000, 16000, 21600, 2.7, 40),
}
GUARDS = {"rank_cnew", "rank_f"}


def law(baryon, radius):
    return math.hypot(baryon/2, math.sqrt(A*baryon)*radius) - baryon/2


def report_case(name, directory):
    data = np.genfromtxt(directory / f"de-{name}.txt", names=True)
    columns = data.dtype.names
    t = data["t"]
    assert np.isclose(t[-1], CASES[name][3]) and np.allclose(np.diff(t), .005)
    assert np.all(np.isfinite(data.tolist()))
    errors = np.abs(data["energy"]/data["energy"][0]-1)

    def snapshot(i):
        r, cold, baryon = (float(data[k][i]) for k in ("r3","cold","bary"))
        fixed, fixed_b = (float(data[k][i]) for k in ("cold_fixed","bary_fixed"))
        out = {
            "time": float(t[i]), "third_radius_kpc": r*R0_KPC,
            "third_label": float(data["q3"][i]), "cold_third_over_archived_target": cold/T,
            "third_compact_law_mass_ratio": cold/law(B_COMPACT,r) if r else None,
            "third_cloud_law_mass_ratio": cold/law(baryon,r) if r else None,
            "third_cloud_force_ratio": (cold+baryon)/(baryon+law(baryon,r)) if r else None,
            "largest_fold_kpc": float(data["outerfold"][i]*R0_KPC),
            "cold_largest_fold_over_target": float(data["cold_outer"][i]/T),
            "cold_fixed_over_target": fixed/T, "baryons_fixed_Msun": fixed_b*M,
            "fixed_cloud_force_ratio": (fixed+fixed_b)/(fixed_b+law(fixed_b,R)),
            "fixed_streams": int(data["fixed_streams"][i]),
        }
        if "fourth_r3" in columns:
            out.update(radius_kpc_after_4x_label_thinning=float(data["fourth_r3"][i]*R0_KPC),
                       preimages_outside=int(data["foldcount_out"][i]),
                       preimages_inside=int(data["foldcount_in"][i]),
                       noninterpolated_third_mass_over_target=float(data["node_mass"][i]/T))
        return out

    def bracket(field, threshold):
        hits = np.flatnonzero(data[field] >= threshold)
        if not len(hits):
            return None
        i = int(hits[0])
        assert i > 0
        return [snapshot(i-1), snapshot(i)]

    first = int(np.flatnonzero(data["cold_fixed"] >= T)[0])
    fraction = (T-data["cold_fixed"][first-1])/(data["cold_fixed"][first]-data["cold_fixed"][first-1])
    window = abs(data["cold_fixed"]/T-1) <= .05
    yes = data["r3"] > 0
    near = (t >= 2.245) & (t <= 2.300)
    assert not np.any(data["r3"] > data["outerfold"]+1e-15)
    assert not np.any(data["cold"] > data["cold_outer"]+1e-14)
    result = {
        "solver_parameters": CASES[name],
        "fixed_target_crossing": bracket("cold_fixed",T),
        "linear_time_interpolant": float(t[first-1]+fraction*(t[first]-t[first-1])),
        "outer_fold_reaches_fixed_aperture": bracket("outerfold",R),
        "third_fold_reaches_fixed_aperture": bracket("r3",R),
        "third_fold_encloses_archived_target": bracket("cold",T),
        "energy_fraction_max_to_crossing": float(np.max(errors[:first+1])),
        "energy_fraction_max_over_run": float(np.max(errors)),
        "sampled_five_percent_mass_window": {
            "times": [float(t[window].min()),float(t[window].max())],
            "max_largest_fold_over_native_radius": float(max(data["outerfold"][window])/R),
            "max_largest_fold_mass_over_target": float(max(data["cold_outer"][window])/T),
            "stream_counts_at_native_radius": np.unique(data["fixed_streams"][window]).astype(int).tolist(),
        },
        "time_samples": [snapshot(int(np.argmin(abs(t-now)))) for now in [2.15,2.25,2.3,2.35,2.4,2.45,2.5,2.6]],
    }
    if "foldcount_in" in columns:
        assert np.all(data["foldcount_in"][yes] == 7) and np.all(data["foldcount_out"][yes] == 5)
        result["max_sampled_point_vs_element_mass_diff_in_window_over_target"] = float(
            np.max(abs(data["node_mass"][near]-data["cold"][near]))/T)
    if name in GUARDS:
        fields = (directory/f"de-{name}.guard").read_text().split()
        assert fields[0] == "guard"
        split, exterior, min_slope, margin, max_interior, min_early, samples = map(float, fields[1:])
        assert min_slope > 0 and margin > 0 and min_early > 0 and max_interior < R
        assert int(samples) == round(.055/(CASES[name][3]/CASES[name][2]))+1
        result["every_integration_step_guard"] = {
            "time_interval":[2.245,2.3], "first_arrival_excluded_through":2.270,
            "inner_label_cut":split, "outer_label_cut":exterior,
            "minimal_outer_dxdq_since_t0":min_slope, "min_x_outer_minus_max_inner":margin,
            "maximum_inner_radius":max_interior, "max_fold_radius_kpc":max_interior*R0_KPC,
            "max_fold_charge_over_target":float(mass_fraction(exterior)/T),
            "min_target_label_distance_beyond_native_through_2p270":min_early,
            "integration_endpoints_in_window":int(samples),
        }
    return result


def calculate(directory):
    compiler = shutil.which("clang++") or shutil.which("c++")
    for solver in ("rank", "sheet"):
        subprocess.run([compiler,"-std=c++17","-O3",str(HERE/f"{solver}.cpp"),"-o",str(directory/solver)],
                       check=True)
    for name, parameters in CASES.items():
        mesh = name.startswith("mesh")
        args = [directory/("sheet" if mesh else "rank"), *map(str,parameters), str(R)]
        if not mesh:
            args.append(str(T))
        if name in GUARDS:
            args.append("guard")
        print(name, flush=True)
        with (directory/f"de-{name}.txt").open("w") as stdout, (directory/f"de-{name}.guard").open("w") as stderr:
            subprocess.run(args,check=True,stdout=stdout,stderr=stderr)


def summary(directory):
    q = brentq(lambda x:mass_fraction(x)-T,1.,2.)
    z = R/q
    common = math.sqrt(q**3/2)*(math.acos(math.sqrt(z))+math.sqrt(z*(1-z)))
    return {
        "inputs": {"M_cold_Msun":M, "R0_kpc":R0_KPC, "V0_km_s":velocity, "t0_Gyr":time_unit,
                   "R_native_kpc":R*R0_KPC, "reference_charge_Msun":T*M, "target_fraction":T,
                   "X":X, "dimensionless_a0":A, "compact_baryons_Msun":B_COMPACT*M,
                   "compact_rM_kpc": R0_KPC*math.sqrt(B_COMPACT/A),
                   "baryons_required_at_target_and_native_radius_Msun":T*T/(A*R*R-T)*M,
                   "heavy_mass_eV":1e-20, "heavy_epsilon_at_V0":epsilon,
                   "heavy_de_Broglie_pc_at_V0":2*math.pi*epsilon*R0_KPC*1000},
        "continuum_freefall_comparison": {
            "initial_target_label":q,
            "unconditional_lower_time":common/math.sqrt(1+1/X),
            "before_target_label_is_crossed_lower_time":common/math.sqrt(T+1/X),
            "before_target_label_is_crossed_upper_time":common/math.sqrt(T),
        },
        "sha256":{p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in
                  [HERE/"rank.cpp",HERE/"sheet.cpp",HERE/"run.py",HERE.parent/"sphere"/"sphere.py",INPUT,STOCK]},
        "cases":{name:report_case(name,directory) for name in CASES},
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--reuse",type=Path,help="collect existing de-*.txt and guard files in scratch")
    parser.add_argument("--out",type=Path,default=HERE/"results.json")
    args=parser.parse_args()
    if args.reuse:
        result=summary(args.reuse)
    else:
        with tempfile.TemporaryDirectory() as temp:
            directory=Path(temp)
            calculate(directory)
            result=summary(directory)
    args.out.write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
