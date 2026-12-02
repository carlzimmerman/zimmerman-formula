"""Compare already extracted wave windows with the independent material rank."""
import hashlib
import json
import math
import platform
import sys
from pathlib import Path

import numpy as np
import scipy

from experiment import HERE, SHEETS, SMOOTH, WAVES


def load(name):
    return json.loads((HERE/(name+".json")).read_text())


def extent(values):
    return [min(values),max(values)] if values else None


def main():
    cold = load("sheet")["rows"]
    waves = {case:load(case)["rows"] for case in WAVES}
    censuses = {case:load("husimi_"+case) for case in ("e003","e001","e0005","free")}
    controls = {}
    analysis = {}
    for case,census in censuses.items():
        bins = census["radius_samples"]
        for epoch,rows in census["rows"].items():
            if case=="free" or float(epoch)<1:
                assert not any(r["first_seven_after_one_three_five"] or r["widest_exactly_seven"] for r in rows)
                controls[case+"_"+epoch] = extent([n for r in rows for n in r["count_range"]])
                continue
            actual = cold["reference"][epoch]["folds"][2]["radius"]
            ranked = []
            direct = []
            for r in rows:
                located = r["first_seven_after_one_three_five"]
                if located is not None:
                    ranked.append((located,r["blind_aperture_mass_fraction"]))
                if r["exact_five_to_seven_radii"]:
                    direct.append(r["exact_five_to_seven_radii"][0])
            nearest = round(actual*(bins-1)/math.pi)
            at_seven = sum(any(n==7 and i<=nearest<=j for n,i,j in r["count_runs"]) for r in rows)
            analysis[case+"_"+epoch] = dict(
                ray_R3=actual,general_count=len(ranked),general_radii=extent([v[0] for v in ranked]),
                general_mass=extent([v[1] for v in ranked]),exact_count=len(direct),exact_radii=extent(direct),
                seven_at_nearest_ray_sample=at_seven,
                seven_positive_width=sum(r["widest_exactly_seven"] is not None and
                                         r["widest_exactly_seven"][1]>r["widest_exactly_seven"][0]
                                         for r in rows),
                changed_when_spatial_stride_doubled=sum(
                    (r["coarse_at_least_seven"] is None)!=(r["first_seven_after_one_three_five"] is None)
                    for r in rows))
    checks = {}
    for b in ("5.0","6.0","8.0","10.0"):
        ref = cold["reference"][b]
        err_r = max(abs(cold[k][b]["folds"][2]["radius"]-ref["folds"][2]["radius"]) for k in SHEETS)
        err_sigma = abs(waves["e0005"][b]["smoothed_mass_R3"][2] - ref["smoothed_mass_R3"][2])
        err_space = abs(waves["e001"][b]["smoothed_mass_R3"][0] - waves["e001_spatial"][b]["smoothed_mass_R3"][0])
        err_time = abs(waves["e001"][b]["smoothed_mass_R3"][0] - waves["e001_temporal"][b]["smoothed_mass_R3"][0])
        assert err_r<9e-6 and err_sigma<9e-5 and err_space<3e-8 and err_time<6e-6
        checks[b] = dict(maximum_sheet_R3_change=err_r,smoothed_wave_sheet_difference=err_sigma,
                         eps001_wave_mesh_difference=err_space,eps001_wave_time_difference=err_time)
    manifest = dict(python=sys.version.split()[0],numpy=np.__version__,scipy=scipy.__version__,
                    machine=platform.machine(),sha256={})
    for f in sorted(HERE.iterdir()):
        if f.suffix in (".py",".json") and f.name!="comparison.json":
            manifest["sha256"][f.name] = hashlib.sha256(f.read_bytes()).hexdigest()
    report = dict(controls=controls,checks=checks,wave_only=analysis,provenance=manifest)
    (HERE/"comparison.json").write_text(json.dumps(report,indent=2)+"\n")


if __name__=="__main__":
    main()
