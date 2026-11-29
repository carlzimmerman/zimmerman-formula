"""Audit all settings and report actual time inside the third-caustic aperture."""
import json
import hashlib
from pathlib import Path
from statistics import median

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[3]
def span(a):return dict(min=min(a),median=median(a),max=max(a))
def hash_file(path):return hashlib.sha256(path.read_bytes()).hexdigest()

def main():
    data={k:json.loads((HERE/(k+".json")).read_text()) for k in ("base","fine","soft","refine")}
    assert [len(d["rows"]) for d in data.values()]==[28,28,14,42]
    for k in ("base","fine","soft"):
        assert all(hash_file(ROOT/p)==h for p,h in data[k]["inputs_sha256"].items())
    assert data["refine"]["refine_sha256"]==hash_file(HERE/"refine.py")
    rows=[r for d in data.values() for r in d["rows"]]
    assert all(r.get("status","passed")=="passed" and r["max_s"]<1 for r in rows)
    ids={(r["source"],r["foot"],r["step_Myr"],r["soft_factor"],r["cohort"]):r for r in rows}
    assert len(ids)==112
    key="continuous_late_mean_over_target"
    def paired(settings,other,field=key):
        return [r[field]-ids[(src,foot,*other)][field] for (src,foot,*q),r in ids.items() if tuple(q)==settings]
    summary={}
    for foot in ("canonical","alt"):
        full=[r for r in data["fine"]["rows"] if r["cohort"]=="full" and r["foot"]==foot]
        assert len(full)==7 and len({r["source"] for r in full})==7
        keys=[key,"continuous_exterior_residence_over_target","continuous_exterior_with_any_visit",
              "continuous_exterior_majority","last_mass_over_target","late_mean_over_target","initially_outside_turnaround"]
        section={k:span([r[k] for r in full]) for k in keys}
        section["paired_full_minus_inside"]=span([r[key]-ids[(r["source"],foot,5,1,"inside")][key] for r in full])
        section["late_peak_across_seeds"]=max(r["late_minmax"][1] for r in full)
        section["seed_values"]=[dict(source=r["source"],mass_target_msun=r["cold_target_at_edge_Msun"],
             mean_over_target=r[key],initial_outside_T_contribution=r["continuous_exterior_residence_over_target"],
             paired_control=ids[(r["source"],foot,5,1,"inside")][key]) for r in full]
        summary[foot]=section
    sensitivity={}
    for s,t in [((10,1,"full"),(5,1,"full")),((5,1,"full"),(2.5,1,"full")),
                ((2.5,1,"full"),(2.5,.75,"full")),((2.5,.75,"full"),(2.5,.5,"full")),
                ((2.5,1,"full"),(2.5,.5,"full"))]:
        sensitivity[str((s,t))]=max(map(abs,paired(s,t)))
    verification=dict(max_physical_to_softened_polarization_ratio=max(r["max_s"] for r in rows),
            max_normalized_work_adjusted_energy_error=max(r["work_adjusted_energy_error"] for r in rows),
            max_angular_error=max(r["max_angular_error"] for r in rows),
            max_time_integral_minus_50Myr_sampling=max(abs(r[key]-r["late_mean_over_target"]) for r in rows),
            max_measured_mean_across_112=max(r[key] for r in rows),
            max_measured_snapshot_across_112=max(r["late_minmax"][1] for r in rows))
    assert verification["max_measured_mean_across_112"]<1
    assert all(r["continuous_exterior_majority"]==0 for r in rows)
    return dict(n_evolutions=len(rows),primary_5_Myr=summary,sensitivity_max_absolute_target_fraction=sensitivity,verification=verification)


if __name__=="__main__":print(json.dumps(main(),indent=2))
