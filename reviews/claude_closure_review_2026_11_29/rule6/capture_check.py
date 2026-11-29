"""Reproduce the post-adoption R3 supply diagnostic. Run this file to print its JSON."""
import hashlib
import json
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

sys.dont_write_bytecode = True
ROOT = Path(__file__).resolve().parents[3]
SOLVER = ROOT / "fable52_push/FLD1_fold_reach/fld1_shells.py"
LANE = ROOT / "closure_2026_11_14/CSD1_charge_delivery_at_the_caustic"
RUNS = LANE / "runs"
CASES = [("canonical", 1200), ("canonical", 2400), ("canonical", 4800), ("alt", 2400)]
AMPLITUDE = 11.3
LOG_MB = 9
TOLERANCE = 1e-11


def file_hash(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def seed_file(footing):
    return RUNS / f"csd1_{footing}_M{LOG_MB}_N2400.json"


def flow_file(footing):
    return RUNS / f"csd1_{footing}_M{LOG_MB}_N2400_A11.3.json"


def instrumented_solver():
    # FLD1 owns the force, reflection and timestep. The original CSD1 runner
    # also inserts the S-cos initial condition into that exact source in memory.
    # The four other insertions read the solver state without changing the flow.
    changes = [
        (
            "        r = X / (1 + zi) * (1 + r_perturb); v = cos.H_of_a(1 / (1 + zi)) * r",
            """        r = X / (1 + zi) * (1 + r_perturb); v = cos.H_of_a(1 / (1 + zi)) * r
        delta = np.minimum(amp * Mb / MX, 0.3)
        r = r * (1 - delta / 3)
        v = cos.H_of_a(1 / (1 + zi)) * r * (1 - delta / 3)""",
        ),
        ("    rmax = r.copy()", "    rmax = r.copy()\n    observer.start(r)"),
        (
            "            rn[hit] = 2 * rw[hit] - rn[hit]; vh[hit] = np.abs(vh[hit])",
            """            rn[hit] = 2 * rw[hit] - rn[hit]; vh[hit] = np.abs(vh[hit])
            observer.reflections(hit, rw)""",
        ),
        ("        nsteps += 1", "        nsteps += 1\n        observer.step((t-ti)*L.TU, r)"),
        ("    turned = rmax > 1.01 * r", "    observer.finish(dM, r)\n    turned = rmax > 1.01 * r"),
    ]
    source = SOLVER.read_text()
    for old, new in changes:
        if source.count(old) != 1:
            raise ValueError(f"Solver instrumentation anchor changed: {old}")
        source = source.replace(old, new)
    return compile(source, str(SOLVER), "exec")


class ContactHistory:
    def __init__(self, seed):
        columns = seed["series_cols"]
        data = np.asarray(seed["series"])
        self.times = data[:, columns.index("t_since_start_gyr")]
        self.radii = data[:, columns.index("R_3_kpc")]
        self.demand = float(data[-1, columns.index("Claw_k3")])

    def start(self, radii):
        self.minimum = radii.copy()
        self.touched = np.zeros(radii.size, dtype=bool)
        self.hits = np.zeros(radii.size, dtype=int)

    def reflections(self, mask, walls):
        self.hits[mask] += 1
        self.minimum[mask] = np.minimum(self.minimum[mask], walls[mask])

    def step(self, elapsed, radii):
        boundary = np.interp(elapsed, self.times, self.radii)
        self.touched |= radii <= boundary
        self.minimum = np.minimum(self.minimum, radii)

    def finish(self, mass, positions):
        maximum = float(max(self.radii))
        def fraction(mask):
            return float(mass[mask].sum()) / self.demand

        by_approach = np.argsort(self.minimum)
        cumulative = np.cumsum(mass[by_approach])
        first_enough = int(np.searchsorted(cumulative, self.demand))
        self.result = {
            "target_charge_in_baryon_masses": self.demand / 10**LOG_MB,
            "final_adopted_R3_kpc": float(self.radii[-1]),
            "maximum_tabulated_adopted_R3_kpc": maximum,
            "final_charge_inside_adopted_R3_fraction": fraction(positions < self.radii[-1]),
            "ever_inside_interpolated_R3_at_step_end_fraction": fraction(self.touched),
            "total_third_reflection_charge_anywhere_fraction": fraction(self.hits >= 3),
            "all_time_geometric_ceiling_fraction": fraction(self.minimum <= maximum),
            "ceiling_at_1_25_times_max_R3_fraction": fraction(self.minimum <= 1.25 * maximum),
            "minimum_radius_ever_approached_by_enough_distinct_mass_kpc": float(
                self.minimum[by_approach[first_enough]]
            ),
        }
        if self.result["ever_inside_interpolated_R3_at_step_end_fraction"] > (
            self.result["all_time_geometric_ceiling_fraction"] + TOLERANCE
        ):
            raise AssertionError("Moving-front count exceeded geometric ceiling")


def run_case(case):
    footing, resolution = case
    history = ContactHistory(json.loads(seed_file(footing).read_text()))
    namespace = dict(__file__=str(SOLVER), __name__="fld1_capture_audit", observer=history, amp=AMPLITUDE)
    exec(instrumented_solver(), namespace)
    output = namespace["run"](footing, LOG_MB, N=resolution)
    checks = None
    if resolution == 2400:
        recorded = json.loads(flow_file(footing).read_text())
        errors = [
            abs(value / recorded["reads_end"][radius][key] - 1)
            for radius, row in output["reads_end"].items()
            for key, value in row.items()
            if recorded["reads_end"][radius][key] != 0
        ]
        checks = {
            "step_count_agrees": output["steps"] == recorded["steps"],
            "max_relative_difference_nonzero_fixed_radius_final_reads": max(errors),
        }
        if not checks["step_count_agrees"] or max(errors) > TOLERANCE:
            raise AssertionError(f"Original S-cos flow failed reproduction: {checks}")
    return {
        "footing": footing, "shells": resolution, "integration_steps": output["steps"],
        "original_CSD1_reproduction": checks, **history.result,
    }


def main():
    with ProcessPoolExecutor(max_workers=len(CASES)) as workers:
        cases = list(workers.map(run_case, CASES))
    inputs = [SOLVER, ROOT / "fable52_push/COL1_clock_collapse/col1_lib.py",
              ROOT / "closure_2026_11_06/KD1_unpinned_kq_dust/kd1.json", LANE / "csd1_shells.py"]
    for footing in ("canonical", "alt"):
        inputs.extend([seed_file(footing), flow_file(footing)])
    report = {
        "status": "Post-adoption diagnostic, separate from the frozen CSD1 and BJ1 grades",
        "revision_audited": "4853c8f52041fa82b45ca4b7c584d6e29f2e6aef",
        "input_sha256": {str(path.relative_to(ROOT)): file_hash(path) for path in inputs},
        "log10_baryon_mass_solar": LOG_MB, "initial_redshift": 10, "final_redshift": 0,
        "flow": "CSD1 S-cos growing-mode perturbation A=11.3, law on, mu_K=0",
        "geometry": "Adopted isolated-seed FLD1 clock boundary from CSD1 outputs at N=2400, both footings separate.",
        "normalization": "Every fraction uses the final law charge at the adopted boundary in that footing.",
        "ceiling_proof": [
            "A shell encountering any surface bounded by Rmax must attain a radius at most Rmax.",
            "Sum each such shell once even if its closest approach occurred before the caustic formed.",
            "Radial drift is linear in a timestep; an inward step reflecting at the wall also visits that wall.",
        ],
        "assumptions_and_limits": [
            "The contact statistic uses end-of-step positions and linear interpolation of the recorded R3; it can miss a contact between steps. The geometric ceiling instead uses the whole-step minimum and the specified radius cap.",
            "The ceiling bounds charge retained from fixed trajectories. Conversion feedback, a modified orbit, new charge sources, mergers and forces besides those in this spherical law-on shell model are outside it.",
            "The reflection count tracks hits of the numerical inner wall. Rule 6 imposes a spatial layout and does not require each captured shell to have hit that wall three times.",
            "Shell dynamics holds Lagrangian enclosed charge fixed after shell crossing. A target radius taken from different self-consistent dynamics is a different test.",
            "The canonical ladder varies flow resolution only. All cases use the same N=2400 tabulated boundary per footing. The alt flow was run at N=2400 only. No continuum error estimate is claimed.",
        ],
        "runs": cases,
    }
    print(json.dumps(report, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
