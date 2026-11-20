#!/usr/bin/env python3
"""K2B1 runner: execs ESH1's or CAG2's grader text (read only) with the cold function swapped by k2_core.install, outputs to this folder.
    python3 -I k2b1_run.py esh1 base|k2|k2_mut [--mutate-r|--mutate-gas]
    python3 -I k2b1_run.py cag2 base|k2|k2_mut [--mutate]
Only two kinds of text edits are made to the grader: (1) after the grader loads OCS1's ocs1_formb.py, k2_core.install(F, mode) is called;
(2) its two output paths point to this folder with a mode prefix. Inputs are still read from the grader's own folder.
kappa = 1/2 and X FITTED; cold dark energy is a gravitating field component, never a particle; not theory closed."""
import os, sys, json
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"): os.environ[v] = "1"
ME = os.path.dirname(os.path.abspath(__file__)); UP = os.path.dirname(ME); sys.path.insert(0, ME)
import k2_core
which, mode = sys.argv[1], sys.argv[2]; assert which in ("esh1", "cag2") and mode in ("base", "k2", "k2_mut")
src = os.path.join(UP, {"esh1": "ESH1_erass1_independent_shear_outer/esh1_grade.py", "cag2": "CAG2_per_cluster_lensing_amplitude/cag2_grade.py"}[which])
T = open(src).read()
def sub(a, b):
    global T
    assert T.count(a) == 1, a
    T = T.replace(a, b)
sub("spec.loader.exec_module(F)", f"spec.loader.exec_module(F); __import__('k2_core').install(F, {mode!r})")
if which == "esh1":
    sub('open(os.path.join(HERE, f"esh1_results{TAG}.json"), "w")', f'open(os.path.join({ME!r}, "{mode}_esh1_results" + TAG + ".json"), "w")')
    sub('open(os.path.join(HERE, f"esh1{TAG}.out"), "w")', f'open(os.path.join({ME!r}, "{mode}_esh1" + TAG + ".out"), "w")')
else:
    sub('open(os.path.join(HERE, f"cag2_results{TAG}.json"), "w")', f'open(os.path.join({ME!r}, "{mode}_cag2_results" + TAG + ".json"), "w")')
    sub('open(os.path.join(HERE, f"cag2{TAG}.out"), "w")', f'open(os.path.join({ME!r}, "{mode}_cag2" + TAG + ".out"), "w")')
sys.argv = [src] + sys.argv[3:]
try:
    exec(compile(T, src, "exec"), {"__file__": src, "__name__": "__main__"})
finally:
    json.dump(dict(which=which, mode=mode, argv=sys.argv[1:], k2=k2_core.k2_summary()), open(os.path.join(ME, f"{mode}_{which}{''.join(a.replace('--', '_') for a in sys.argv[1:])}_k2stat.json"), "w"), indent=1)
