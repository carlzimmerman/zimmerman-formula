"""TRN1B: the same runs of flat_b_run.py, taken from the end of the list, so that two hands share the work"""
from flat_b_run import one
F = ('canonical', 'alt'); jobs = [(M, f, l, '') for l in (.035, 0, .07) for M in (3e10, 3e9) for f in F]+[(3e10, 'canonical', .035, e) for e in ('same=1', 'agr=0.5', 'seed=2', 'nc=120000')]
for j in [jobs[11], jobs[10], jobs[9], jobs[8], jobs[12], jobs[13], jobs[14]]: one(j)
