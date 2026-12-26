"""TRN1B after2.py: two changes at once, made after the numbers; for information, no vote"""
import numpy as np
from drives import one, slope, word, MS, QS, A
for f in A:
    for n, o in (('slow arms and gas replaced four times', dict(slow=1, loads=5)), ('gas replaced four times, twice the usual spin', dict(loads=5, spin=2)), ('gas replaced four times, in step', dict(loads=5, step=1))):
        R = [one((f, M, q, o)) for M in MS for q in QS]; s = slope(R, 'all together'); print('%-10s %-46s gas alone %+.4f, all together %+.4f %s; gas-rich b from gas %.3f, brake %.3f' % (f, n, slope(R, 'gas drives together'), s, word(s), np.mean([r['gas'] for r in R if r['q'] > 9]), np.mean([r['brake'] for r in R if r['q'] > 9])), flush=True)
