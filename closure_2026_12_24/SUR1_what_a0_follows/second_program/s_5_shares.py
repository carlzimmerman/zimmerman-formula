"""Changes planted in the raw widths, read by the RFS1 and ALS1 second programs exactly as they were."""
from s_1_tools import *
als = grab('als', os.path.join(C23, 'ALS1_same_law_in_all_directions', 'second_program', 's_1_tools.py')); d, M = als.load()
for foot, a0 in FOOT.items():
    P0 = als.prepare(d, a0); a = als.fit(P0, als.cols('nZhou', 'y'))[0][0]; b = rfs.fit(P0, rfs.xy)[0][0]; J0 = Joint(P0); q = J0.q; ja = J0.fit(q[['nZhou', 'y']].values)[0][0]; jb = J0.fit(q[['x', 'y']].values)[0][0]
    P1 = als.prepare(widen(d, .1 * d.nZhou.values), a0); P2 = als.prepare(widen(d, .045 * d.x.values), a0); J1, J2 = Joint(P1), Joint(P2)
    print('%s: ALS1 as it was gives back %.1f per cent of 0.1 dex x cosine to Zhou; RFS1 as it was %.1f per cent of 0.045 (speed / 600)^2' % (foot, 1000 * (als.fit(P1, als.cols('nZhou', 'y'))[0][0] - a), 100 / .045 * (rfs.fit(P2, rfs.xy)[0][0] - b)))
    print('   the joint fit on the same plants: %.1f and %.1f per cent; S in the middle %.3f, a plant assumes 0.22' % (1000 * (J1.fit(J1.q[['nZhou', 'y']].values)[0][0] - ja), 100 / .045 * (J2.fit(J2.q[['x', 'y']].values)[0][0] - jb), np.median(J0.S)))
