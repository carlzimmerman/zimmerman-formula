"""Step 5: the frozen words A, B, C on the fresh sky. usage: s5_main.py canonical|alt part(0..3)  (50 redraws each part)"""
import sys, json, os, numpy as np, core as c, real
foot, part = sys.argv[1], int(sys.argv[2]); P, D = real.load(); o = real.run(P, D, foot, nd=50, seed=part)
json.dump(o, open(os.path.join(c.HERE, 'tmp', 'main_%s_%d.json' % (foot, part)), 'w'))
print(real.line('part %d' % part, o)); print({k: np.round(v, 3).tolist() for k, v in o['p'].items()})
