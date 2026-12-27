"""GRH5 known answers 1 and 2 (FROZEN_CRITERIA.md section 4); 3 is read by the grader, 4 by grh5_sat.py. python3 -B grh5_known.py -> grh5_known.out"""
import os, re, sys, subprocess, ctypes as C, numpy as np; from multiprocessing.pool import ThreadPool; import grh5_build as B, grh5_run as R
bad = 0; out = []; X = R.EXT + '/../'; LAW = 'kin=1 k=500 q=.15 '
def sh(a): return subprocess.run([R.EXT + '/gal'] + a.split(), capture_output=True, text=True).stdout.strip()
def say(c, x): global bad; bad += not c; out.append(('PASS  ' if c else 'FAIL  ') + x); print(out[-1], flush=True)
O = 'wb=900 heal=0 chain=1 '; T = [('GRH4 merger', 'grh4/runs/canonical_1e11_9_3.3_0.5_main.txt', f"{LAW}{O}mb=1e11 n=12000 a0=9.3603e-11 tm=3.3 sh=.5 {R.H[9]}"), ('GRH4 merger', 'grh4/runs/alt_1e10_3_5.9_0.5_main.txt', f"{LAW}{O}mb=1e10 n=6000 a0=1.1312e-10 tm=5.9 sh=.5 {R.H[3]}"), ('GRH3 galaxy', 'grh3/runs/g_canonical_1e10_9_main.txt', f"{LAW}{O}mb=1e10 n=6000 a0=9.3603e-11 {R.H[9]}")]
L = [(f, m) for f in R.A0 for m in ('1e11', '3e11')]
with ThreadPool(7) as p: Q = p.map(sh, [t[2] for t in T] + [f'{LAW}wb=750 a0={R.A0[f]} test=9 mb={m} n=6000 tend=5 tm=0 sh=.5' for f, m in L])
for (w, p, _), s in zip(T, Q):
    t = open(X + p).read().strip(); s = re.sub(r' healed=\S+ notpaid=\S+', '', s); s = re.sub(r' small=\S+ went=\S+ undone=\S+ small_by_half_Gyr=\S*', '', s) if 'GRH3' in w else s; say(s == t, f"1. healing off, chain on, w_b 900: stored {w} {os.path.basename(p)[:-4]}: {'every number the same' if s == t else 'NOT the same'}")
for (f, m), s in zip(L, Q[3:]): e = float(re.search(r'strays (\S+)', s)[1]); k = re.search(r'healed=(\d+)', s); k = int(k[1]) if k else -1; say(e < .01 and k >= 20, f"2. law halo laid into two, {f} {m} Msun, share 0.5, 5 Gyr: energy strays {e:.5f} of the binding with {k} healings; worst miss {re.search('worst (.[^ ;]+)', s)[1]} dex")
if '-v' in sys.argv: print(Q[-1])
sys.path.insert(0, R.OLD); import model as M; a = np.load(X + 'grh3/runs/c_canonical_XCOP_0.4_main.npz'); M.lib = C.CDLL(R.EXT + '/shell.so'); M.lib.grh_set.argtypes = [C.c_double] + [C.c_int] * 3; M.lib.grh_set(.0752, 0, 1, 1); M.lib.heal_set.argtypes = [C.c_int, C.c_int, C.c_double]; M.lib.heal_set(0, 1, .5); c = M.cluster('XCOP', 'canonical', .4, **{**M.SETTING, 'law': 3}); x = float(np.abs(c[0] / a['K'] - 1).max()); say(x < 1e-9, f"1. the same in the cluster program, stored GRH3 cluster (X-COP like, canonical, 0.4): largest difference of the cold pull {x:.1e}")
out.append(f'KNOWN ANSWERS: {bad} FAIL'); print(out[-1]); open(R.HERE + '/grh5_known.out', 'w').write('\n'.join(out + ['GRH5; information only; adopts nothing; changes no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled']) + '\n')
