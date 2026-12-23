"""GWP11B: energy that stays in the pools at the end, clusters. python3 -B pools.py -> pools.out"""
import glob
from model import *
out = open('pools.out', 'w')
for fn in sorted(glob.glob(EXT + '/f_*.npz')):
    if 'ctrl' in fn or 'noloss' in fn: continue
    d = np.load(fn); e = d['eng'][-1]; r, v, L, m = d['r'], d['v'], d['L'], d['m']; q = r < 2000
    s = f'{os.path.basename(fn)[:-4]}: lost by calm charge {e[4]:.3g}, of it still in pools {e[3] / max(e[4], 1e-9):.2f}, thrown off {d["led"][5] / max(e[4], 1e-9):.2f}; energy of motion inside 2 Mpc {(.5 * m * (v * v + (L / r) ** 2))[q].sum():.3g}; share of cold charge inside 1 Mpc moving faster than root 3 s_c {(m * ((v * v + (L / r) ** 2) > 2 * 0 + 3 * (SET["own"]("alt" if "alt" in fn else "canonical") * VK) ** 2))[r < 1000].sum() / m[r < 1000].sum():.2f}'
    print(s); out.write(s + '\n')
