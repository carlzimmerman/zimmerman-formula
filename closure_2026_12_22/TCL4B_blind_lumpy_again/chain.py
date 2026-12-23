"""TCL4 blind: the order of the runs. nice python3 -B chain.py SEED: coarse runs (if missing), full control, the page's line for a seed, and only then the runs with a push."""
from lib import *
import subprocess
sd = int(sys.argv[1]); go = lambda *a: subprocess.run([sys.executable, '-W', 'ignore', '-B', os.path.join(ME, 'run.py'), str(sd), *a], check=True)
have = lambda t: os.path.exists(os.path.join(DATA, f's{sd}_{t}.npz'))
for c in ('ctrl', 'canonical_0'):
    if not have(c + '_coarse'): go(c, 'coarse')
nA = len(RALL)
def full(c):
    for w in (0, 1, 2):
        t = f'{c}_full' + (f'_w{w}' if w else '')
        if not have(t): go(c, 'full', str(w))
        o = np.load(os.path.join(DATA, f's{sd}_{t}.npz'))['o']
        if o[-1, 4 + 4 * nA] < .02: break
    return o
o = full('ctrl'); k = [float(np.log((o[-41:, 2] * f / nb.Klaw(o[-41:, 2 + nA] * f)).mean())) for f in (G / (a * 1e4) for a in A0.values())]; b = o[-1, 1 + 4 * nA] / MT
ok = min(k) >= 1 and .6 <= b <= 1.6 and o[-1, 4 + 4 * nA] < .02; s = f"seed {sd}: control k_run at 100 kpc {k[0]:.3f} canonical, {k[1]:.3f} alt, body {b:.3f} M_t: {'COUNTS' if ok else 'DOES NOT COUNT, next seed'} (decided {time.strftime('%H:%M')}, before any full run with a push of this seed)"
print(s, flush=True); open(os.path.join(ME, 'run.out'), 'a').write(s + '\n')
if ok:
    for c in ('canonical_2', 'alt_2', 'canonical_0'): full(c)
# TCL4B; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled
