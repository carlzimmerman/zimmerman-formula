"""GWP3B known answers. python3 known.py -> known.out ; exit 1 when the sabotage is caught and the rest passes, 2 otherwise"""
import re, subprocess, sys
# (a) here compares the fast compiled programs; strict.py compares the two sources in exact arithmetic
from model import *
from score import hist, word, name
out = open(os.path.join(HERE, 'known.out'), 'w'); bad = 0
def say(x): print(x); out.write(x + '\n')
def ck(ok, x): global bad; bad += not ok; say(('PASS ' if ok else 'FAIL ') + x)
OLD = os.path.join(EXT, '..', 'gwp2b')
for f in A0:
    for k in KIND:
        a, b = np.load(name('f', k, f, .4, 'old250')), np.load(os.path.join(OLD, f'f_vote_{k}_{f}_0.4.npz')); g = max(np.abs(a[q] / b[q] - 1).max() for q in 'Kb')
        ck(g <= 1e-9, f'(a) cluster {k} {f}, history 0.4, fall off, s_c 250, against GWP2B: largest relative gap of K and b {g:.1e}')
H1 = 'mb=1e9 n=2500 rat=20 aa=1 tg=6 tau=2.5 tl=2 sc=250 a0=9.3603e-11'.split(); r = [subprocess.run([os.path.join(d, 'gal')] + H1, capture_output=True, text=True).stdout for d in (EXT, OLD)]
g = lambda s: [float(x) for x in re.search(r'lm=(\S+)', s).group(1).split(',')]; ck(r[0] == r[1], f'(a) galaxy 1e9, fall off, against GWP2B: printed lines {"the same" if r[0] == r[1] else "differ"}, largest gap {max(abs(x - y) for x, y in zip(g(r[0]), g(r[1]))):.4f} dex')
KM, h0, om = 3.0856776e19, 67.4 / 3.0856776e19, .0224 / .674 ** 2 * 6.41                    # formula in SI, on its own
for s, c in (('own', 2 ** -.5), ('scaled', .3094)):
    for f, a in (('canonical', 9.3603e-11), ('alt', 1.1312e-10)):
        for z, gv in zip((0, 1, 3), [subprocess.run([os.path.join(EXT, 'gal'), 'test=5', 'fall=1', f'sc={SET[s](f):.12g}'], capture_output=True, text=True).stdout.split()[i] for i in (0, 1, 3)]):
            w = c * a / (64.1 * h0 * np.sqrt(om * (1 + z) ** 3 + 1 - om)) / 1e3
            p = P(); p.G, p.OmL, p.H0, p.Om, p.cosmo, p.fall, p.sc = G, OL, H0, Om, 1, 1, SET[s](f) * VK; cv = lib.scz(C.byref(p), C.c_double(age(z))) / VK
            e = max(abs(cv / w - 1), abs(float(gv) / w - 1)); ck(e <= 1e-6, f'(b) {s} {f} z {z}: clusters {cv:.4f}, galaxies {float(gv):.4f}, formula {w:.4f} km/s, gap {e:.1e}')
sab = True
for s in ('own10', 'scaled10'):
    for f in A0: h = hist('c', s, f); w = word(h); sab &= len(h) == 3 and w != 'FITS'; say(f'(c) sabotage {s} {f}: {w}, C at 100 kpc ' + ' / '.join(f'{a[0]:+.2f}' for a, _ in h.values()))
say(f'KNOWN ANSWERS: {bad} FAIL; SABOTAGE ' + ('caught' if sab else 'NOT CAUGHT')); out.close(); sys.exit(1 if sab and not bad else 2)
