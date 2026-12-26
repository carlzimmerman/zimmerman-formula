"""Beside LINE_KICK.md, no vote: which kick leaves which lump with the law everywhere inside its zone, and which with none of it. Program one, canonical, 140 clock shells, cold share 5.41. python3 window.py [early: all gathered near z = 4] <log10 ordinary mass> ...  -> smallest kick with no gap, largest kick with the law nowhere past 30 kpc (bisection, to 5 per cent)"""
import pathlib, sys
import numpy as np
H = pathlib.Path(__file__).resolve().parent; a = [x for x in sys.argv[1:] if x != 'early']; EARLY = 'early' in sys.argv; sys.argv = ['x']; t = (H / 'runs_kick.py').read_text(); exec(compile(t[:t.index("if __name__ == '__main__':\n    {'scan'")], str(H / 'runs_kick.py'), 'exec'))
def bis(x, good, lo, hi):
    while hi / lo > 1.05:
        m = (lo * hi)**.5; d = go(('canonical', 10**x, 5.41, 4. if EARLY else float(np.interp(x, [9, 10, 11, 12, 13, 14.5], [2.5, 2, 2, 1.5, 1., .5])), 200, 140, 0, m, 1))[1]
        if good(d): hi = m
        else: lo = m
    return hi
some = lambda d: .2 in d['E'] and d['E'][.2][1] > 30
def job(x):
    s = (150 + 150 * EARLY) * 10**((x - 11) / 3); f = lambda d, x=x: .2 in d['E'] and d['E'][.2][1] < 1.01 * d['E'][.2][0] and d['E'][.2][0] > 12 * 10**((x - 9) / 3); return x, bis(x, f, s / 4, 3 * s), bis(x, some, s / 16, 3 * s)
if __name__ == '__main__':
    with ThreadPoolExecutor(6) as ex:
        for x, p, q in ex.map(job, map(float, a)): print(f'1e{x:g} Msun of ordinary matter{", gathered near z = 4" if EARLY else ""}: no gap from v_k {p:.0f} km/s on; law nowhere past 30 kpc below {q:.0f} km/s', flush=True)
