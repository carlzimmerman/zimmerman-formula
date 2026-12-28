"""The rows that move the step, for the tests that do not need runs of galaxies: N, W, E and T. python3 -W ignore rows_rest.py <one|two|free|wall|heavy> <main|lower|higher|half> [canonical|alt]
The programs themselves, with only the two ends of the step replaced; 'main' must give their own printed numbers back. Galaxies in clusters need no new run: all mass inside a galaxy's surface is under 10^11.8 Msun, all outside over 10^14.5 (not_the_old_clock.out), so the step is never touched (its ends move by at most 0.2).
free: program one's l = 1 waves with the mean pull on the matter inside taken off, as the rule asks and bunch_one.py does not (no vote)."""
import pathlib, sys
H = pathlib.Path(__file__).resolve().parent; test, row, *f = sys.argv[1:]; LO, HI = {'main': (12.32, 12.72), 'lower': (12.12, 12.52), 'higher': (12.52, 12.92), 'half': (12.42, 12.62)}[row]; NEW = f'{LO}, {HI}'
def load(name, swaps):
    t = (H / name).read_text()
    for a, b, n in swaps: assert t.count(a) == n, (name, a, t.count(a)); t = t.replace(a, b)
    return t
def run(t, name, argv, main='__main__'): sys.argv = [name, *argv]; g = {'__name__': main, '__file__': str(H / name)}; exec(compile(t, name, 'exec'), g); return g
one = load('bunch_one.py', [("step(lM['new'], 12.32, 12.72)", f"step(lM['new'], {NEW})", 1), ("step(lM, 12.32, 12.72)", f"step(lM, {NEW})", 1), ("for how in ('old', 'across', 'whole'):", "for how in ('whole',):", 1)])
print(f'## {test}, row {row}: on below 10^{LO}, off above 10^{HI}', flush=True)
if test == 'one': run(one, 'bunch_one.py', f)
if test == 'two': run(load('bunch_two.py', [("B.step(np.log(m), 12.32, 12.72)", f"B.step(np.log(m), {NEW})", 1), ("B.step(lM, 12.32, 12.72)", f"B.step(lM, {NEW})", 1), ("('old', 'across', 'whole')", "('whole',)", 1)]), 'bunch_two.py', f)
if test == 'wall': run(load('wall_by_hand.py', [('LO, HI = 12.32, 12.72', f'LO, HI = {NEW}', 1)]), 'wall_by_hand.py', [])
if test == 'heavy': run(load('heavies_smooth.py', [('LO, HI = 12.32, 12.72; PUSH', f'LO, HI = {NEW}; PUSH', 1), ('"LO, HI = 12.32, 12.72")', f'"LO, HI = {NEW}")', 1)]), 'heavies_smooth.py', [f'smooth_{row}', 'smooth_heavy'])
if test == 'free':
    import types; g = run(one, 'bunch_one.py', f, 'bunch_one'); B = types.ModuleType('bunch_one'); B.__dict__.update(g); B.A0 = {k: v for k, v in B.A0.items() if k in f}; sys.modules['bunch_one'] = B; run((H / 'bunch_free.py').read_text(), 'bunch_free.py', [])
