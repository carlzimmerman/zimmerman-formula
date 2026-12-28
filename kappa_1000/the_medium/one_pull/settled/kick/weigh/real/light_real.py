"""L of LINE_REAL.md, program one: ../light_weigh.py as it stands on the runs of runs_real.py. Masses a row leaves out (9, 9.25, 9.75, 11.75) are filled from the next one, radii as mass^(1/3). python3 -W ignore -B light_real.py canonical | alt [<rows>]"""
import pathlib, sys
HR = pathlib.Path(__file__).resolve().parent; p = HR.parent / 'light_weigh.py'; t = p.read_text()
def S_(a, b):
    global t
    assert t.count(a) == 1, (t.count(a), a); t = t.replace(a, b)
i, j = t.index("RUN = {q.stem[5:]: dict(np.load(q)) for q in LS.glob('runs_*.npz') if"), t.index("; RUN = {n: q for n, q in RUN.items() if any("); t = t[:i] + "RUN = {q.stem[10:]: dict(np.load(q)) for q in LS.glob('runs_real_*.npz') if q.stem != 'runs_real_heavy' and '.' not in q.stem}" + t[j:]; S_("f'more_{n_}.npz'", "f'more_real_{n_}.npz'")
i, j = t.index("VOTE = {"), t.index("V_ = {'': dict(run='main', own=True)"); VOTE = {'galaxies 1.6 times as wide': 'wide', 'galaxies 1.6 times as small': 'small', 'hot gas at half the radius': 'near', 'hot gas at twice the radius': 'far', 'old way of shells meeting': 'carry', 'reading half as wide': 'narrow', 'reading twice as wide': 'broad', 'step 12.75 to 13.25': 'before', 'kick 250 km/s': 'v250', 'kick 350 km/s': 'v350', 'gathered near z = 4': 'early', 'gathered near z = 1': 'late', 'twice the clock shells': 'fine'}; BES = {'NO VOTE: without the push': 'nopush', "NO VOTE: no such switch (the kick's clock)": 'off', 'NO VOTE: four times finer steps for matter': 'steps', 'NO VOTE: reading half as wide, finer steps': 'narrow_steps'}
t = t[:i] + f'VOTE = {VOTE!r}; BESIDE = {BES!r}\n' + t[j:]; i = t.index(", \"NO VOTE: as the kick's page weighs it"); j = t.index("}\n", i); t = t[:i] + t[j:]
__file__ = str(p)
if __name__ == '__main__': exec(compile(t, 'light_weigh', 'exec'))
