"""L of LINE_SMOOTH.md, program one: ../real/light_real.py as it stands on the runs of runs_smooth.py. python3 -W ignore -B light_smooth.py canonical | alt"""
import pathlib
P_ = pathlib.Path(__file__).resolve().parent; q_ = P_.parent / 'real' / 'light_real.py'; s_ = q_.read_text()
def R_(a, b, n=1):
    global s_
    assert s_.count(a) == n, (s_.count(a), a); s_ = s_.replace(a, b)
R_("RUN = {q.stem[10:]: dict(np.load(q)) for q in LS.glob('runs_real_*.npz') if q.stem != 'runs_real_heavy'", "RUN = {q.stem[12:]: dict(np.load(q)) for q in LS.glob('runs_smooth_*.npz') if q.stem not in ('runs_smooth_heavy', 'runs_smooth_draw1', 'runs_smooth_draw2')"); R_("f'more_real_{n_}.npz'", "f'more_smooth_{n_}.npz'")
i, j = s_.index("VOTE = {'gal"), s_.index("; BES = {"); s_ = s_[:i] + "VOTE = {'step 0.2 lower': 'lower', 'step 0.2 higher': 'higher', 'step half as wide': 'half', 'twice the clock shells': 'fine', 'three times the cold shells': 'grain'}" + s_[j:]
i = s_.index("BES = {"); j = s_.index('\n', i); s_ = s_[:i] + "BES = {'NO VOTE: cold pull first (the wall)': 'wall'}" + s_[j:]
__file__ = str(q_)
if __name__ == '__main__': exec(compile(s_, 'light_smooth', 'exec'))
