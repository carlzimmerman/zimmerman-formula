"""Program one for LINE_SMOOTH.md: ../weigh.c with galaxies of measured size, M the mass inside the closed surface (in a round lump: the mass inside r). python3 -W ignore runs_smooth.py <row> [<footing>]
-> _external_data/one_pull_settled_weigh/runs_smooth_<row>.npz, more_smooth_<row>.npz, laid out as ../real/runs_real.py lays them out"""
import pathlib, sys
MY = sys.argv[1:]; p_ = pathlib.Path(__file__).resolve().parent.parent / 'real' / 'runs_real.py'; t_ = p_.read_text(); __file__ = str(p_); sys.argv = ['x', *MY]
def R_(a, b):
    global t_
    assert t_.count(a) == 1, (t_.count(a), a); t_ = t_.replace(a, b)
R_("repr(float(k['seed']))], capture_output\")", "repr(float(k['seed'])), str(k['whole']), str(k['mix'])], capture_output\")"); R_("BASE.update(", "BASE.update(whole=1, mix=1, lo=12.32, hi=12.72, "); R_("f'real_{n}'", "f'smooth_{n}'")
R_("if __name__ == '__main__':", "REAL = dict(main={}, draw1=dict(seed=1), draw2=dict(seed=2), nopush=dict(push=0), wall=dict(mix=0), lower=dict(lo=12.12, hi=12.52), higher=dict(lo=12.52, hi=12.92), half=dict(lo=12.42, hi=12.62), fine=dict(nc=280), grain=dict(seed=0, nd=6000), heavy={})\nif __name__ == '__main__':")
exec(compile(t_, str(p_), 'exec'))
