"""Beside, no vote: does a shorter reach of the action bunch matter? ../bunch_local.py as it stands, only the reach changed. python3 reach_bunch.py <one|two> <canonical|alt> <reach kpc>"""
import pathlib, sys
p = pathlib.Path(__file__).resolve().parent.parent / 'bunch_local.py'; t = p.read_text(); a = '(5., 200.)'; assert t.count(a) == 1; r = float(sys.argv[3]); sys.argv = sys.argv[:3]; print(f'# reach {r:g} kpc', flush=True); exec(compile(t.replace(a, f'(5., {r})'), str(p), 'exec'), dict(__name__='__main__', __file__=str(p)))
