"""H2, second half: patches that never turn round, with the measured galaxies' settings. python3 -W ignore webs_real.py > webs.out"""
import pathlib, sys
sys.argv = ['x']; p = pathlib.Path(__file__).resolve().parent / 'runs_real.py'; __file__ = str(p); exec(compile((_t := p.read_text())[:_t.index("if __name__ == '__main__':")], str(p), 'exec')); J = [(f, 1e11, z, {}) for f in A0 for z in (-.5, -.35)]
for j, d in zip(J, many(J)): print(f'[{j[0]}] a patch that never turns round ({j[2]}): ' + (f'STOPS {d["END"]}' if d['END'] else f'greatest s, q under 3 times the mean {d["HOT"][4]:.4f}, {d["S5"][4]:.4f} (line 0.01)'), flush=True)
