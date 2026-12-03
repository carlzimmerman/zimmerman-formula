"""Use the same scoring rules as judge.py and keep the seed in the key."""
import inspect
import json
import sys
from pathlib import Path
import judge

def run():
    src=inspect.getsource(judge.evaluate)
    for old,new,n in [
            ('"track","trade"','"track","trade","replicate"',2),
            ("c['grid'])","c['grid'],c['seed'])",1),
            ('len(tracks)==36','len(tracks)==68',1),
            ('eta,grid=label','eta,grid,seed=label',1),
            ("100,2,'base']","100,2,'base',51]",1)]:
        assert src.count(old)==n
        src=src.replace(old,new)
    env=vars(judge).copy()
    exec(compile(src,'seed-indexed scoring','exec'),env)
    rows=env['evaluate']()[0]
    ref=json.loads((judge.HERE/'joint/scores.json').read_text())
    # Retain identical scoring, checking all 36 earlier cases before use.
    for prev,now in zip(ref,rows):
        assert list(now['case'][:-1])==prev['case'] and now['case'][-1]==51
        for tag in ('own','fixed'):
            assert now[tag]==prev[tag]
    return rows[36:]

if __name__=='__main__':
    (Path(sys.argv[1])/'scores.json').write_text(json.dumps(run(),indent=2,allow_nan=False)+'\n')
