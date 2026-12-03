"""Four held-out simulation seeds for the weaker exchange configuration."""
import textwrap
from pathlib import Path
import track,trade

def cases():
    for name,cfg in trade.cases():
        if cfg['sigma']!=-30 or cfg['field']!=-3: continue
        for n in (199,211,373,541):
            yield name.replace('_n51_','_n%d_'%n),dict(cfg,seed=n)

if __name__=='__main__':
    script=Path(track.__file__).read_text().split("if __name__=='__main__':")[1]
    exec(textwrap.dedent(script),dict(vars(track),cases=cases))
