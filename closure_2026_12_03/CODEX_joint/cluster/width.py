"""Replay forward.py with fixed width: enclosed outfile b0 p width."""
from pathlib import Path
import sys

src = (Path(__file__).parent/"forward.py").read_text()
if sys.argv[1] != "--worker":
    assert sys.argv[1] == "enclosed"
    b0, power, width = map(float, sys.argv[3:])
    src = src.replace(".25 * m**(1./6)", f"{b0} * m**{power}")
    src = src.replace("    x = RG / b", f"    k = 1 + {width}/b\n    x = RG / b")
    src = src.replace("6.5*np.arctan(x/6.5)", "k*np.arctan(x/k)")
    src = src.replace("outside(6.5*b[-1])", "outside(k[-1]*b[-1])")
exec(compile(src, "forward.py", "exec"))
