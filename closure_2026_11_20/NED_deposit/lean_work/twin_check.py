#!/usr/bin/env python3
"""Check that every theorem of each twin has an error line inside its own line range, and that the certificate
compiles clean. Usage: twin_check.py <lane_dir/LANE> <certificate output> <twin output>"""
import re, sys
stem, cout, mout = sys.argv[1:4]
def ranges(path):
    L = open(path).read().splitlines()
    starts = [(i + 1, re.match(r"theorem (\S+)", l).group(1)) for i, l in enumerate(L) if l.startswith("theorem ")]
    out = []
    for k, (s, n) in enumerate(starts):
        e = starts[k + 1][0] - 1 if k + 1 < len(starts) else len(L)
        out.append((n, s, e))
    return out
c = open(cout).read().strip().splitlines()
clean = c[-1].strip() == "exit 0" and "error" not in "\n".join(c).lower() and "sorry" not in "\n".join(c)
errs = [int(m.group(1)) for m in re.finditer(r"_MUTATE\.lean:(\d+):\d+: error", open(mout).read())]
rg = ranges(stem + "_MUTATE.lean")
bad = [n for n, s, e in rg if not any(s <= x <= e for x in errs)]
print(f"{stem}: certificate {len(ranges(stem + '.lean'))} theorems, {'clean exit 0' if clean else 'NOT CLEAN'}; twin {len(rg)} theorems, "
      f"{len(rg) - len(bad)} fail{'' if not bad else ' -- SURVIVING MUTANTS: ' + ', '.join(bad)}; twin exit {open(mout).read().strip().splitlines()[-1]}")
sys.exit(0 if clean and not bad else 1)
