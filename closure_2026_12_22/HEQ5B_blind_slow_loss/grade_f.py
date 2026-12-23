"""HEQ5B side F: counts. grade_f.py FILE..."""
import re, sys, collections
R = collections.OrderedDict()
for fn in sys.argv[1:]:
    for s in open(fn):
        t, f, m, tl, h, o = s.rstrip('\n').split('|'); d = dict(re.findall(r'(\S+?)=(\S+)', o)) if o.startswith('RUN') else None
        R.setdefault((t, f, float(tl), float(m)), []).append((h, d))
med = lambda v: sorted(v)[len(v) // 2]
for f in ('can', 'alt'):
    for k in sorted(k for k in R if k[1] == f):
        v = [d for h, d in R[k]]; ok = [d for d in v if d]; lm = [[float(x) for x in d['lm'].split(',')] for d in ok]
        far = [max((abs(x) for x, r in zip(l, (8, 4, 2, 1)) if float(d['R']) / r >= 2)) for l, d in zip(lm, ok)]; g = lambda q: med([float(d[q]) for d in ok])
        print('%-8s %s tau %-5g Mb %.0e | on the law %2d of %d, 10 per cent %2d | median log10 pull/law %s, worst %.3f | swing %.3f | charge beyond R/Mb %.1f | cold share inside R %.2f | lost/SN %.2f (sideways %.2f)' % (k[0], f, k[2], k[3], sum(d['OK'] == '1' for d in ok), len(v), sum(d['OK10'] == '1' for d in ok), ' '.join('%+.3f' % med([l[i] for l in lm]) for i in range(4)), max(far), g('swing'), g('out'), g('cold'), g('eSN'), g('eSNside')))
