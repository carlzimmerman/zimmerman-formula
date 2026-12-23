import re, collections
R = collections.defaultdict(list)
for s in open('heq4b_runs.txt'):
    t, f, m, l, h, o = s.rstrip('\n').split('|')
    d = dict(re.findall(r'(\S+?)=(\S+)', o)) if o.startswith('RUN') else None
    R[t, f, l, m].append((h, d))
med = lambda v: sorted(v)[len(v) // 2] if v else float('nan')
def word(ns, good, bad, mid):
    if len(ns) < 3: return '-'
    if all(n >= 10 for n in ns): return good
    if sum(n < 6 for n in ns) >= 2: return bad
    return mid
tags = []
for k in R:
    if k[0] not in tags: tags.append(k[0])
for t in tags:
    print('==', t)
    for f in ('can', 'alt'):
        for l in ('RISING', 'HUBBLE', 'FIXED', 'ZERO'):
            nf, nb, ns, ns2 = [], [], [], []
            for m in ('1e9', '1e10', '1e11'):
                if (t, f, l, m) not in R: continue
                v = [d for h, d in R[t, f, l, m]]; ok = [d for d in v if d]
                F = [d['F'] == '1' for d in ok]; L = [d['L'] == '1' for d in ok]
                nf.append(sum(F)); nb.append(sum(a and b for a, b in zip(F, L)))
                ns.append(sum(d['SET'] == '1' for d in ok)); ns2.append(sum(d['SETsd'] == '1' for d in ok))
                g = lambda k: [float(d[k]) for d in ok]
                lm = [[float(x) for x in d['lm'].split(',')] for d in ok]
                print(f, l, m, 'n', len(ok), 'forms', nf[-1], 'law', sum(L), 'both', nb[-1], '| settles', ns[-1], 'sd', ns2[-1],
                      '| A %.2f..%.2f' % (min(g('A')), max(g('A'))), 'worst dev %.3f..%.3f' % (min(g('worst')), max(g('worst'))),
                      'out/Mb %.1f..%.1f' % (min(g('restout')), max(g('restout'))), 'to R x %.2f..%.2f' % (min(g('Rout')), max(g('Rout'))),
                      'e km2/s2 med %.0f' % med(g('e')), 'over SN %.2f..%.2f' % (min(g('eSN')), max(g('eSN'))),
                      'med log pull/law', [round(med([x[i] for x in lm]), 3) for i in range(4)])
            if len(nf) == 3:
                if t[0] == 'M': print('   WORD', f, l, word(ns, 'SETTLES BY ITSELF', 'DOES NOT SETTLE', 'SETTLES SOMETIMES'), ns)
                else:
                    w = 'FORMS BY ITSELF' if all(n >= 10 for n in nb) else 'DOES NOT FORM' if sum(n < 6 for n in nf) >= 2 else 'FORMS, BUT NOT ALWAYS'
                    print('   WORD', f, l, w, nb)
