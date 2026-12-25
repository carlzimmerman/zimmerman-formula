"""The figures on the front page, from outcomes.csv and the workers' files. Usage: python3 -B numbers.py (after build.py)"""
import collections, csv, glob, json, os
from check_pack import has_x, numbers, value
here = os.path.dirname(os.path.abspath(__file__))
LOW, HIGH, ALT = 0.29, 0.83, 1.21
rows = [r for r in csv.DictReader(open(os.path.join(here, 'outcomes.csv'))) if not r['from_outside_the_569']]
key = json.load(open(os.path.join(here, 'key.json')))
full = {}
for f in glob.glob(os.path.join(here, 'packs', 'P*.jsonl')):
    for l in open(f):
        if l.strip():
            r = json.loads(l)
            full[key[r['no']]] = r
C = collections.Counter(r['word'] for r in rows)
print(len(rows), 'rows:', dict(C))
dead = [r for r in rows if r['word'] == 'DEAD']
print('what breaks them:', dict(collections.Counter(r['kind'] for r in dead).most_common()))
print('dead only in the calm-charge picture:', sum(r['theory_only'] == 'True' for r in dead))
hang = [r for r in rows if r['formula'] and has_x(r['formula'])]
print('hang on a free quantity:', len(hang), '; of these DEAD:', sum(r['word'] == 'DEAD' for r in hang), '; no number at all:', sum(not r['formula'] for r in rows))
v = sorted((float(value(r['formula'])), r['id'], r['title'], r['word']) for r in rows if r['formula'] and not has_x(r['formula']))
print('a definite first number:', len(v), '; of these zero:', sum(k == 0 for k, *_ in v))
v = [t for t in v if t[0] > 0]
print('  all of these DEAD:', all(t[3] == 'DEAD' for t in v))
print('  middle', '%.3g' % v[len(v) // 2][0], '; at 0.5 or below:', sum(t[0] <= 0.5 for t in v), '; 0.83 or below:', sum(t[0] <= HIGH for t in v), '; between 1.2 and 12:', sum(1.2 <= t[0] <= 12 for t in v), 'of', len(v))
print('  smallest six:', [(t[1], '%.3g' % t[0]) for t in v[:6]])
common = collections.Counter('%.3g' % t[0] for t in v).most_common(8)
print('  most common values:', common)
print('  s = 1 (sqrt(4 pi) = 3.54) and q = 1 (sqrt(8 pi/3) = 2.89) together:', sum(abs(t[0] / a - 1) < 1e-6 for t in v for a in (3.5449077, 2.8944050)))
print('  within 5 per cent of 1/2 on canonical:', [t[1] for t in v if abs(t[0] / 0.5 - 1) <= 0.05], '; on alt:', [t[1] for t in v if abs(t[0] / ALT / 0.5 - 1) <= 0.05])
L = collections.Counter(r['large'] for r in rows)
print('large pure numbers:', dict(L))
come = [(value(r['formula']), r['id'], r['title']) for r in rows if r['large'] == 'comes in' and r['formula'] and not has_x(r['formula'])]
print('  come in and give a definite number:', len(come), '; of these below 2.89 (so that the number makes kappa smaller):', [(i, '%.3g' % k) for k, i, _ in come if k < 2.89])
def inside(r):
    f = full[r['id']]
    hit = lambda a: LOW <= a <= HIGH
    out = [value(o[0]) for o in f['others'] if not has_x(o[0])]
    if f['formula'] and not has_x(f['formula']): out.append(value(f['formula']))
    if any(hit(a) for a in out): return True
    if f['formula'] and has_x(f['formula']) and f['x_range']:
        a = numbers(f['formula'], f['x_range'])
        return min(a) <= HIGH and max(a) >= LOW
    return False
print('some reading or some choice in its natural range in the window (canonical):', sum(inside(r) for r in rows))
print('FREE:', [(r['number'], r['id'], r['title']) for r in rows if r['word'] == 'FREE'])
print('worked out by', dict(collections.Counter(r['how'] for r in rows)))
print('Adopts nothing. kappa = 1/2 FITTED; not theory closed.')
