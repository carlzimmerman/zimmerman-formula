"""Count what the workers found. Written before any of their files was opened.
Usage: python3 -B count.py first <key.json> [folder for the second sheets]   known answers, counts, luck; deals the second look
       python3 -B count.py second <key.json>                                 compares the second look (written after the first count)"""
import collections, csv, glob, json, os, random, re, sys
from check_pack import has_x, numbers, problems, value
here = os.path.dirname(os.path.abspath(__file__))
LOW, HIGH, ALT = 0.29, 0.83, 1.21
KNOWN = {'FOUND-076': ('FREE', []), 'OPT-023': ('FREE', []), 'SELF-039': ('FREE', []), 'ELAST-074': ('MISS, then FREE', [8.7]),
         'OWN-066': ('MISS', [14.6, 6.4, 3.3]), 'QGRAV-077': ('MISS', [10.0]), 'GAUGE-002': ('FREE', []), 'OWN-079': ('MISS, then DEAD', [4.8]),
         'ELAST-070': ('DEAD', []), 'GEOM-089': ('DEAD', []), 'GRAV-061': ('DEAD', []), 'QGRAV-068': ('DEAD', []),
         'COSMO-069': ('DEAD', []), 'GLOBAL-076': ('DEAD', []), 'OWN-004': ('DEAD', []), 'OWN-053': ('DEAD', [])}
OUTSIDE = 'FOUND-076 OPT-023 SELF-039 ELAST-074 OWN-066 QGRAV-077'.split()
SOUND = OUTSIDE + ['GAUGE-002']
KINDS = {'A': 'empty space does not do what the row needs', 'B': 'does not last while space grows', 'C': 'nothing forbids an added constant',
         'D': 'true for every a0', 'E': 'wrong sign, or bends the law the wrong way', 'F': 'the scale drops out, or depends on a body',
         'G': 'the theorem or formula is false or does not apply', 'H': 'hopeless in size', 'I': 'gives another law of galaxies', 'J': 'something else'}
key = json.load(open(sys.argv[2]))
allrows = {r['id']: r for r in csv.DictReader(open(os.path.join(here, '..', 'all_rows.csv')))}

def load(pattern):
    out = {}
    for f in sorted(glob.glob(os.path.join(here, pattern))):
        for l in open(f):
            if l.strip():
                r = json.loads(l)
                assert not problems(r), (f, r['no'], problems(r))
                out.setdefault(r['no'], []).append(r)
    return out

def word(r):
    """MISS or CANDIDATE is said here and not by the workers."""
    if r['word'] != 'NUMBER': return r['word']
    k = value(r['formula'])
    return 'CANDIDATE' if LOW <= k <= HIGH or LOW <= k / ALT <= HIGH else 'MISS'

def single(r):
    return value(r['formula']) if r['formula'] and not has_x(r['formula']) else None

def readings(r):
    v = [single(r)] + [value(f) for f, _ in r['others'] if not has_x(f)]
    return [a for a in v if a is not None]

inwin = lambda k: LOW <= k <= HIGH
g = lambda a: '%.3g' % a
pct = lambda a, b: f'{a} of {b} ({100 * a / max(b, 1):.0f} per cent)'
first = {n: v[0] for n, v in load('packs/P*.jsonl').items()}
assert set(first) == set(key), 'rows missing'
of = {i: n for n, i in key.items()}
rows = {i: first[of[i]] for i in key.values()}
own = [i for i in rows if i not in OUTSIDE]
assert len(own) == 569

if sys.argv[1] == 'first':
    print('1. Rows with a known outcome (on record | now | its numbers now)')
    for i, (w, nums) in KNOWN.items():
        print(f"   {i}: {w} {nums or ''} | {word(rows[i])} | {[g(a) for a in readings(rows[i])]}")
    alive = sum(word(rows[i]) != 'DEAD' for i in SOUND)
    near = sum(any(abs(a / b - 1) <= 0.1 for a in readings(rows[i]) for b in KNOWN[i][1]) for i in ('ELAST-074', 'OWN-066', 'QGRAV-077'))
    print(f'   not DEAD: {alive} of 7 (asked: 4). A number on record met: {near} of 3 (asked: 2). The check is', 'PASSED' if alive >= 4 and near >= 2 else 'NOT PASSED')
    dead = [i for i, (w, _) in KNOWN.items() if w == 'DEAD']
    print(f"   known DEAD that come back DEAD: {sum(word(rows[i]) == 'DEAD' for i in dead)} of {len(dead)}")

    print('2. The 569, first working')
    C = collections.Counter(word(rows[i]) for i in own)
    for w, n in C.most_common(): print('  ', w, pct(n, 569))
    print('   by field:')
    fields = list(dict.fromkeys(allrows[i]['field'] for i in own))
    for f in fields:
        c = collections.Counter(word(rows[i]) for i in own if allrows[i]['field'] == f)
        print('     ', f, dict(c))
    D = [i for i in own if word(rows[i]) == 'DEAD']
    print('   what kills the DEAD ones:')
    for k, n in collections.Counter(rows[i]['kind'] for i in D).most_common(): print('     ', k, KINDS[k], n)
    print('   dead only because of how the push works in the calm-charge form:', pct(sum(rows[i]['theory_only'] for i in D), len(D)))
    print('   large pure numbers:', dict(collections.Counter(rows[i]['large'] for i in own)))

    print('3. Numbers of the first readings')
    v = sorted((single(rows[i]), i) for i in own if single(rows[i]) is not None and single(rows[i]) > 0)
    print('   with a number and nothing free in it:', len(v), '; with a free quantity:', sum(has_x(rows[i]['formula']) for i in own), '; none:', sum(not rows[i]['formula'] for i in own))
    w3 = (HIGH / LOW)
    count = lambda a, b: sum(a <= k < b for k, _ in v)
    below, mid, above = count(LOW / w3, LOW), sum(inwin(k) for k, _ in v), count(HIGH * 1.0000001, HIGH * w3)
    m = (below + above) / 2
    print(f'   window below {below}, window {mid}, window above {above}; mean of the neighbours {m}; excess asked: more than {m + 2 * m ** 0.5:.1f};', 'EXCESS' if mid > m + 2 * m ** 0.5 else 'no excess')
    print('   on alt:', sum(inwin(k / ALT) for k, _ in v), 'in the window')
    if v: print('   smallest, middle, largest:', g(v[0][0]), g(v[len(v) // 2][0]), g(v[-1][0]))
    edges = [0, 0.01, 0.03, 0.1, 0.29, 0.83, 2.38, 6.8, 20, 60, 1e9]
    print('   ' + ', '.join(f'{a}-{b}: {count(a, b)}' for a, b in zip(edges, edges[1:])))
    print('   in the window:')
    for k, i in v:
        if inwin(k) or inwin(k / ALT): print(f"     {i} {allrows[i]['title']}: {k:.3f} / {k / ALT:.3f}, {word(rows[i])} {rows[i]['kind']}")
    some = sum(any(inwin(a) for a in readings(rows[i])) or (has_x(rows[i]['formula']) and bool(rows[i]['x_range'])
               and min(numbers(rows[i]['formula'], rows[i]['x_range'])) <= HIGH and max(numbers(rows[i]['formula'], rows[i]['x_range'])) >= LOW) for i in own)
    print('   some reading or some choice in the window:', pct(some, 569))

    cand = [i for i in own if word(rows[i]) == 'CANDIDATE']
    opened = [i for i in own if word(rows[i]) == 'OPEN']
    print('4. Second look. CANDIDATE:', cand, '; OPEN:', opened)
    if len(opened) > 20: opened = sorted(random.Random(20261226).sample(sorted(opened), 20))
    rest = sorted(i for i in own if i not in cand and i not in opened and i not in KNOWN)
    lot = random.Random(20261227).sample(rest, 75)
    mine = sorted(random.Random(20261228).sample(rest, 30))
    print('   by lot for the one who runs this:', mine)
    if len(sys.argv) > 3:
        out, blocks = sys.argv[3], {}
        for f in glob.glob(os.path.join(here, 'sheets', 'P*.txt')):
            for b in re.split(r'\n\n(?=T\d{3}\n)', open(f).read().strip()): blocks[b.split('\n', 1)[0]] = b
        rng = random.Random(20261229)
        parts = {f'Q{j + 1}': lot[25 * j:25 * j + 25] for j in range(3)}
        for j, i in enumerate(cand): parts[f'Q{j % 3 + 1}'].append(i); parts[f'Q{(j + 1) % 3 + 1}'].append(i)
        for q, ids in parts.items():
            rng.shuffle(ids)
            open(os.path.join(out, q + '.txt'), 'w').write('\n\n'.join(blocks[of[i]] for i in ids) + '\n')
        for j in range(0, len(opened), 5):
            open(os.path.join(out, f'R{j // 5 + 1}.txt'), 'w').write('\n\n'.join(blocks[of[i]] for i in opened[j:j + 5]) + '\n')
        print('   sheets written:', {q: len(v) for q, v in parts.items()}, len(opened), 'open ones')

if sys.argv[1] == 'second':
    key2 = json.load(open(os.path.join(here, 'second', 'key_second.json')))
    window = ['OPT-049', 'QGRAV-031', 'QMAT-078', 'QMAT-076']
    second = [(key2[n], q) for n, v in load('second/P*.jsonl').items() for q in v]
    assert len(second) == 83
    lot = [(i, q) for i, q in second if i not in window]
    same = lambda i, q: word(rows[i]) == word(q)
    pick = random.Random(20261227).sample(sorted(i for i in own if i not in KNOWN), 75)          # no CANDIDATE and no OPEN came, so this is the lot of the first count
    lot = [(i, q) for i, q in second if i in pick] 
    once = {}
    for i, q in lot: once.setdefault(i, q)
    print('1. The 75 drawn by lot')
    print('   same word:', pct(sum(same(i, q) for i, q in once.items()), len(once)))
    print('   first | second:', dict(collections.Counter((word(rows[i]), word(q)) for i, q in once.items())))
    dd = [(i, q) for i, q in once.items() if word(rows[i]) == word(q) == 'DEAD']
    print('   both DEAD:', len(dd), '; for the same kind of reason:', sum(rows[i]['kind'] == q['kind'] for i, q in dd))
    both = [(i, single(rows[i]), single(q)) for i, q in once.items() if single(rows[i]) and single(q)]
    near = [i for i, a, b in both if abs(a / b - 1) < 0.02]
    met = [i for i, a, b in both if any(abs(x / y - 1) < 0.02 for x in readings(rows[i]) for y in readings(once[i]) if y)]
    print('   both give a first number with nothing free:', len(both), '; the same within 2 per cent:', len(near), '; the same if other readings count:', len(met))
    for i, a, b in both: print('     ', i, g(a), g(b))
    print('   changed:')
    for i, q in once.items():
        if not same(i, q): print('     ', i, allrows[i]['title'], ':', word(rows[i]), '->', word(q), '|', q['false_step'] or q['carries'])
    print('2. The four rows in the window, two more workers each')
    for i in window:
        print('  ', i, allrows[i]['title'], '| first', word(rows[i]), [g(a) for a in readings(rows[i])])
        for j, q in second:
            if j == i: print('      then', word(q), q['kind'], [g(a) for a in readings(q)], q['formula'], '|', q['false_step'] or q['carries'])
    v = [(single(q), i) for i, q in second if single(q)]
    print('3. All second first-readings with nothing free:', len(v), '; in the window:', [(i, g(k)) for k, i in v if inwin(k) or inwin(k / ALT)])
