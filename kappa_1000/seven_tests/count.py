"""Count what the readers found. Written before any mark was seen.
Usage: python3 -B count.py first            known answers, first counts; deals sheets/second_*.txt
       python3 -B count.py final            with the second reading; writes results.csv and picks what is worked
Reads key.json, planted.json, marks_S1..S8.json, second_1..3.json from the folder named in SEVEN_DIR (default: marks/ here)."""
import collections, csv, glob, json, os, random, sys
here = os.path.dirname(os.path.abspath(__file__))
D = os.environ.get('SEVEN_DIR', os.path.join(here, 'marks'))
T = ['1 size', '2 odd power', '3 bending', '4 every a0', '5 field or scale', '6 does it last', '7 where is c']
load = lambda f: json.load(open(os.path.join(D, f)))
key, pl = load('key.json'), {p['id']: p for p in load('planted.json')}
allrows = {r['id']: r for r in csv.DictReader(open(os.path.join(here, '..', 'all_rows.csv')))}
sheets = {}
for j in range(1, 9):
    for block in open(os.path.join(here, 'sheets', f'S{j}.txt')).read().split('\n\n'):
        sheets[block.split('\n', 1)[0].strip()] = (j, block.strip())
assert set(sheets) == set(key)

def check(m, who):
    for n, v in m.items():
        assert n in key and len(v) == 8 and all(x in 'PFUN' and len(x) == 1 for x in v[:7]), (who, n, v)
        assert 'F' not in v[:7] or v[7], (who, n, 'no reason')

def word(v):
    return 'OUT' if 'F' in v[:7] else 'UNSAID' if 'U' in v[:7] else 'CLEAR'

first = {}
for j in range(1, 9):
    m = load(f'marks_S{j}.json')
    check(m, j)
    assert set(m) == {n for n in sheets if sheets[n][0] == j}, j
    first.update(m)
by_program = {n for n in sheets if 'Test 1 is set' in sheets[n][1]}
missed = [n for n in by_program if first[n][0] != 'F']
for n in missed:
    first[n] = ['F'] + first[n][1:7] + [first[n][7] or '1: set by program']
W = {key[n]: word(v) for n, v in first.items()}
of = {i: n for n, i in key.items()}
listed = [i for i in W if i in allrows and allrows[i]['number']]
assert len(listed) == 1000
worked = {f[:-3] for f in os.listdir(os.path.join(here, '..', 'worked')) if f.endswith('.md')}
pct = lambda a, b: f'{a} of {b} ({100 * a / b:.0f} per cent)'

print('1. Known answers')
print('   made-up rows (test it was built to break | word | marks | reason)')
for i in sorted(pl):
    v = first[of[i]]
    print(f"   {i}: {pl[i]['breaks'] or 'none'} | {W[i]} | {' '.join(v[:7])} | {v[7]}")
caught = sum(W[i] == 'OUT' for i in pl if pl[i]['breaks'])
exact = sum(first[of[i]][pl[i]['breaks'] - 1] == 'F' for i in pl if pl[i]['breaks'])
killed = sum(W[i] == 'OUT' for i in pl if not pl[i]['breaks'])
ok = killed <= 1 and caught >= 5
print(f'   broken ones caught {caught} of 7 (on the very test {exact}); sound ones thrown out {killed} of 5. Readers', 'PASS' if ok else 'FAIL', 'their check.')
print('   routes worked through before')
for i in sorted(worked):
    out = open(os.path.join(here, '..', 'worked', i + '.md')).readline().rsplit(':', 1)[1].strip()
    v = first[of[i]]
    print(f"   {i}: worked out {out} | tests {W[i]} | {' '.join(v[:7])} | {v[7]}")

print('2. The 1,000, first reading (test 1 marked F by program where a formula misses; readers had left out', len(missed), 'of', len(by_program), 'such marks)')
C = collections.Counter(W[i] for i in listed)
for w in ('OUT', 'UNSAID', 'CLEAR'):
    print(f'   {w}: {pct(C[w], 1000)}')
print('   test: fails | passes | row does not say | does not apply | fails on this test alone')
for t in range(7):
    c = collections.Counter(first[of[i]][t] for i in listed)
    alone = sum(first[of[i]][t] == 'F' and first[of[i]][:7].count('F') == 1 for i in listed)
    print(f"   {T[t]}: {c['F']} | {c['P']} | {c['U']} | {c['N']} | {alone}")
print('   fails per route:', dict(sorted(collections.Counter(first[of[i]][:7].count('F') for i in listed).items())))
print('   open marks among those left:', dict(sorted(collections.Counter(first[of[i]][:7].count('U') for i in listed if W[i] != 'OUT').items())))
print('   by reader (rows of the 1,000: out, unsaid, clear):')
for j in range(1, 9):
    c = collections.Counter(W[i] for i in listed if sheets[of[i]][0] == j)
    print(f"   reader {j}: {c['OUT']}, {c['UNSAID']}, {c['CLEAR']}")

rng = random.Random(20261224)
sample = sorted(rng.sample(sorted(i for i in listed), 150))
clear = sorted(i for i in W if W[i] == 'CLEAR' and i in allrows)
pile = sorted(set(sample) | set(clear))
rng.shuffle(pile)
if sys.argv[1] == 'first':
    k = 3
    for s in range(k):
        part = pile[s * len(pile) // k:(s + 1) * len(pile) // k]
        open(os.path.join(here, 'sheets', f'second_{s + 1}.txt'), 'w').write('\n\n'.join(sheets[of[i]][1] for i in part) + '\n')
        print(f'   second sheet {s + 1}: {len(part)} rows')
    print('Adopts nothing. kappa = 1/2 FITTED; not theory closed.')
    sys.exit()

second = {}
for f in sorted(glob.glob(os.path.join(D, 'second_*.json'))):
    m = json.load(open(f))
    check(m, f)
    second.update(m)
assert set(second) == {of[i] for i in pile}
for n in by_program & set(second):
    if second[n][0] != 'F':
        second[n] = ['F'] + second[n][1:7] + [second[n][7] or '1: set by program']
W2 = {key[n]: word(v) for n, v in second.items()}
print('3. Second reading')
print('   random 150 (rows: first word; columns: second word OUT, UNSAID, CLEAR)')
for a in ('OUT', 'UNSAID', 'CLEAR'):
    c = collections.Counter(W2[i] for i in sample if W[i] == a)
    print(f"   {a}: {c['OUT']}, {c['UNSAID']}, {c['CLEAR']}")
o1, o2 = [i for i in sample if W[i] == 'OUT'], [i for i in sample if W2[i] == 'OUT']
both = len(set(o1) & set(o2))
print(f'   OUT: first reader {len(o1)}, second {len(o2)}, both {both}; agree in or out on {sum((W[i] == "OUT") == (W2[i] == "OUT") for i in sample)} of 150')
print('   same mark, test by test:', ', '.join(f"{T[t]} {sum(first[of[i]][t] == second[of[i]][t] for i in sample)}" for t in range(7)), 'of 150')
allc = [i for i in listed if W[i] == 'CLEAR']
fin = [i for i in allc if W2[i] == 'CLEAR']
print(f"   CLEAR for the first reader {len(allc)}; second reader: clear {len(fin)}, unsaid {sum(W2[i] == 'UNSAID' for i in allc)}, out {sum(W2[i] == 'OUT' for i in allc)}")
lot = {i: x for i, x in zip(sorted(allrows), random.Random(20261224).sample(range(len(allrows)), len(allrows)))}
rank = lambda i: (-first[of[i]][:7].count('P'), -int(allrows[i]['worth'] or 0), lot[i])
print('   CLEAR for both:')
for i in sorted(fin, key=rank):
    print(f"      {i} {allrows[i]['title']} | {' '.join(first[of[i]][:7])} | worth {allrows[i]['worth']}{' | worked before' if i in worked else ''}")
pick = sorted((i for i in fin if i not in worked), key=rank)[:12]
if len(pick) < 12:
    more = sorted((i for i in listed if W[i] == 'UNSAID' and first[of[i]][:7].count('U') == 1 and i not in worked), key=rank)
    print(f'   routes with exactly one open mark, not worked before: {len(more)}')
    pick += more[:12 - len(pick)]
print('4. To be worked through:', ', '.join(pick) if ok else 'none (the readers failed their check)')
with open(os.path.join(here, 'results.csv'), 'w', newline='') as f:
    w = csv.writer(f)
    w.writerow(['number', 'id', 'title', 'word', *T, 'reason', 'second_word', 'second_marks', 'second_reason', 'sheet_number'])
    for i in sorted(listed, key=lambda i: int(allrows[i]['number'])):
        v, s = first[of[i]], second.get(of[i])
        final = 'UNSAID' if W[i] == 'CLEAR' and W2[i] != 'CLEAR' else W[i]
        w.writerow([allrows[i]['number'], i, allrows[i]['title'], final, *v, W2[i] if s else '', ' '.join(s[:7]) if s else '', s[7] if s else '', of[i]])
print('Adopts nothing. kappa = 1/2 FITTED; not theory closed.')
