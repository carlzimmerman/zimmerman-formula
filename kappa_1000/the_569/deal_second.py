"""Deal the second look: the 75 rows drawn by count.py, and the four rows whose first number falls in the window, each to two workers.
New row numbers and pack names, so that the workers cannot see that it is a second look.
Usage: python3 -B deal_second.py <key.json> <folder with Q1..Q3.txt> <where the new key goes>"""
import glob, json, os, random, re, sys
here = os.path.dirname(os.path.abspath(__file__))
key = json.load(open(sys.argv[1]))
of = {i: n for n, i in key.items()}
blocks = {}
for p in range(1, 24):
    text = open(os.path.join(here, 'sheets', f'P{p:02d}.txt')).read().strip()
    for b in re.split(r'\n\n(?=T\d{3}\n)', text):
        blocks[b.split('\n', 1)[0]] = b
window = ['OPT-049', 'QGRAV-031', 'QMAT-078', 'QMAT-076']
rng = random.Random(20261230)
new, n = {}, 600
for q in (1, 2, 3):
    ids = [key[t] for t in re.findall(r'^(T\d{3})$', open(os.path.join(sys.argv[2], f'Q{q}.txt')).read(), re.M)]
    assert len(ids) == 25
    ids += [w for j, w in enumerate(window) if q - 1 in (j % 3, (j + 1) % 3) and w not in ids]
    rng.shuffle(ids)
    out = []
    for i in ids:
        n += 1
        t = f'T{n}'
        new[t] = i
        out.append(t + '\n' + blocks[of[i]].split('\n', 1)[1])
    open(os.path.join(here, 'sheets', f'P{23 + q}.txt'), 'w').write('\n\n'.join(out) + '\n')
    print(f'P{23 + q}', len(ids), 'rows')
json.dump(new, open(sys.argv[3], 'w'), indent=0)
