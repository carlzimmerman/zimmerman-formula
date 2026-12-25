"""Deal the 569 and the six hidden rows out to 23 workers. Usage: python3 -B deal.py <secret folder>"""
import csv, hashlib, json, os, random, re, sys
here = os.path.dirname(os.path.abspath(__file__))
allrows = {r['id']: r for r in csv.DictReader(open(os.path.join(here, '..', 'all_rows.csv')))}
res = list(csv.DictReader(open(os.path.join(here, '..', 'seven_tests', 'results.csv'))))
tests = ['1 size', '2 odd power', '3 bending', '4 every a0', '5 field or scale', '6 does it last', '7 where is c']
left = [r['id'] for r in res if r['1 size'] == 'U' and all(r[t] != 'F' for t in tests)]
assert len(left) == 569
hidden = 'FOUND-076 OPT-023 SELF-039 ELAST-074 OWN-066 QGRAV-077'.split()
assert not set(hidden) & set(left)
order = list(dict.fromkeys(r['id'].split('-')[0] for r in csv.DictReader(open(os.path.join(here, '..', 'all_rows.csv')))))
rng = random.Random(20261224569)
ids = sorted(left + hidden, key=lambda i: (order.index(i.split('-')[0]), rng.random()))
assert len(ids) == 575
def text(t, i):
    r = allrows[i]
    s = f"{t}\nTitle. {r['title']}\nPremise. {r['premise']}\nChain. {r['chain']}\n"
    if r['to_do']: s += f"To work out. {r['to_do']}\n"
    s += f"Chosen by hand. {r['chosen_by_hand'] or 'not said'}\nQuickest kill. {r['quickest_kill'] or 'not said'}\n"
    named = dict.fromkeys(re.findall(r'\b[A-Z]{3,6}-\d{3}\b', ' '.join(r[k] for k in ('premise', 'chain', 'to_do', 'chosen_by_hand', 'quickest_kill'))))
    for m in named:
        if m in allrows and m != i: s += f"({m}, named above: {allrows[m]['title']}. {allrows[m]['premise']} {allrows[m]['chain']})\n"
    return s
key = {}
for p in range(23):
    part = ids[25 * p:25 * p + 25]
    rng.shuffle(part)
    out = []
    for j, i in enumerate(part):
        t = f'T{25 * p + j + 1:03d}'
        key[t] = i
        out.append(text(t, i))
    open(os.path.join(here, 'sheets', f'P{p + 1:02d}.txt'), 'w').write('\n'.join(out))
kp = os.path.join(sys.argv[1], 'key.json')
json.dump(key, open(kp, 'w'), indent=0)
open(os.path.join(here, 'fingerprint.txt'), 'w').write(hashlib.sha256(open(kp, 'rb').read()).hexdigest() + '  key.json\n')
print(len(key), 'rows dealt')
