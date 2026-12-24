"""Deal the 25 routes and the three hidden rows out to five workers. Usage: python3 -B deal.py <secret folder>"""
import csv, hashlib, json, os, random, re, sys
here = os.path.dirname(os.path.abspath(__file__))
allrows = list(csv.DictReader(open(os.path.join(here, '..', '..', 'all_rows.csv'))))
byid = {r['id']: r for r in allrows}
last = re.findall(r'^\| \d+ \| .*\(([A-Z]+-\d+)\) \|', open(os.path.join(here, '..', 'WHERE_FROM_50.md')).read(), re.M)
assert len(last) == 25
groups = {
 'A': 'ELAST-009 ELAST-044 FLUID-010 SELF-016 SELF-023',
 'B': 'GEOM-041 GEOM-059 GLOBAL-061 FLUID-029 MATH-019',
 'C': 'PART-018 PART-038 PART-039 PART-044 PART-051',
 'D': 'PART-053 QGRAV-056 QGRAV-073 PART-067 CRIT-035',
 'E': 'OWN-002 OWN-088 CHANCE-037 SELF-039 SELF-086'}
groups = {k: v.split() for k, v in groups.items()}
assert sorted(sum(groups.values(), [])) == sorted(last)
hidden = json.load(open(os.path.join(sys.argv[1], 'hidden.json')))   # {"A": "ID", ...}, three of them
key, n = {}, 0
rng = random.Random(20261225)
for g in 'ABCDE':
    ids = groups[g] + ([hidden[g]] if g in hidden else [])
    rng.shuffle(ids)
    out = []
    for i in ids:
        n += 1
        t = f'T{n:02d}'
        key[t] = i
        r = byid[i]
        s = f"{t}\nTitle. {r['title']}\nPremise. {r['premise']}\nChain. {r['chain']}\n"
        if r['to_do']: s += f"To work out. {r['to_do']}\n"
        s += f"Chosen by hand. {r['chosen_by_hand'] or 'not said'}\nQuickest kill. {r['quickest_kill'] or 'not said'}\n"
        named = dict.fromkeys(re.findall(r'\b[A-Z]{3,6}-\d{3}\b', r['premise'] + r['chain'] + r['to_do'] + r['chosen_by_hand']))
        for m in named:
            if m in byid and m != i: s += f"({m}, named above: {byid[m]['title']}. {byid[m]['premise']} {byid[m]['chain']})\n"
        out.append(s)
    open(os.path.join(here, 'sheets', g + '.txt'), 'w').write('\n'.join(out))
kp = os.path.join(sys.argv[1], 'key25.json')
json.dump(key, open(kp, 'w'), indent=0)
open(os.path.join(here, 'fingerprint.txt'), 'w').write(hashlib.sha256(open(kp, 'rb').read()).hexdigest() + '  key.json\n')
print(n, 'rows dealt')
