"""Deal the rows out to the readers. Usage: python3 -B prepare.py <planted.json> <secret folder>
Writes sheets/S1..S8.txt here, and the key (new number -> row) into the secret folder until the reading is over."""
import collections, csv, hashlib, json, os, random, re, sys
here = os.path.dirname(os.path.abspath(__file__))
plant, secret = sys.argv[1], sys.argv[2]
allrows = list(csv.DictReader(open(os.path.join(here, '..', 'all_rows.csv'))))
rows = [r for r in allrows if r['number']]
assert len(rows) == 1000
worked = [f[:-3] for f in os.listdir(os.path.join(here, '..', 'worked')) if f.endswith('.md')]
assert len(worked) == 24
extra = [r for r in allrows if r['id'] in worked and not r['number']]
assert len(extra) == 6
pl = json.load(open(plant))
assert len(pl) == 12
pile = rows + extra + [dict(p, formula='', kappa='') for p in pl]
random.Random(20261224).shuffle(pile)

byid = {r['id']: r for r in allrows}

def text(n, r):
    s = f"{n}\nTitle. {r['title']}\nPremise. {r['premise']}\nChain. {r['chain']}\n"
    if r['to_do']:
        s += f"To work out. {r['to_do']}\n"
    s += f"Chosen by hand. {r['chosen_by_hand'] or 'not said'}\n"
    named = dict.fromkeys(re.findall(r'\b[A-Z]{3,6}-\d{3}\b', r['premise'] + r['chain'] + r['to_do'] + r['chosen_by_hand']))
    for m in named:
        if m in byid and m != r['id']:
            s += f"({m}, named above: {byid[m]['title']}. {byid[m]['premise']})\n"
    if r['formula'] and not 0.29 <= float(r['kappa']) <= 0.83:
        s += "Test 1 is set: F (by program).\n"
    return s

key, sheets = {}, [[] for _ in range(8)]
for i, r in enumerate(pile):
    n = f"R{i + 1:04d}"
    key[n] = r['id']
    sheets[i * 8 // len(pile)].append(text(n, r))
os.makedirs(os.path.join(here, 'sheets'), exist_ok=True)
for j, s in enumerate(sheets, 1):
    open(os.path.join(here, 'sheets', f'S{j}.txt'), 'w').write('\n'.join(s))
kp = os.path.join(secret, 'key.json')
json.dump(key, open(kp, 'w'), indent=0)
with open(os.path.join(here, 'fingerprints.txt'), 'w') as f:
    for p in (plant, kp):
        f.write(f"{hashlib.sha256(open(p, 'rb').read()).hexdigest()}  {os.path.basename(p)}\n")
print([len(s) for s in sheets], 'rows; test 1 set by program:', sum('Test 1 is set' in t for s in sheets for t in s))
print('made-up rows per sheet:', sorted(collections.Counter((int(n[1:]) - 1) * 8 // len(pile) + 1 for n, i in key.items() if i.startswith('PLANT')).items()))
