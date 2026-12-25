"""Turn the workers' files into pages and one table. Usage: python3 -B build.py
Reads packs/P*.jsonl, second/P*.jsonl, second/changes.json and the two keys. Writes worked/*.md and outcomes.csv."""
import csv, glob, json, os, re
from check_pack import has_x, numbers, value
here = os.path.dirname(os.path.abspath(__file__))
at = lambda *p: os.path.join(here, *p)
ALT, LOW, HIGH = 1.21, 0.29, 0.83
KINDS = {'A': 'empty space does not do what the row needs', 'B': 'does not last while space grows', 'C': 'nothing forbids an added constant',
         'D': 'true for every a0', 'E': 'wrong sign, or bends the law the wrong way', 'F': 'the scale drops out, or depends on a body',
         'G': 'the theorem or formula is false or does not apply', 'H': 'hopeless in size', 'I': 'gives another law of galaxies', 'J': 'something else'}
OUTSIDE = 'FOUND-076 OPT-023 SELF-039 ELAST-074 OWN-066 QGRAV-077'.split()
key = json.load(open(at('key.json')))
allrows = {r['id']: r for r in csv.DictReader(open(at('..', 'all_rows.csv')))}
lists = {re.match(r'\d+_([A-Z]+)', os.path.basename(f)).group(1): os.path.basename(f) for f in glob.glob(at('..', 'list', '[0-9]*.md'))}
key.update(json.load(open(at('second', 'key_second.json'))))
def load(pattern):
    out = {}
    for f in sorted(glob.glob(at(pattern))):
        for l in open(f):
            if l.strip():
                r = json.loads(l); r['file'] = os.path.basename(f)[:-6]; out.setdefault(key[r['no']], []).append(r)
    return out
first, second = {i: v[0] for i, v in load('packs/P*.jsonl').items()}, load('second/P*.jsonl')
changes = json.load(open(at('second', 'changes.json'))) if os.path.exists(at('second', 'changes.json')) else {}
def word(r):
    if r['word'] != 'NUMBER': return r['word']
    k = value(r['formula'])
    return 'CANDIDATE' if LOW <= k <= HIGH or LOW <= k / ALT <= HIGH else 'MISS'
g = lambda a: '%.3g' % a
def num(f, rng=None):
    if not f: return ''
    if not has_x(f): return f'`{f}` = {g(value(f))} canonical / {g(value(f) / ALT)} alt'
    if not rng: return f'`{f}`'
    try: a, b = numbers(f, rng)
    except ValueError: return f'`{f}`'                                       # another reading, not defined over the whole range of x
    return f'`{f}`: {g(a)} to {g(b)} canonical / {g(a / ALT)} to {g(b / ALT)} alt for x from {g(rng[0])} to {g(rng[1])}'
os.makedirs(at('worked'), exist_ok=True)
table = []
for tag, page in sorted(lists.items(), key=lambda t: t[1]):
    ids = sorted((i for i in first if i.startswith(tag + '-')), key=lambda i: (int(allrows[i]['number'] or 9999), i))
    if not ids: continue
    head = f"# {allrows[ids[0]]['field']}: the short workings\n\n"
    head += f"{len(ids)} routes. What each one claims in full: [list](../../list/{page}). What the words mean, how far this can be trusted, and what came out of all 569: [front page](../README.md). kappa \"granted\" is the number that would follow if the broken step were let through; it predicts nothing.\n\n"
    out = [head]
    for i in ids:
        r, c = first[i], changes.get(i, {})
        w = c.get('word', word(r))
        kind = c.get('kind', r['kind'])
        mark = ' (worked in full before; a row with a known outcome)' if i in OUTSIDE else ''
        s = f"### {allrows[i]['number'] or 'over the count'}. {allrows[i]['title']} ({i}): {w}{mark}\n\n{r['text'].strip()}\n\n"
        if w == 'DEAD': s += f"- **Breaks at:** {c.get('false_step', r['false_step'])} *({KINDS[kind]}{'; only in the calm-charge picture' if r['theory_only'] else ''})*\n"
        if r['formula']: s += f"- **kappa{', granted' if w == 'DEAD' else ''}:** {num(r['formula'], r['x_range'])}" + (f"; x is {r['x_is']}" if r['x_is'] else '') + '\n'
        if r['others']: s += '- **Other readings:** ' + '; '.join(f'{t}: {num(f, r["x_range"])}' for f, t in r['others']) + '\n'
        if r['large'] != 'none': s += f"- **Large number:** {r['large']}: {r['large_what']}\n"
        s += f"- **Nearest repair:** {r['repair']}\n- **Rests on:** {r['carries']}\n"
        if r['sources']: s += f"- **Sources:** {r['sources']}\n"
        for q in second.get(i, []):
            s += f"- **Second worker:** {word(q)}. {q['false_step'] or q['carries']}" + (f" kappa {num(q['formula'], q['x_range'])}." if q['formula'] else '') + '\n'
        if c.get('note'): s += f"- **Changed after the second look:** {c['note']}\n"
        out.append(s + '\n')
        v = value(r['formula']) if r['formula'] and not has_x(r['formula']) else ''
        table.append({'number': allrows[i]['number'], 'id': i, 'title': allrows[i]['title'], 'word': w, 'first_word': word(r), 'second_words': ' '.join(word(q) for q in second.get(i, [])),
                      'kind': kind if w == 'DEAD' else '', 'theory_only': r['theory_only'], 'formula': r['formula'], 'kappa_canonical': g(v) if v != '' else '', 'kappa_alt': g(v / ALT) if v != '' else '',
                      'x_is': r['x_is'], 'x_range': r['x_range'] or '', 'large': r['large'], 'large_what': r['large_what'], 'false_step': c.get('false_step', r['false_step']), 'carries': r['carries'],
                      'how': r['how'], 'pack': r['file'], 'sheet_number': r['no'], 'from_outside_the_569': 'yes' if i in OUTSIDE else ''})
    out.append('*Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled.*\n')
    open(at('worked', page), 'w').write(''.join(out))
with open(at('outcomes.csv'), 'w', newline='') as f:
    w = csv.DictWriter(f, table[0].keys()); w.writeheader(); w.writerows(sorted(table, key=lambda t: int(t['number'] or 9999)))
print(len(table), 'rows on', len(glob.glob(at('worked', '*.md'))), 'pages')
