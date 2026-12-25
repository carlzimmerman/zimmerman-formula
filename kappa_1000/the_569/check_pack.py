"""Check one worker's file and print what the formulas come to. Usage: python3 -B check_pack.py packs/<pack>.jsonl"""
import json, math, os, re, sys
WORDS = {'DEAD', 'FREE', 'OPEN', 'NUMBER'}
KEYS = 'no word text formula x_is x_range others false_step kind theory_only large large_what repair carries how sources'.split()
NAMES = {n: getattr(math, n) for n in 'pi e sqrt log exp sin cos tan atan asin acos sinh cosh tanh asinh acosh atanh gamma'.split()}

def value(expr, x=None):
    """The expression as a number. Only plain arithmetic and the names above."""
    if not re.fullmatch(r'[0-9a-zA-Z_+\-*/(). ,]*', expr): raise ValueError('odd sign in formula')
    for n in re.findall(r'(?<![0-9.])[a-zA-Z_]\w*', expr):
        if n not in NAMES and n != 'x': raise ValueError('unknown name ' + n)
    v = eval(compile(expr, 'f', 'eval'), {'__builtins__': {}}, dict(NAMES, x=x))
    return float(v)

has_x = lambda f: bool(re.search(r'(?<![a-zA-Z_])x(?![a-zA-Z_])', f))

def numbers(f, rng):
    """(value) or (at low x, at high x); None if there is no number."""
    if not f: return None
    if not has_x(f): return [value(f)]
    if not rng: return None
    return [value(f, float(rng[0])), value(f, float(rng[1]))]

def problems(r):
    p = [f'key {k} is missing' for k in KEYS if k not in r]
    if p: return p
    if r['word'] not in WORDS: p.append('word')
    n = len(r['text'].split())
    if not 55 <= n <= 230: p.append(f'text has {n} words')
    if (r['word'] == 'DEAD') != bool(r['false_step']): p.append('false_step goes with DEAD and only with DEAD')
    if (r['word'] == 'DEAD') != (r['kind'] in tuple('ABCDEFGHIJ')): p.append('kind goes with DEAD and only with DEAD')
    if r['large'] not in ('none', 'chosen', 'cancels', 'comes in'): p.append('large')
    if (r['large'] == 'none') == bool(r['large_what']): p.append('large_what goes with large')
    if r['how'] not in ('algebra', 'program', 'argument'): p.append('how')
    if not isinstance(r['theory_only'], bool): p.append('theory_only')
    if has_x(r['formula']) != bool(r['x_is']): p.append('x_is goes with an x in the formula')
    if r['word'] == 'NUMBER' and (not r['formula'] or has_x(r['formula'])): p.append('NUMBER needs a formula without x')
    try: numbers(r['formula'], r['x_range'])
    except Exception as e: p.append(f'formula: {e}')
    for o in r['others']:
        try:
            if not has_x(o[0]): value(o[0])
            assert o[1]
        except Exception as e: p.append(f'others: {e}')
    return p

if __name__ == '__main__':
    path = sys.argv[1]
    pack = os.path.basename(path).split('.')[0]
    rows = [json.loads(l) for l in open(path) if l.strip()]
    sheet = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'sheets', pack + '.txt')
    want = re.findall(r'^(T\d{3})$', open(sheet).read(), re.M)
    got = [r.get('no') for r in rows]
    bad = 0
    if sorted(want) != sorted(got): bad += 1; print('rows missing', sorted(set(want) - set(got)), 'not on the sheet', sorted(set(got) - set(want)), 'doubled', len(got) - len(set(got)))
    for r in rows:
        for q in problems(r): bad += 1; print(r.get('no'), 'WRONG:', q)
    for r in rows:
        try: v = numbers(r['formula'], r['x_range'])
        except Exception: v = 'cannot be worked out'
        print(r.get('no'), r.get('word'), r.get('kind'), [float('%.4g' % a) for a in v] if isinstance(v, list) else v or ('hangs on x' if r.get('formula') else '-'))
    print(bad, 'things to correct' if bad else 'things to correct: the file is in order')
