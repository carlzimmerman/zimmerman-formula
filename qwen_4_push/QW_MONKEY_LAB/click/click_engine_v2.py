#!/usr/bin/env python3
"""MONKEY v2 (formula stage): v1 engine + the gas-fraction variable fg; runs live in click_runs_v2/.
CLICK ENGINE: random, mutating, resumable search for one rule that fixes the failing gates.

Each TARGET is a table of systems with an observed log10 ratio (needed / law-on-baryons), its error in dex, and
system properties. For every (target, footing) the engine keeps a population of formulas for log10 R, evolves them by
random mutation and crossover, and every few generations asks the local Qwen 4 (Ollama) to cross 2-3 idea cards
from deck.json into a new formula, which joins the population and competes.

Honesty, frozen in CRITERIA.md before the first run:
  * a third of every family is SEALED at run creation (fixed seed); the search never scores on it;
  * a NULL population per (target, footing) evolves on ratios shuffled WITHIN each family: the chance level;
  * a click must beat the family-mean model (which knows every system's family) on the sealed third;
  * every formula evaluated is counted.
State is checkpointed after every generation block; Ctrl-C, kill, or a STOP file stops it cleanly, and the next
start resumes exactly (populations, RNG, card draws, counters).

Usage:  python3 click_engine.py --run NAME [--pop 200] [--no-qwen]
(Qwen 4 runs in a background thread, one call at a time; each formula's constants are tuned before it competes,
and the best 5 Qwen formulas per target|footing re-enter that population every generation.)
Report: python3 click_report.py --run NAME
"""
import argparse, ast, json, math, os, pickle, queue, random, signal, sys, threading, time, urllib.request
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
RUNS = os.path.join(os.path.dirname(HERE), 'click_runs_v2')
VARS = ['lMb', 'lSig', 'lyN', 'lVb', 'lrta', 'lz1', 'fg']          # log10 of Mb_tot, Sigma_b, yN, V_b, r/r_ta, (1+z)
VAR_DOC = {'lMb': 'log10 baryon mass [Msun]', 'lSig': 'log10 baryon surface density [Msun/pc^2]',
           'lyN': 'log10 Newtonian acceleration / a0', 'lVb': 'log10 baryonic velocity [km/s]',
           'lrta': 'log10 radius / turnaround radius', 'lz1': 'log10(1+z)',
           'fg': 'gas fraction M_gas/M_b, linear 0..1 (data_v2_gas.json; measured for SPARC and HUD rows only)'}
UN = ['neg', 'log', 'exp', 'sqrt', 'tanh', 'sq']
BI = ['add', 'sub', 'mul', 'div', 'min', 'max']
FOOTINGS = ['canonical', 'alt']
STOP = False

# ---------------------------------------------------------------- targets (one per failing gate, SPARC control)
TARGET_DEFS = {
    'ALL':       ['SPARC', 'SLACS', 'X-COP', 'KiDS-ISO', 'KiDS-G11a', 'G13a'],
    'G11a':      ['SPARC', 'KiDS-G11a', 'KiDS-ISO'],
    'G13a':      ['SPARC', 'G13a', 'X-COP'],
    'CENTRES':   ['SPARC', 'SLACS', 'X-COP'],
    'G10c':      ['SPARC', 'HUD-G10c'],
    'G2':        ['SPARC', 'WB-G2', 'SLACS', 'X-COP'],
}
TARGET_DEFS['ALL'] = TARGET_DEFS['ALL'] + ['HUD-G10c', 'WB-G2']

def load_tables():
    d = json.load(open(os.path.join(HERE, 'data_mmr1.json')))
    d2 = json.load(open(os.path.join(HERE, 'data_g2_g10c.json')))      # appended AFTER MMR1's rows (order fixed)
    gas = json.load(open(os.path.join(HERE, 'data_v2_gas.json')))['fg']
    tabs = {}
    for f in FOOTINGS:
        rows = d[f] + d2[f]
        X = np.array([[math.log10(r['Mb_tot']), math.log10(r['Sigma_b']), math.log10(r['yN']), math.log10(r['V_b']),
                       math.log10(r['r_over_rta']), math.log10(1 + r['z']), g] for r, g in zip(rows, gas[f])])
        y = np.log10([r['R'] for r in rows]); e = np.array([r['sig'] for r in rows])
        fam = np.array([r['set'] for r in rows])
        tabs[f] = (X, y, e, fam)
    for f in FOOTINGS: N_MMR1[f] = len(d[f])
    return tabs
N_MMR1 = {}

# ---------------------------------------------------------------- expressions
def rand_tree(rng, depth):
    if depth <= 0 or rng.random() < 0.3:
        return ('v', rng.choice(VARS)) if rng.random() < 0.7 else ('c', round(rng.uniform(-2, 2), 3))
    if rng.random() < 0.35:
        return ('u', rng.choice(UN), rand_tree(rng, depth - 1))
    return ('b', rng.choice(BI), rand_tree(rng, depth - 1), rand_tree(rng, depth - 1))

def size(t):
    return 1 if t[0] in 'vc' else (1 + size(t[2]) if t[0] == 'u' else 1 + size(t[2]) + size(t[3]))

def ev(t, X):
    k = t[0]
    if k == 'v': return X[:, VARS.index(t[1])]
    if k == 'c': return np.full(len(X), t[1])
    if k == 'u':
        a = ev(t[2], X); o = t[1]
        if o == 'neg': return -a
        if o == 'log': return np.log10(np.abs(a) + 1e-9)
        if o == 'exp': return np.power(10.0, np.clip(a, -6, 6))
        if o == 'sqrt': return np.sqrt(np.abs(a))
        if o == 'tanh': return np.tanh(a)
        if o == 'sq': return np.clip(a, -1e6, 1e6) ** 2
    a, b = ev(t[2], X), ev(t[3], X); o = t[1]
    if o == 'add': return a + b
    if o == 'sub': return a - b
    if o == 'mul': return np.clip(a * b, -1e9, 1e9)
    if o == 'div': return a / np.where(np.abs(b) < 1e-9, 1e-9, b)
    if o == 'min': return np.minimum(a, b)
    return np.maximum(a, b)

def show(t):
    k = t[0]
    if k == 'v': return t[1]
    if k == 'c': return repr(t[1])
    if k == 'u': return f"{t[1]}({show(t[2])})"
    return f"{t[1]}({show(t[2])}, {show(t[3])})"

def nodes(t, path=()):
    yield path, t
    if t[0] == 'u': yield from nodes(t[2], path + (2,))
    if t[0] == 'b':
        yield from nodes(t[2], path + (2,)); yield from nodes(t[3], path + (3,))

def put(t, path, new):
    if not path: return new
    l = list(t); l[path[0]] = put(t[path[0]], path[1:], new); return tuple(l)

def mutate(rng, t):
    ps = list(nodes(t)); path, sub = rng.choice(ps); r = rng.random()
    if r < 0.4: new = rand_tree(rng, 3)                                           # replace subtree
    elif r < 0.6 and sub[0] == 'c': new = ('c', round(sub[1] + rng.gauss(0, 0.3), 3))  # nudge constant
    elif r < 0.8 and sub[0] in 'ub':                                              # swap operator
        new = (sub[0], rng.choice(UN if sub[0] == 'u' else BI)) + sub[2:]
    else: new = ('u', rng.choice(UN), sub) if rng.random() < 0.5 else ('b', rng.choice(BI), sub, rand_tree(rng, 2))
    out = put(t, path, new)
    return out if size(out) <= 40 else t

def cross(rng, a, b):
    pa, _ = rng.choice(list(nodes(a))); _, sb = rng.choice(list(nodes(b)))
    out = put(a, pa, sb); return out if size(out) <= 40 else a

def parse_expr(s):
    """Parse a Qwen formula like 'tanh(lyN - 1.2) * 0.3 + lz1' into a tree (whitelist only)."""
    fmap = {'log10': 'log', 'log': 'log', 'exp10': 'exp', 'sqrt': 'sqrt', 'tanh': 'tanh', 'sq': 'sq'}
    def go(n):
        if isinstance(n, ast.Expression): return go(n.body)
        if isinstance(n, ast.Name):
            if n.id in VARS: return ('v', n.id)
            raise ValueError(n.id)
        if isinstance(n, ast.Constant) and isinstance(n.value, (int, float)): return ('c', float(n.value))
        if isinstance(n, ast.UnaryOp) and isinstance(n.op, ast.USub): return ('u', 'neg', go(n.operand))
        if isinstance(n, ast.UnaryOp) and isinstance(n.op, ast.UAdd): return go(n.operand)
        if isinstance(n, ast.Call) and isinstance(n.func, ast.Name) and n.func.id == 'abs' and len(n.args) == 1:
            return ('u', 'sqrt', ('u', 'sq', go(n.args[0])))
        if isinstance(n, ast.BinOp):
            op = {ast.Add: 'add', ast.Sub: 'sub', ast.Mult: 'mul', ast.Div: 'div'}.get(type(n.op))
            if op: return ('b', op, go(n.left), go(n.right))
            if isinstance(n.op, ast.Pow) and isinstance(n.right, ast.Constant) and n.right.value == 2:
                return ('u', 'sq', go(n.left))
            if isinstance(n.op, ast.Pow) and isinstance(n.right, ast.Constant) and n.right.value == 0.5:
                return ('u', 'sqrt', go(n.left))
        if isinstance(n, ast.Call) and isinstance(n.func, ast.Name):
            f = n.func.id
            if f in fmap and len(n.args) == 1: return ('u', fmap[f], go(n.args[0]))
            if f in ('min', 'max') and len(n.args) >= 2:
                t = go(n.args[0])
                for a in n.args[1:]: t = ('b', f, t, go(a))
                return t
        raise ValueError(ast.dump(n)[:80])
    s = s.strip().strip('`').rstrip('.;').replace('np.', '').replace('math.', '').replace('^', '**')
    if '=' in s: s = s.split('=')[-1]
    return go(ast.parse(s.strip(), mode='eval'))

# ---------------------------------------------------------------- scoring (frozen)
SINT = 0.10   # dex, intrinsic scatter floor allowed per system (frozen)
LAMBDA = 0.01  # complexity penalty per node (frozen)

def score(t, X, y, e, fam):
    """Linear-scaled fit: pred = a + b f(x), (a, b) by weighted least squares. Score = mean over families of
    chi2/n with sigma = sqrt(e^2 + SINT^2) (each family weighs equally) + LAMBDA * size. Lower is better."""
    with np.errstate(all='ignore'):
        f = ev(t, X)
    if not np.all(np.isfinite(f)): return 1e9, (0.0, 0.0)
    w = 1.0 / (e ** 2 + SINT ** 2)
    if np.ptp(f) < 1e-9: a, b = float(np.sum(w * y) / np.sum(w)), 0.0
    else:
        A = np.vstack([np.ones_like(f), f]).T * np.sqrt(w)[:, None]
        a, b = np.linalg.lstsq(A, y * np.sqrt(w), rcond=None)[0]
    r2 = (y - a - b * f) ** 2 * w
    s = np.mean([np.mean(r2[fam == k]) for k in np.unique(fam)])
    return float(s + LAMBDA * size(t)), (float(a), float(b))

def score_fixed(t, ab, X, y, e, fam):
    """Score with (a, b) FROZEN from the search half: used on the sealed half. Also per-family mean residual in sigma."""
    with np.errstate(all='ignore'):
        f = ev(t, X)
    if not np.all(np.isfinite(f)): return 1e9, {}
    sg = np.sqrt(e ** 2 + SINT ** 2); r = (y - ab[0] - ab[1] * f) / sg
    per = {k: float(np.mean(r[fam == k]) * math.sqrt((fam == k).sum())) for k in np.unique(fam)}
    return float(np.mean([np.mean(r[fam == k] ** 2) for k in np.unique(fam)])), per

# ---------------------------------------------------------------- Qwen 4 operator
def ask_qwen(rng, deck, url, model, target, timeout=180):
    cards = rng.sample(deck, rng.choice([2, 3]))
    prompt = ("You are combining physics ideas into ONE formula. The data: for many systems (galaxies, lenses, "
              "clusters) we know R = needed mass / mass predicted by a MOND-like law on baryons. Most galaxies have "
              "R = 1; massive centres need R of 1.5 to 2.5. Write a formula for log10(R) using ONLY these variables: "
              + "; ".join(f"{k} = {v}" for k, v in VAR_DOC.items())
              + ". Allowed: + - * / numbers, tanh(), sqrt(), log10(), exp10(), min(a,b), max(a,b), x**2. "
              f"Target gate: {target}.\nCombine these ideas so that one fixes what killed the other:\n"
              + "\n".join(f"- {c['id']}: {c['idea']} (killed by: {c['killed_by']})" for c in cards)
              + "\nReply with exactly two lines:\nWHY: <one sentence>\nFORMULA: <expression>")
    body = json.dumps({'model': model, 'prompt': prompt, 'stream': False,
                       'options': {'temperature': 1.0, 'num_ctx': 8192}}).encode()
    req = urllib.request.Request(url.rstrip('/') + '/api/generate', data=body,
                                 headers={'Content-Type': 'application/json'})
    txt = json.load(urllib.request.urlopen(req, timeout=timeout)).get('response', '')
    why = next((l.split(':', 1)[1].strip() for l in txt.splitlines() if l.strip().upper().startswith('WHY')), '')
    fl = next((l.split(':', 1)[1].strip() for l in txt.splitlines() if l.strip().upper().startswith('FORMULA')), '')
    return [c['id'] for c in cards], why, fl.strip('` '), txt

# ---------------------------------------------------------------- run state
def new_state(args, tabs):
    rng = random.Random(args.seed)
    st = dict(version=1, created=time.strftime('%Y-%m-%d %H:%M:%S'), seed=args.seed, gen=0, evals=0,
              qwen_calls=0, qwen_ok=0, pops={}, nulls={}, hof={}, split={}, shuffle={})
    for f in FOOTINGS:
        X, y, e, fam = tabs[f]; nm = N_MMR1[f]; X, y, e, fam = X[:nm], y[:nm], e[:nm], fam[:nm]
        sealed = np.zeros(len(y), bool)
        for k in np.unique(fam):                              # seal one third of every family (fixed seed)
            idx = sorted(np.where(fam == k)[0].tolist()); rng.shuffle(idx)
            sealed[idx[:max(1, len(idx) // 3)] if len(idx) >= 3 else []] = True
        st['split'][f] = sealed.tolist()
        perm = list(range(len(y)))                           # null: shuffle ratios WITHIN each family
        for k in np.unique(fam):
            idx = np.where(fam == k)[0].tolist(); sh = idx[:]; rng.shuffle(sh)
            for i, j in zip(idx, sh): perm[i] = j
        st['shuffle'][f] = perm
    for tg in TARGET_DEFS:
        for f in FOOTINGS:
            key = f"{tg}|{f}"
            st['pops'][key] = [rand_tree(rng, rng.randint(1, 4)) for _ in range(args.pop)]
            st['nulls'][key] = [rand_tree(rng, rng.randint(1, 4)) for _ in range(args.pop)]
            st['hof'][key] = []
    st['rng'] = rng.getstate()
    return st

def ensure_layout(st, tabs, args):
    """Rows added after a run started (new data files) get a seal and a within-family shuffle from their own seeded
    RNG; existing rows keep theirs. Targets added later get fresh populations. Deterministic."""
    for f in FOOTINGS:
        X, y, e, fam = tabs[f]; n0 = len(st['split'][f]); n = len(y)
        if n0 < n:
            rng = random.Random(st['seed'] * 7 + n); sealed = list(st['split'][f]) + [False] * (n - n0)
            perm = list(st['shuffle'][f]) + list(range(n0, n))
            for k in np.unique(fam[n0:]):
                idx = [i for i in range(n0, n) if fam[i] == k]; rng.shuffle(idx)
                if len(idx) >= 3:
                    for i in idx[:len(idx) // 3]: sealed[i] = True
                sh = idx[:]; rng.shuffle(sh)
                for i, j in zip(idx, sh): perm[i] = j
            st['split'][f] = sealed; st['shuffle'][f] = perm
    rng = random.Random(st['seed'] * 11 + len(st['pops']))
    for tg in TARGET_DEFS:
        for f in FOOTINGS:
            key = f"{tg}|{f}"
            if key not in st['pops']:
                st['pops'][key] = [rand_tree(rng, rng.randint(1, 4)) for _ in range(args.pop)]
                st['nulls'][key] = [rand_tree(rng, rng.randint(1, 4)) for _ in range(args.pop)]
                st['hof'][key] = []

def save(path, st):
    tmp = path + '.tmp'
    with open(tmp, 'wb') as fh: pickle.dump(st, fh)
    os.replace(tmp, path)

def log(rd, name, obj):
    with open(os.path.join(rd, name), 'a') as fh: fh.write(json.dumps(obj) + '\n')

def subset(tabs, f, target, half, st, null=False):
    X, y, e, fam = tabs[f]
    sealed = np.array(st['split'][f]); keep = np.isin(fam, TARGET_DEFS[target])
    m = keep & (sealed if half == 'sealed' else ~sealed)
    yy = y[st['shuffle'][f]] if null else y                  # null: ratios shuffled within each family
    return X[m], yy[m], e[m], fam[m]

def evolve(rng, pop, data, args, st):
    scored = []
    for t in pop:
        s, ab = score(t, *data); scored.append((s, t, ab)); st['evals'] += 1
    scored.sort(key=lambda z: z[0])
    elite = [z[1] for z in scored[:max(2, args.pop // 10)]]
    def tour():
        c = rng.sample(scored, 4); return min(c, key=lambda z: z[0])[1]
    nxt = list(elite)
    while len(nxt) < args.pop:
        r = rng.random()
        if r < 0.45: nxt.append(mutate(rng, tour()))
        elif r < 0.9: nxt.append(cross(rng, tour(), tour()))
        else: nxt.append(rand_tree(rng, rng.randint(1, 5)))     # fresh blood
    return nxt, scored[0]

def tune(rng, t, data, iters=300):
    """Hill-climb a formula's constants (an incoming Qwen formula is judged after tuning, not on its rough numbers)."""
    best_s, _ = score(t, *data); n = 1
    cp = [p for p, sub in nodes(t) if sub[0] == 'c']
    if not cp: return t, best_s, n
    for _ in range(iters):
        p = rng.choice(cp); c = dict(nodes(t))[p][1]
        cand = put(t, p, ('c', round(c + rng.gauss(0, 0.3 * max(1.0, abs(c))), 4)))
        s2, _ = score(cand, *data); n += 1
        if s2 < best_s: t, best_s = cand, s2
    return t, best_s, n

def qwen_worker(args, deck, keys_ref, outq, seed):
    """Background: one Ollama call at a time, so the evolution never waits. Results go to outq."""
    rng = random.Random(seed)
    while not STOP:
        key = rng.choice(keys_ref); tg = key.split('|')[0]; ids, why, fl, raw = None, '', '', ''
        try:
            ids, why, fl, raw = ask_qwen(rng, deck, args.ollama, args.model, tg)
            outq.put(dict(key=key, cards=ids, why=why, formula=fl))
        except Exception as ex:
            down = 'refused' in str(ex) or 'Connection' in str(ex)
            outq.put(dict(key=key, cards=ids, error=str(ex)[:200], raw=raw[-600:]))
            time.sleep(120 if down else 5)                 # Ollama closed: back off, evolution goes on

def on_signal(sig, frm):
    global STOP; STOP = True
    print('\n[stop requested: finishing this generation and saving]', flush=True)

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--run', required=True); ap.add_argument('--pop', type=int, default=200)
    ap.add_argument('--seed', type=int, default=20261213); ap.add_argument('--qwen-every', type=int, default=3)
    ap.add_argument('--no-qwen', action='store_true'); ap.add_argument('--model', default='qwen4:latest')
    ap.add_argument('--ollama', default=os.environ.get('OLLAMA_URL', 'http://localhost:11434'))
    ap.add_argument('--max-gens', type=int, default=0, help='stop after this many generations this session (0 = run forever)')
    args = ap.parse_args()
    signal.signal(signal.SIGINT, on_signal); signal.signal(signal.SIGTERM, on_signal)
    rd = os.path.join(RUNS, args.run); os.makedirs(rd, exist_ok=True)
    sp = os.path.join(rd, 'state.pkl'); stopf = os.path.join(rd, 'STOP')
    if os.path.exists(stopf): os.remove(stopf)
    tabs = load_tables()
    deck = json.load(open(os.path.join(HERE, 'deck_v2.json')))['cards']
    if os.path.exists(sp):
        st = pickle.load(open(sp, 'rb')); print(f"resuming {args.run} at generation {st['gen']}, {st['evals']} formulas evaluated")
    else:
        st = new_state(args, tabs); save(sp, st)
        json.dump(dict(seed=args.seed, pop=args.pop, SINT=SINT, LAMBDA=LAMBDA, targets=TARGET_DEFS, vars=VAR_DOC,
                       created=st['created'], sealed_counts={f: int(sum(st['split'][f])) for f in FOOTINGS}),
                  open(os.path.join(rd, 'run_config.json'), 'w'), indent=1)
        print(f"new run {args.run}: sealed {[(f, sum(st['split'][f])) for f in FOOTINGS]}")
    ensure_layout(st, tabs, args)
    rng = random.Random(); rng.setstate(st['rng'])
    keys = sorted(st['pops']); session = 0; last_save = time.time(); outq = queue.Queue()
    if not args.no_qwen:
        threading.Thread(target=qwen_worker, args=(args, deck, keys, outq, st['seed'] + st['gen']), daemon=True).start()
    while not STOP and not os.path.exists(stopf) and (args.max_gens == 0 or session < args.max_gens):
        key = keys[st['gen'] % len(keys)]; tg, f = key.split('|')   # cycle through every gate target and footing
        data = subset(tabs, f, tg, 'search', st)
        # drain finished Qwen 4 crossings (computed in the background); tune each, keep it in a protected niche
        while True:
            try: q = outq.get_nowait()
            except queue.Empty: break
            st['qwen_calls'] += 1; qk = q['key']; qtg, qf = qk.split('|')
            if 'error' in q:
                log(rd, 'qwen.jsonl', dict(gen=st['gen'], **q)); continue
            try:
                t0 = parse_expr(q['formula']); qdata = subset(tabs, qf, qtg, 'search', st)
                raw_s, _ = score(t0, *qdata)
                t1, s1, n = tune(rng, t0, qdata); st['evals'] += n; st['qwen_ok'] += 1
                niche = st.setdefault('niche', {}).setdefault(qk, [])
                niche.append((s1, t1)); niche.sort(key=lambda z: z[0]); del niche[5:]
                log(rd, 'qwen.jsonl', dict(gen=st['gen'], key=qk, cards=q['cards'], why=q['why'], formula=q['formula'],
                                           score_raw=raw_s, score=s1, tuned=show(t1)))
            except Exception as ex:
                log(rd, 'qwen.jsonl', dict(gen=st['gen'], key=qk, cards=q['cards'], formula=q['formula'], error=str(ex)[:200]))
        for i, (s_, t_) in enumerate(st.get('niche', {}).get(key, [])):   # Qwen ideas re-enter every generation of their key
            st['pops'][key][-1 - i] = t_
        st['pops'][key], best = evolve(rng, st['pops'][key], data, args, st)
        st['nulls'][key], nbest = evolve(rng, st['nulls'][key], subset(tabs, f, tg, 'search', st, null=True), args, st)
        # hall of fame: new best per key gets scored ONCE on the sealed half (never fed back)
        hof = st['hof'][key]
        if not hof or best[0] < hof[-1]['search'] - 1e-6:
            Xs, ys, es, fs = subset(tabs, f, tg, 'sealed', st)
            hs, per = score_fixed(best[1], best[2], Xs, ys, es, fs)
            base, _ = score_fixed(('c', 0.0), (0.0, 0.0), Xs, ys, es, fs)      # law alone, R = 1
            Xq, yq, eq, fq = data                                                # family-mean model: knows the labels
            wq = 1 / (eq ** 2 + SINT ** 2); mu = {k: float(np.sum((wq * yq)[fq == k]) / np.sum(wq[fq == k])) for k in np.unique(fq)}
            sgs = np.sqrt(es ** 2 + SINT ** 2); rr = (ys - np.array([mu.get(k, 0.0) for k in fs])) / sgs
            fammean = float(np.mean([np.mean(rr[fs == k] ** 2) for k in np.unique(fs)]))
            ent = dict(gen=st['gen'], key=key, search=best[0], null_search=nbest[0], sealed=hs, sealed_law_alone=base, sealed_family_means=fammean,
                       sealed_family_z=per, a=best[2][0], b=best[2][1], formula=show(best[1]), size=size(best[1]),
                       evals=st['evals'])
            hof.append(ent); log(rd, 'hall_of_fame.jsonl', ent)
        if st['gen'] % 60 == 0:
            log(rd, 'progress.jsonl', dict(gen=st['gen'], key=key, best=best[0], null_best=nbest[0], evals=st['evals'],
                                           t=time.strftime('%H:%M:%S')))
        st['gen'] += 1; session += 1
        if time.time() - last_save > 10:
            st['rng'] = rng.getstate(); save(sp, st); last_save = time.time()
        if st['gen'] % 1200 == 0:
            print(f"gen {st['gen']} evals {st['evals']} qwen {st['qwen_ok']}/{st['qwen_calls']} | {key} best {best[0]:.3f} null {nbest[0]:.3f}", flush=True)
    st['rng'] = rng.getstate(); save(sp, st)
    print(f"saved at generation {st['gen']}; restart the same command to continue")

if __name__ == '__main__':
    main()
