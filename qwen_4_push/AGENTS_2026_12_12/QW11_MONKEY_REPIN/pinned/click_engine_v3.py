#!/usr/bin/env python3
"""MONKEY v3 (pinned successor of click_engine_v2): the record's gates, footings and the FULL
frozen click rule, including the sealed null score and sealed<law that v2 never tested.

Differences from v2 (all frozen in FROZEN_CRITERIA.md before this file existed):
  1. record footings 9.360324825027975e-11 / 1.1312035414413022e-10 (qwenlib_pinned), not the
     stale lab pair; identification control C1 reproduces the record's own EFE asymptote.
  2. the record's gate data: G13a is ONE row carrying the independent HSC level
     +0.239/+0.252 dex (Z 8.6/9.1, shape passes), not three stale KiDS rows whose mean is
     -0.024 dex; G2 is the BAND [1.1614,1.1814]/[1.1917,1.2267] coded as two boundary rows,
     not one measurement row; HUD-G10c's 105 rows, G11a and the SPARC control are kept.
  3. the click rule is `grading.py`, ONE implementation used by the engine and both reports:
     sealed < law AND sealed < family_means AND sealed < 0.8*null_SEALED AND every |z| <= 2,
     on BOTH footings; a null whose sealed score cannot be computed FAILS.
  4. gates-passed key (spec §2) + SPARC no-regression + chi2, reported per candidate.
  5. new run dir click_runs_v3/, new seed 20261215, resumable exactly as v2.

A click is a CANDIDATE for a frozen lane, never a result.  Adopts nothing; changes no gate word.
Usage: python3 click_engine_v3.py --run v3 [--pop 200] [--seed 20261215] [--no-qwen] [--max-gens N]
Report: python3 click_report_v3.py --run v3
"""
import argparse, ast, json, math, os, pickle, queue, random, signal, sys, threading, time, urllib.request

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
LAB = os.path.abspath(os.path.join(HERE, '..', '..', '..', 'QW_MONKEY_LAB'))
RUNS = os.environ.get('CLICK_RUNS_V3', os.path.join(LAB, 'click_runs_v3'))
sys.path.insert(0, HERE)
import qwenlib_pinned as Q
import grading as G

VARS = G.VARS
VAR_DOC = G.VAR_DOC
UN = ['neg', 'log', 'exp', 'sqrt', 'tanh', 'sq']
BI = ['add', 'sub', 'mul', 'div', 'min', 'max']
FOOTINGS = Q.FOOTINGS
STOP = False

TARGET_DEFS = {
    'ALL':     ['SPARC', 'SLACS', 'X-COP', 'KiDS-ISO', 'KiDS-G11a', 'G13a', 'HUD-G10c', 'G2'],
    'G11a':    ['SPARC', 'KiDS-G11a', 'KiDS-ISO'],
    'G13a':    ['SPARC', 'G13a', 'X-COP'],
    'CENTRES': ['SPARC', 'SLACS', 'X-COP'],
    'G10c':    ['SPARC', 'HUD-G10c'],
    'G2':      ['SPARC', 'G2', 'SLACS', 'X-COP'],
}

# ---------------------------------------------------------------- expressions (v2 verbatim)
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
    if r < 0.4: new = rand_tree(rng, 3)
    elif r < 0.6 and sub[0] == 'c': new = ('c', round(sub[1] + rng.gauss(0, 0.3), 3))
    elif r < 0.8 and sub[0] in 'ub':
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

# ---------------------------------------------------------------- scoring (frozen, v2 verbatim)
SINT, LAMBDA = Q.SINT, Q.LAMBDA

def score(t, X, y, e, fam):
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

def pred_of(t, ab, X):
    return ab[0] + ab[1] * ev(t, X)

# ---------------------------------------------------------------- Qwen 4 operator (v2 verbatim)
def ask_qwen(rng, deck, url, model, target, timeout=900):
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
def new_state(args, tabs, meta):
    rng = random.Random(args.seed)
    st = dict(version=3, created=time.strftime('%Y-%m-%d %H:%M:%S'), seed=args.seed, gen=0, evals=0,
              qwen_calls=0, qwen_ok=0, pops={}, nulls={}, hof={}, split={}, shuffle={},
              footings=Q.A0, targets=TARGET_DEFS, gates=G.GATES)
    for f in FOOTINGS:
        fam = tabs[f].fam; sealed = np.zeros(len(fam), bool)
        for k in np.unique(fam):
            idx = sorted(np.where(fam == k)[0].tolist())
            if len(idx) >= 3:
                rng.shuffle(idx); sealed[idx[:max(1, len(idx) // 3)]] = True
        st['split'][f] = sealed.tolist()
        perm = list(range(len(fam)))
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

def save(path, st):
    tmp = path + '.tmp'
    with open(tmp, 'wb') as fh: pickle.dump(st, fh)
    os.replace(tmp, path)

def log(rd, name, obj):
    with open(os.path.join(rd, name), 'a') as fh: fh.write(json.dumps(obj) + '\n')

def subset(tabs, f, target, half, st, null=False):
    tab = tabs[f]
    sealed = np.array(st['split'][f]); keep = np.isin(tab.fam, TARGET_DEFS[target])
    m = keep & (sealed if half == 'sealed' else ~sealed)
    if half == 'search':
        m = m & tab.train                    # datum rows are gate rows, never training rows (D1)
    yy = tab.y[np.array(st['shuffle'][f])] if null else tab.y
    return tab.X[m], yy[m], tab.e[m], tab.fam[m]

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
        else: nxt.append(rand_tree(rng, rng.randint(1, 5)))
    return nxt, scored[0]

def tune(rng, t, data, iters=300):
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
    rng = random.Random(seed)
    while not STOP:
        key = rng.choice(keys_ref); tg = key.split('|')[0]; ids, why, fl, raw = None, '', '', ''
        try:
            ids, why, fl, raw = ask_qwen(rng, deck, args.ollama, args.model, tg)
            outq.put(dict(key=key, cards=ids, why=why, formula=fl))
        except Exception as ex:
            down = 'refused' in str(ex) or 'Connection' in str(ex)
            outq.put(dict(key=key, cards=ids, error=str(ex)[:200], raw=raw[-600:]))
            time.sleep(120 if down else 5)

def on_signal(sig, frm):
    global STOP; STOP = True
    print('\n[stop requested: finishing this generation and saving]', flush=True)

def fit_ab(tab, families, split, tree, half='search'):
    """(a,b) by WLS on the search half of the candidate's own target families."""
    m = np.isin(tab.fam, families) & (~split if half == 'search' else split)
    if half == 'search':
        m = m & tab.train
    f = ev(tree, tab.X)
    y, e = tab.y[m], tab.e[m]
    if not np.all(np.isfinite(f)) or np.ptp(f[m]) < 1e-9:
        return (float(np.sum(y / (e ** 2 + SINT ** 2)) / np.sum(1 / (e ** 2 + SINT ** 2))), 0.0)
    w = 1.0 / (e ** 2 + SINT ** 2)
    A = np.vstack([np.ones(m.sum()), f[m]]).T * np.sqrt(w)[:, None]
    return tuple(float(v) for v in np.linalg.lstsq(A, y * np.sqrt(w), rcond=None)[0])

def fit_ab_shuffled(tab, families, split, perm, tree):
    """(a,b) for a null genome on ITS shuffled search half (used to grade a null on the
    other footing, which the engine tracks through its own key only)."""
    m = np.isin(tab.fam, families) & (~split) & tab.train
    f = ev(tree, tab.X); y = tab.y[perm][m]; e = tab.e[m]
    w = 1.0 / (e ** 2 + SINT ** 2)
    if not np.all(np.isfinite(f)) or np.ptp(f[m]) < 1e-9:
        return (float(np.sum(y * w) / np.sum(w)), 0.0)
    A = np.vstack([np.ones(m.sum()), f[m]]).T * np.sqrt(w)[:, None]
    return tuple(float(v) for v in np.linalg.lstsq(A, y * np.sqrt(w), rcond=None)[0])

def grade_entry(st, tabs, meta, key, tree, ab, ntree, nab, search, null_search):
    tg, f = key.split('|'); families = TARGET_DEFS[tg]
    split = np.array(st['split'][f]); perm = np.array(st['shuffle'][f])
    pred = pred_of(tree, ab, tabs[f].X)
    raw = ev(tree, tabs[f].X)
    npred = pred_of(ntree, nab, tabs[f].X)
    stf = G.target_status(tabs, f, families, pred, split, perm, npred, pred_raw=raw)
    ent = dict(gen=st['gen'], key=key, target=tg, footing=f, search=search, null_search=null_search,
               formula=show(tree), size=size(tree), a=ab[0], b=ab[1], evals=st['evals'],
               sealed=stf['sealed'], law_alone=stf['law_alone'], family_means=stf['family_means'],
               null_sealed=stf['null_sealed'], family_z=stf['family_z'], n_sealed=stf['n_sealed'],
               A=stf['A_sealed_lt_law'], B=stf['B_sealed_lt_fammean'],
               C=stf['C_sealed_lt_08_nullsealed'], D=stf['D_family_z_ok'],
               datum={k: dict(passed=v['passed'], **{kk: vv for kk, vv in v.items() if kk != 'passed'})
                      for k, v in stf['datum'].items()},
               pass_this_footing=stf['pass_all'])
    # gate card: both footings, (a,b) refit on each footing's own search half (documented);
    # the absolute datum tests use the genome's RAW output (DEPARTURES D1)
    preds, abf, raws = {}, {}, {}
    for ff in FOOTINGS:
        a2 = fit_ab(tabs[ff], families, np.array(st['split'][ff]), tree)
        abf[ff] = a2; preds[ff] = pred_of(tree, a2, tabs[ff].X)
        raws[ff] = ev(tree, tabs[ff].X)
    null_preds = {}
    for ff in FOOTINGS:
        if ff == f:
            null_preds[ff] = pred_of(ntree, nab, tabs[ff].X)
        else:
            nab2 = fit_ab_shuffled(tabs[ff], families, np.array(st['split'][ff]),
                                   np.array(st['shuffle'][ff]), ntree)
            null_preds[ff] = pred_of(ntree, nab2, tabs[ff].X)
    card = G.gate_card(tabs, preds, {ff: np.array(st['split'][ff]) for ff in FOOTINGS},
                       {ff: np.array(st['shuffle'][ff]) for ff in FOOTINGS}, null_preds,
                       on_target_families=families, preds_raw=raws)
    ent['gates_passed'] = card['gates_passed']
    ent['gates'] = {g: dict(passed=card[g]['passed'],
                            per_footing={ff: dict(pass_all=card[g]['per_footing'][ff]['pass_all'],
                                                  datum={k: v['passed'] for k, v in
                                                         card[g]['per_footing'][ff]['datum'].items()})
                                         for ff in FOOTINGS})
                    for g in G.GATE_ORDER}
    ent['sparc'] = G.sparc_control(tabs, raws)
    ent['ab_refit_other_footing'] = abf
    ent['click_candidate'] = False   # becomes True only when both footings are shown
    return ent

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--run', required=True); ap.add_argument('--pop', type=int, default=200)
    ap.add_argument('--seed', type=int, default=20261215); ap.add_argument('--qwen-every', type=int, default=3)
    ap.add_argument('--no-qwen', action='store_true'); ap.add_argument('--model', default='qwen4:latest')
    ap.add_argument('--ollama', default=os.environ.get('OLLAMA_URL', 'http://localhost:11434'))
    ap.add_argument('--max-gens', type=int, default=0)
    args = ap.parse_args()
    signal.signal(signal.SIGINT, on_signal); signal.signal(signal.SIGTERM, on_signal)
    rd = os.path.join(RUNS, args.run); os.makedirs(rd, exist_ok=True)
    sp = os.path.join(rd, 'state.pkl'); stopf = os.path.join(rd, 'STOP')
    if os.path.exists(stopf): os.remove(stopf)
    tabs, meta = G.load()
    deck = json.load(open(os.path.join(const_dir(), 'deck_v2.json')))['cards']
    if os.path.exists(sp):
        st = pickle.load(open(sp, 'rb')); print(f"resuming {args.run} at generation {st['gen']}, {st['evals']} formulas evaluated")
    else:
        st = new_state(args, tabs, meta); save(sp, st)
        law = ('c', 0.0)
        ctrl = {}
        for tg in TARGET_DEFS:
            for f in FOOTINGS:
                m = {'SPARC': G.fmask(tabs[f], 'SPARC')}
                pred = pred_of(law, (0.0, 0.0), tabs[f].X)
                ctrl[f'{tg}|{f}'] = dict(law_alone_sparc=G.mean_fam_chi2(pred, tabs[f], m))
        json.dump(dict(seed=args.seed, pop=args.pop, SINT=SINT, LAMBDA=LAMBDA, targets=TARGET_DEFS,
                       gates=G.GATES, vars=VAR_DOC, footings=Q.A0, a0_stale=Q.A0_STALE,
                       gamma_frozen=Q.GAMMA_FROZEN, gamma_band=Q.GAMMA_BAND, g2_band_R=meta['g2_band_R'],
                       g13a=meta['g13a'], dr4=meta['dr4'], gate_words=meta['gate_words'],
                       created=st['created'], sealed_counts={f: int(sum(st['split'][f])) for f in FOOTINGS},
                       law_genome_ctrl=ctrl,
                       click_rule='sealed<law AND sealed<family_means AND sealed<0.8*null_SEALED AND all |z|<=2, BOTH footings; unsealed families by their own datum test'),
                  open(os.path.join(rd, 'run_config.json'), 'w'), indent=1)
        print(f"new run {args.run}: sealed {[(f, sum(st['split'][f])) for f in FOOTINGS]}")
    rng = random.Random(); rng.setstate(st['rng'])
    keys = sorted(st['pops']); session = 0; last_save = time.time(); outq = queue.Queue()
    if not args.no_qwen:
        threading.Thread(target=qwen_worker, args=(args, deck, keys, outq, st['seed'] + st['gen']), daemon=True).start()
    while not STOP and not os.path.exists(stopf) and (args.max_gens == 0 or session < args.max_gens):
        key = keys[st['gen'] % len(keys)]; tg, f = key.split('|')
        data = subset(tabs, f, tg, 'search', st)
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
        for i, (s_, t_) in enumerate(st.get('niche', {}).get(key, [])):
            st['pops'][key][-1 - i] = t_
        st['pops'][key], best = evolve(rng, st['pops'][key], data, args, st)
        st['nulls'][key], nbest = evolve(rng, st['nulls'][key], subset(tabs, f, tg, 'search', st, null=True), args, st)
        hof = st['hof'][key]
        if not hof or best[0] < hof[-1]['search'] - 1e-6:
            ent = grade_entry(st, tabs, meta, key, best[1], best[2], nbest[1], nbest[2], best[0], nbest[0])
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

def const_dir():
    return os.path.join(LAB, 'click')

if __name__ == '__main__':
    main()
