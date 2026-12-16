#!/usr/bin/env python3
"""ACTION MONKEYS (stage 2 of instructions_from_claude/05): evolve Lagrangians, not formulas.

The genome is a scalar Lagrangian density L = a0^2 F(z, q)/(8 pi G) for one static potential, built only from
two geometric invariants:
    z = |grad Phi|^2 / a0^2     (the field's own kinetic invariant; x = sqrt z = g/a0)
    q = (r_ta / r)^3            (local mean enclosed density over the de Sitter turnaround density, i.e. the
                                 ratio of local matter curvature to Lambda curvature; q = 1 at turnaround)
and an alphabet of GEOMETRIC constants only (small rationals, pi). No constant is fitted, ever.

For each genome the static field equation is DERIVED symbolically (sympy):  div(F_z grad Phi) = 4 pi G rho_b,
so the spherical flux law is  x mu(x^2, q) = y,  mu = dF/dz,  y = g_N/a0.  q enters as a background set by
the baryons (it is not varied with Phi), so no extra source term arises at this order.
Walls (automatic kills, frozen in CRITERIA.md):
  W1 no ghost         mu > 0 on the health grid
  W2 ellipticity      mu + 2 z mu_z > 0 on the grid  (=> x mu strictly increasing => one solution per y)
  W3 Newton limit     |mu - 1| < 1e-6 at x = 1e8 for every q on the grid  (G is not rescaled)
  W4 MMR1 wall        mu with no q dependence is a single curve in y_N: MMR1 (origin f97f4708a3) showed no
                      single curve fits both footings, so it is logged and not searched further
Score: prediction log10 R = log10(nu_L(y, q) / nu_B(y)) with NO free scaling (R is the needed mass over the
form-B-law mass); per-family chi2/n with sigma^2 = sig^2 + 0.10^2, families weigh equally; ONE Lagrangian is
scored on BOTH footings (fitness = the worse footing) because one action cannot change with the footing.
A click (CRITERIA.md) is a candidate for a frozen lane, never a result. Survivors that beat the law on the
sealed third of both footings get a Lean obligation file (lean_obligations/) for the proof monkeys.
"""
import argparse, hashlib, json, math, os, pickle, queue, random, re, signal, sys, threading, time, urllib.request
import numpy as np
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(os.path.dirname(HERE), 'click'))
import click_engine_v2 as ce                                    # data loader and target families only

RUNS = os.path.join(os.path.dirname(HERE), 'action_runs')
Z, Q, P = sp.symbols('z q p', positive=True)
PHI = False                                                     # D5: --phi adds p = (V_b/c)^2, baryon potential depth (a background, like q)
CONSTS = [sp.Rational(1, 2), sp.Integer(1), sp.Integer(2), sp.Integer(3), sp.Integer(4), sp.Rational(1, 3),
          sp.pi, 2 * sp.pi, 4 * sp.pi]
UN = ['sqrt', 'log1p', 'inv', 'expm']                            # sqrt(a), log(1+a), 1/a, exp(-a)
WRAP = ['modB']                                                  # F = F_B(z m)/m: a0 -> a0/sqrt(m(q))
BI = ['add', 'sub', 'mul', 'div', 'pow']                         # pow only to a constant exponent
FOOTINGS = ['canonical', 'alt']
SINT, LAMBDA = 0.10, 0.01
FORM_B = Z - 2 * sp.sqrt(Z) + 2 * sp.log(1 + sp.sqrt(Z))        # mu = sqrt z/(1 + sqrt z): the law itself
XG = np.logspace(-4, 4, 33); QG = np.logspace(-3, 20, 231); PG = np.linspace(2, 16, 8)   # D5: q to 1e20 (Solar System); D6: p = log10(c^2/|Phi|) grid       # health grid (x, q); D1: q 11 -> 161 points (a pole at q = 6 slipped through)
STOP = False

# ---------------------------------------------------------------- genome: tuple trees -> sympy
def rand_q(rng, d):
    if d <= 0 or rng.random() < 0.3:
        r = rng.random()
        return (('p',) if PHI and r < 0.3 else ('q',)) if r < 0.6 else ('c', rng.randrange(len(CONSTS)))
    if rng.random() < 0.4: return (rng.choice(UN), rand_q(rng, d - 1))
    op = rng.choice(BI)
    if op == 'pow': return ('pow', rand_q(rng, d - 1), ('c', rng.randrange(len(CONSTS))))
    return (op, rand_q(rng, d - 1), rand_q(rng, d - 1))

def rand_tree(rng, d):
    if rng.random() < 0.4: return ('modB', rand_q(rng, rng.randint(1, 3)))   # form B with z -> z m(q): curvature-keyed a0
    if d <= 0 or rng.random() < 0.25:
        r = rng.random()
        return ('z',) if r < 0.45 else (('p',) if PHI and r < 0.55 else ('q',)) if r < 0.65 else ('c', rng.randrange(len(CONSTS)))
    if rng.random() < 0.35: return (rng.choice(UN), rand_tree(rng, d - 1))
    op = rng.choice(BI)
    if op == 'pow': return ('pow', rand_tree(rng, d - 1), ('c', rng.randrange(len(CONSTS))))
    return (op, rand_tree(rng, d - 1), rand_tree(rng, d - 1))

def to_sym(t):
    k = t[0]
    if k == 'z': return Z
    if k == 'q': return Q
    if k == 'p': return P
    if k == 'c': return CONSTS[t[1]]
    if k == 'sym': return sp.sympify(t[1], locals={'z': Z, 'q': Q, 'p': P})
    a = to_sym(t[1])
    if k == 'modB': return FORM_B.subs(Z, Z * a) / a
    if k == 'sqrt': return sp.sqrt(a)
    if k == 'log1p': return sp.log(1 + a)
    if k == 'inv': return 1 / a
    if k == 'expm': return sp.exp(-a)
    b = to_sym(t[2])
    return {'add': a + b, 'sub': a - b, 'mul': a * b, 'div': a / b, 'pow': a ** b}[k]

def nodes(t, p=()):
    yield p, t
    if t[0] in UN + BI + WRAP:
        for i, c in enumerate(t[1:], 1): yield from nodes(c, p + (i,))

def put(t, p, new):
    if not p: return new
    l = list(t); l[p[0]] = put(t[p[0]], p[1:], new); return tuple(l)

def mutate(rng, t):
    ps = [p for p, s in nodes(t) if s[0] != 'sym']
    if ps: return put(t, rng.choice(ps), rand_tree(rng, rng.randint(0, 3)))
    op = rng.choice(['add', 'mul', 'pow', 'modB'])                # D5: a Qwen ('sym') genome evolves by composition
    if op == 'pow': return ('pow', t, ('c', rng.randrange(len(CONSTS))))
    if op == 'modB': return ('modB', rand_q(rng, 2))
    return (op, t, rand_tree(rng, 2))

def cross(rng, a, b):
    pa = [p for p, s in nodes(a) if s[0] != 'sym']; sb = [s for _, s in nodes(b)]
    return put(a, rng.choice(pa), rng.choice(sb)) if pa else b

# ---------------------------------------------------------------- derivation + walls (cached per expression)
CACHE = {}
class SlowGenome(Exception): pass
def _alarm(sig, frm): raise SlowGenome()

def derive(t):
    old = signal.signal(signal.SIGALRM, _alarm); signal.alarm(10)    # D8: a genome that takes > 10 s is dead (a1 hung 28 min on one)
    try: return _derive(t)
    except SlowGenome:
        return None, dict(wall='W7 derivation over 10 s', F='?', n_ops=99)
    except Exception as ex:                                       # any sympy/mpmath failure on a genome is a dead genome
        return None, dict(wall='derive: ' + type(ex).__name__, F='?', n_ops=99)
    finally:
        try:
            signal.alarm(0); signal.signal(signal.SIGALRM, old)
        except SlowGenome:            # D13: an alarm delivered at the boundary (the result already exists) is dropped
            signal.alarm(0); signal.signal(signal.SIGALRM, old)

def has_var(t):
    if t[0] in ('z', 'q', 'p'): return True
    if t[0] == 'sym': return True
    if t[0] == 'c': return False
    return any(has_var(c) for c in t[1:])

def composite_const(t):
    """D3: a constant must be ONE alphabet atom. A variable-free subtree with an operation (2*2*55, 4*pi/3 ...) is a fit."""
    if t[0] in ('z', 'q', 'p', 'c'): return False
    if t[0] == 'sym':
        F = sp.sympify(t[1], locals={'z': Z, 'q': Q, 'p': P})
        return any(abs(float(a)) > 4 * math.pi + 1e-9 or (a.is_Rational and a.q > 4) for a in F.atoms(sp.Number))
    if not has_var(t): return True                                # any variable-free operation, pow included
    if t[0] == 'pow' and t[2][0] != 'c': return True              # an exponent must be one alphabet atom
    if t[0] == 'pow' and t[1][0] in ('pow', 'sqrt'): return True   # D7: stacked powers build exponents like 9/64, 1/72
    return any(composite_const(c) for c in t[1:])

def n_consts(t):
    if t[0] == 'c': return 1
    if t[0] in ('z', 'q', 'p', 'sym'): return 0
    return sum(n_consts(c) for c in t[1:])

def tsize(t): return 1 if t[0] in ('z', 'q', 'p', 'c', 'sym') else 1 + sum(tsize(c) for c in t[1:])

def _derive(t):
    if tsize(t) > 40: return None, dict(wall='W6 genome too large', F='?', n_ops=99)       # D4: memory guard
    if composite_const(t): return None, dict(wall='W5 composite constant', F='?', n_ops=99)
    """Returns (key, info). info has 'wall' (str or None), 'mu' callable, F/mu strings, n_ops."""
    try:
        F = to_sym(t)
    except Exception as ex:
        return None, dict(wall='parse: ' + str(ex)[:60])
    if F.count_ops() > 400: return None, dict(wall='W6 expression too large', F='?', n_ops=99)  # D4
    key = sp.srepr(F)
    if key in CACHE: return key, CACHE[key]
    info = dict(F=str(F), n_ops=int(sp.count_ops(F)) + 1 + 2 * n_consts(t), wall=None)   # D3: +0.02 per constant atom
    try:
        if not F.has(Z): info['wall'] = 'no z: no field'
        else:
            mu = sp.diff(F, Z); ell = mu + 2 * Z * sp.diff(mu, Z)
            info['mu'] = str(mu)
            fm = sp.lambdify((Z, Q, P), mu, 'numpy'); fe = sp.lambdify((Z, Q, P), ell, 'numpy')
            xx, qq, pp = np.meshgrid(XG, QG, PG)
            with np.errstate(all='ignore'):
                m = np.broadcast_to(np.asarray(fm(xx ** 2, qq, pp), dtype=complex), xx.shape)
                e = np.broadcast_to(np.asarray(fe(xx ** 2, qq, pp), dtype=complex), xx.shape)
                qN, pN = np.meshgrid(QG, PG); mN = np.broadcast_to(np.asarray(fm(1e16, qN, pN), dtype=complex), qN.shape)
            if not (np.all(np.isfinite(m)) and np.all(np.abs(m.imag) < 1e-12) and np.all(m.real > 0)): info['wall'] = 'W1 ghost'
            elif not (np.all(np.isfinite(e)) and np.all(np.abs(e.imag) < 1e-12) and np.all(e.real > 0)): info['wall'] = 'W2 not elliptic'
            elif not (np.all(np.isfinite(mN)) and np.all(np.abs(mN - 1) < 1e-6)): info['wall'] = 'W3 Newton limit'
            elif not (mu.has(Q) or mu.has(P)): info['wall'] = 'W4 single curve in y (MMR1)'; info['mu_f'] = fm
            else: info['mu_f'] = fm
    except Exception as ex:
        info['wall'] = 'derive: ' + str(ex)[:60]
    CACHE[key] = info
    if len(CACHE) > 20000: CACHE.clear()
    return key, info

def solve_x(fm, y, q):
    """x mu(x^2, q) = y, x mu strictly increasing (W2): bisection in log x."""
    lo = np.full_like(y, -8.0); hi = np.full_like(y, 12.0)
    for _ in range(64):
        mid = 0.5 * (lo + hi); x = 10 ** mid
        with np.errstate(all='ignore'):
            v = x * np.real(np.asarray(fm(x * x, q[0], q[1]), dtype=complex))
        up = v > y; hi = np.where(up, mid, hi); lo = np.where(up, lo, mid)
    return 10 ** (0.5 * (lo + hi))

def nu_B(y): return 0.5 + np.sqrt(0.25 + 1 / y)

def predict(info, y, q):
    if info.get('wall') and not info['wall'].startswith('W4'): return None
    with np.errstate(all='ignore'):
        p = np.log10(solve_x(info['mu_f'], y, q) / y / nu_B(y))
    return p if np.all(np.isfinite(p)) else None

def chi(p, yv, e, fam):
    w = 1 / (e ** 2 + SINT ** 2); r2 = (yv - p) ** 2 * w
    return float(np.mean([np.mean(r2[fam == k]) for k in np.unique(fam)]))

# ---------------------------------------------------------------- data, split, scoring
TARGETS = ce.TARGET_DEFS
ROWS = 'mmr1'; PVAR = 'depth'
FIT = 'chi'; MAX_OPS = 0; BEST_TXT = ''                        # D11: --fit click, --max-ops cap (W8), Qwen sees the incumbent                                    # D9: --rows xcop uses X-COP radial profiles; --pvar comp puts log Mgas/Mstar in p

def load():
    if ROWS == 'xcop': return load_xcop()
    tabs = ce.load_tables(); out = {}
    for f in FOOTINGS:
        X, yv, e, fam = tabs[f]
        out[f] = dict(y=10 ** X[:, 2], q=np.vstack([(10 ** X[:, 4]) ** -3.0, -2 * np.log10(10 ** X[:, 3] / 299792.458)]), R=yv, e=e, fam=fam)
    return out

def sparc_comp():
    """D10: per-galaxy log10(1.33 M_HI / (0.5 L[3.6])) from SPARC_Lelli2016c.mrt, in MMR1's SPARC row order."""
    comp = {}
    for l in open(os.path.join(HERE, '..', '..', '..', 'real_research', 'data', 'SPARC_Lelli2016c.mrt')).read().splitlines():
        c = l.split()
        if len(c) >= 18 and c[1].isdigit():
            try: comp[c[0]] = math.log10(1.33 * float(c[13]) / (0.5 * float(c[7])))
            except (ValueError, ZeroDivisionError): pass
    names = [r['name'] for r in json.load(open(os.path.join(HERE, '..', 'click', 'data_mmr1.json')))['canonical'] if r['set'] == 'SPARC']
    return np.array([comp[n] for n in names])

def load_xcop():
    global SPARC_COMP; SPARC_COMP = sparc_comp()
    """SPARC rows from MMR1 (the guard) + X-COP radial-profile rows (build_xcop_profiles.py). Sealing is by cluster."""
    tabs = ce.load_tables(); P = json.load(open(os.path.join(HERE, 'data_xcop_profiles.json'))); out = {}
    for f in FOOTINGS:
        X, yv, e, fam = tabs[f]; k = fam == 'SPARC'; rows = P[f]
        y = np.concatenate([10 ** X[k, 2], [r['yN'] for r in rows]])
        q = np.concatenate([(10 ** X[k, 4]) ** -3.0, [r['q'] for r in rows]])
        sd = np.concatenate([-2 * np.log10(10 ** X[k, 3] / 299792.458), [r['depth'] for r in rows]])
        if PVAR == 'comp': sd = np.concatenate([SPARC_COMP, [r['comp'] for r in rows]])   # D10: real SPARC log(1.33 MHI / 0.5 L3.6), not the constant 3
        out[f] = dict(y=y, q=np.vstack([q, sd]), R=np.concatenate([yv[k], np.log10([r['R'] for r in rows])]),
                      e=np.concatenate([e[k], [r['sig'] for r in rows]]), fam=np.array(['SPARC'] * int(k.sum()) + ['XCOP-P'] * len(rows)),
                      grp=np.array([f'S{i}' for i in range(int(k.sum()))] + [r['group'] for r in rows]))
    return out

def make_split(D, seed):
    rng = random.Random(seed); sp_ = {}; sh = {}
    for f in FOOTINGS:
        fam = D[f]['fam']; sealed = np.zeros(len(fam), bool); perm = np.arange(len(fam))
        for k in np.unique(fam):
            idx = sorted(np.where(fam == k)[0].tolist()); rng.shuffle(idx)
            if 'grp' in D[f]:                                       # D9: seal whole groups (clusters), a third of them
                gs = sorted(set(D[f]['grp'][idx])); rng.shuffle(gs); sg = set(gs[:max(1, len(gs) // 3)])
                sealed[[i for i in idx if D[f]['grp'][i] in sg]] = True
            elif len(idx) >= 3: sealed[idx[:len(idx) // 3]] = True
            s2 = idx[:]; rng.shuffle(s2); perm[idx] = s2
        sp_[f] = sealed; sh[f] = perm
    return sp_, sh

def part(D, f, tg, half, st, null=False):
    d = D[f]; m = np.isin(d['fam'], TARGETS[tg]) & (st['split'][f] if half == 'sealed' else ~st['split'][f])
    R = d['R'][st['shuffle'][f]] if null else d['R']
    return d['y'][m], d['q'][:, m], R[m], d['e'][m], d['fam'][m]

def fitness(t, D, tg, st, null=False, half='search'):
    key, info = derive(t); st['evals'] += 1
    if info.get('wall') and not info['wall'].startswith('W4'): return 1e9, key, info
    if MAX_OPS and info['n_ops'] > MAX_OPS: return 1e9, key, info                     # D11 W8: hard size cap
    worst = 0.0
    for f in FOOTINGS:
        y, q, R, e, fam = part(D, f, tg, half, st, null)
        p = predict(info, y, q)
        if p is None: return 1e9, key, info
        c = chi(p, R, e, fam)
        if FIT == 'click':                                                            # D11: score the click's own terms, this half only
            w = 1 / (e ** 2 + SINT ** 2); mk = {k: np.sum((w * R)[fam == k]) / np.sum(w[fam == k]) for k in np.unique(fam)}
            bar = chi(np.array([mk[k] for k in fam]), R, e, fam); r = (R - p) / np.sqrt(e ** 2 + SINT ** 2)
            zmax = max(abs(np.mean(r[fam == k])) * math.sqrt((fam == k).sum()) for k in np.unique(fam))
            c = c / bar + max(0.0, zmax - 1.5) ** 2
        worst = max(worst, c)
    pen = 0.5 if (info.get('wall') or '').startswith('W4') else 0.0   # W4 kept alive only as stepping stones
    return worst + LAMBDA * info['n_ops'] + pen, key, info

def evolve(rng, pop, D, tg, st, null, npop):
    sc = sorted(((fitness(t, D, tg, st, null)[0], i, t) for i, t in enumerate(pop)), key=lambda z: (z[0], z[1]))
    el = [z[2] for z in sc[:max(2, npop // 10)]]
    def tour(): return min(rng.sample(sc, 4), key=lambda z: (z[0], z[1]))[2]
    nx = list(el)
    while len(nx) < npop:
        r = rng.random()
        nx.append(mutate(rng, tour()) if r < 0.45 else cross(rng, tour(), tour()) if r < 0.9 else rand_tree(rng, 4))
    return nx, sc[0]

# ---------------------------------------------------------------- Qwen 4: geometric idea cards -> F(z, q)
CARDS = [
    ('AQUAL', 'a kinetic function F(z) of the field gradient alone (Bekenstein-Milgrom); form B is F = z - 2 sqrt z + 2 log(1+sqrt z)'),
    ('BORN-INFELD', 'a square-root kinetic term like sqrt(1+z) that caps the field strength'),
    ('DE-SITTER', 'the de Sitter horizon sets a0; q = (r_ta/r)^3 measures how far the local curvature sits above Lambda'),
    ('HORIZON-ENTROPY', 'area/entropy terms: log(1+...) of a curvature ratio, as in horizon thermodynamics'),
    ('DISFORMAL', 'the kinetic invariant is weighted by the matter curvature: z multiplied or divided by a power of q'),
    ('TWO-SCALE', 'a crossover between two regimes keyed by q (dense centres) rather than by z alone'),
    ('UNRUH', 'acceleration temperature ~ sqrt z compared with the de Sitter temperature ~ 1: ratios of sqrt z and q^(1/3)'),
    ('MMR1-WALL', 'a law of z alone is a single curve in y_N and is already excluded; q must enter'),
]
def ask_qwen(rng, url, model, timeout=900):   # D2: 180 -> 900 s (Ollama is shared with the click monkeys)
    cs = rng.sample(CARDS, 3)
    prompt = ("Write ONE Lagrangian kinetic function F(z, q) for a static gravitational potential. z = |grad Phi|^2/a0^2 "
              "(dimensionless), q = (r_ta/r)^3 (local density over the de Sitter turnaround density, q >= 1 inside systems). "
              + ("p = log10(c^2/|Phi_b|), how shallow the baryons' potential is (about 8 in faint galaxies, 7.6 in spirals, 6.2 in lenses, 5.5 in clusters, 12 for wide binaries). " if PHI else "")
              + "The field law is x*dF/dz = y_N/a0 with x = sqrt z. Requirements: dF/dz -> 1 when z is huge (Newton); "
              "dF/dz > 0 and dF/dz + 2 z d2F/dz2 > 0 (no ghost, elliptic); F must depend on q. Use ONLY z, q, the numbers "
              "1/2 1 2 3 4 1/3 pi, + - * / **, sqrt(), log(), exp(). No fitted decimals. Massive dense centres need about "
              "1.5-2.5x more pull than form B; ordinary galaxies need form B. Combine these ideas:\n"
              + "\n".join(f"- {a}: {b}" for a, b in cs)
              + (("\nCURRENT BEST (improve it with ONE small edit; keep it short, under 30 operations): " + BEST_TXT) if BEST_TXT else "")
              + "\nBefore answering, check dF/dz > 0 and dF/dz + 2 z d2F/dz2 > 0 for all z > 0. Plain ASCII only (* not x or ·; - not −; no a0)."
              + "\nReply with exactly two lines:\nWHY: <one sentence>\nF: <expression>")
    body = json.dumps({'model': model, 'prompt': prompt, 'stream': False, 'options': {'temperature': 1.0, 'num_ctx': 8192}}).encode()
    req = urllib.request.Request(url.rstrip('/') + '/api/generate', data=body, headers={'Content-Type': 'application/json'})
    txt = json.load(urllib.request.urlopen(req, timeout=timeout)).get('response', '')
    why = next((l.split(':', 1)[1].strip() for l in txt.splitlines() if l.strip().upper().startswith('WHY')), '')
    fl = next((l.split(':', 1)[1].strip() for l in txt.splitlines() if l.strip().upper().startswith('F:')), '')
    return [a for a, _ in cs], why, fl.strip('` ')

SAFE = re.compile(r'^[zqp0-9+\-*/(). ]*$')
def qwen_tree(s):
    s = s.splitlines()[0] if s else s
    for a, b in (('·', '*'), ('×', '*'), ('−', '-'), ('–', '-'), ('$', ''), ('\\', '')): s = s.replace(a, b)   # D11: format-only fixes
    s2 = re.sub(r'^\s*F\s*(\([^)]*\))?\s*=\s*', '', s).replace('^', '**')   # D5: strip a leading 'F(z,q) ='
    if not SAFE.match(re.sub(r'\b(sqrt|log|exp|pi)\b', '', s2)): raise ValueError('disallowed token')
    if re.search(r'\d\.\d', s2): raise ValueError('fitted decimal')
    return ('sym', s2)

def qwen_worker(args, outq, seed):
    rng = random.Random(seed)
    while not STOP:
        try:
            ids, why, fl = ask_qwen(rng, args.ollama, args.model); outq.put(dict(cards=ids, why=why, F=fl))
        except Exception as ex:
            outq.put(dict(error=str(ex)[:200])); time.sleep(120 if 'onnect' in str(ex) or 'refused' in str(ex) else 5)

# ---------------------------------------------------------------- run
MEM_CAP_GB = 4.0
def mem_watchdog(rd):
    """D4: a1 grew to 319 GB (swap filled the disk). Above MEM_CAP_GB of resident memory, log and exit at once;
    at most the last 15 s of work since the periodic save is lost."""
    while True:
        time.sleep(5)
        try: rss = int(os.popen(f'ps -o rss= -p {os.getpid()}').read().strip() or 0) / 1048576
        except Exception: continue
        if rss > MEM_CAP_GB:
            log(rd, 'memory_kill.jsonl', dict(t=time.strftime('%H:%M:%S'), rss_gb=round(rss, 2)))
            print(f'\n[memory guard: {rss:.1f} GB > {MEM_CAP_GB} GB, exiting; restart to resume]', flush=True); os._exit(3)

def on_signal(s, f):
    global STOP; STOP = True; print('\n[stop requested: saving]', flush=True)

def log(rd, name, obj):
    with open(os.path.join(rd, name), 'a') as fh: fh.write(json.dumps(obj) + '\n')

def lean_obligation(rd, ent):
    h = hashlib.sha1(ent['F'].encode()).hexdigest()[:10]; d = os.path.join(rd, 'lean_obligations'); os.makedirs(d, exist_ok=True)
    p = os.path.join(d, f'{h}.md')
    if os.path.exists(p): return
    open(p, 'w').write(
        f"# Lean obligation {h} (for the proof monkeys; nothing here is proved)\n\n"
        f"Lagrangian F(z, q) = {ent['F']}\nmu = dF/dz = {ent['mu']}\n\n"
        "Statements to prove in Lean (Mathlib, no sorry, standard axioms only):\n"
        "1. `HasDerivAt (fun z => F z q) (mu z q) z` for z > 0, q >= 1 (the field law is the action's equation).\n"
        "2. `0 < mu z q` for z > 0, q >= 1 (no ghost).\n"
        "3. `0 < mu z q + 2 * z * deriv (fun z => mu z q) z` (ellipticity; unique x for each y).\n"
        "4. `Tendsto (fun z => mu z q) atTop (nhds 1)` (Newton limit, G not rescaled).\n"
        "5. a failing twin: the same statements with the sign of the q term flipped must fail one of 2-4.\n\n"
        f"Numbers at freeze: {json.dumps({k: ent[k] for k in ('target', 'sealed', 'law', 'fam') if k in ent})}\n")

def save_state(st, path):
    """Atomic: write a temp file then rename, so a kill mid-write never leaves a truncated state.pkl."""
    with open(path + '.tmp', 'wb') as fh: pickle.dump(st, fh)
    os.replace(path + '.tmp', path)

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--run', required=True); ap.add_argument('--pop', type=int, default=60)
    ap.add_argument('--seed', type=int, default=20261214); ap.add_argument('--no-qwen', action='store_true')
    ap.add_argument('--phi', action='store_true'); ap.add_argument('--model', default='qwen4:latest'); ap.add_argument('--max-gens', type=int, default=0)
    ap.add_argument('--ollama', default=os.environ.get('OLLAMA_URL', 'http://localhost:11434'))
    ap.add_argument('--fit', default='chi', choices=['chi', 'click']); ap.add_argument('--max-ops', type=int, default=0)
    ap.add_argument('--rows', default='mmr1', choices=['mmr1', 'xcop']); ap.add_argument('--pvar', default='depth', choices=['depth', 'comp'])
    args = ap.parse_args(); global PHI, ROWS, PVAR, TARGETS; PHI = args.phi; ROWS = args.rows; PVAR = args.pvar
    global FIT, MAX_OPS; FIT = args.fit; MAX_OPS = args.max_ops
    if ROWS == 'xcop': TARGETS = {'XCOP-P': ['SPARC', 'XCOP-P']}
    signal.signal(signal.SIGINT, on_signal); signal.signal(signal.SIGTERM, on_signal)
    rd = os.path.join(RUNS, args.run); os.makedirs(rd, exist_ok=True)
    spth = os.path.join(rd, 'state.pkl'); stopf = os.path.join(rd, 'STOP')
    if os.path.exists(stopf): os.remove(stopf)
    D = load()
    if os.path.exists(spth):
        st = pickle.load(open(spth, 'rb')); print(f"resuming {args.run} at generation {st['gen']}")
        for tg in list(st['best']):                               # walls may have tightened (D1): re-check the incumbents
            w = derive(('sym', st['best'][tg]['F']))[1].get('wall')
            if w and not w.startswith('W4'): print(f'  {tg}: incumbent now hits {w}; dropped'); del st['best'][tg]
    else:
        rng0 = random.Random(args.seed); split, shuf = make_split(D, args.seed)
        seed_B = ('sym', str(FORM_B))
        st = dict(gen=0, evals=0, qwen_calls=0, qwen_ok=0, split=split, shuffle=shuf, pops={}, nulls={}, best={}, niche=[],
                  walls={}, created=time.strftime('%Y-%m-%d %H:%M:%S'))
        for tg in TARGETS:
            st['pops'][tg] = [seed_B] + [rand_tree(rng0, rng0.randint(1, 4)) for _ in range(args.pop - 1)]
            st['nulls'][tg] = [seed_B] + [rand_tree(rng0, rng0.randint(1, 4)) for _ in range(args.pop - 1)]
        st['rng'] = rng0.getstate()
        # controls: form B itself must reproduce the click engine's 'law' column (prediction 0 everywhere)
        ctrl = {}
        for tg in TARGETS:
            for f in FOOTINGS:
                y, q, R, e, fam = part(D, f, tg, 'sealed', st)
                ctrl[f'{tg}|{f}'] = dict(form_B=chi(predict(derive(seed_B)[1], y, q), R, e, fam), law=chi(np.zeros_like(R), R, e, fam))
        json.dump(dict(seed=args.seed, pop=args.pop, created=st['created'], controls=ctrl,
                       sealed={f: int(st['split'][f].sum()) for f in FOOTINGS}), open(os.path.join(rd, 'run_config.json'), 'w'), indent=1)
        save_state(st, spth); print(f'new run {args.run}; form-B control written to run_config.json')
    threading.Thread(target=mem_watchdog, args=(rd,), daemon=True).start()
    rng = random.Random(); rng.setstate(st['rng']); tgs = sorted(TARGETS); outq = queue.Queue(); last = time.time(); session = 0
    if not args.no_qwen: threading.Thread(target=qwen_worker, args=(args, outq, st['gen'] + 7), daemon=True).start()
    while not STOP and not os.path.exists(stopf) and (args.max_gens == 0 or session < args.max_gens):
        tg = tgs[st['gen'] % len(tgs)]
        while True:
            try: m = outq.get_nowait()
            except queue.Empty: break
            st['qwen_calls'] += 1
            if 'error' in m: log(rd, 'qwen.jsonl', dict(gen=st['gen'], **m)); continue
            try:
                t = qwen_tree(m['F']); _, info = derive(t); st['qwen_ok'] += 1
                sc = {g: fitness(t, D, g, st)[0] for g in tgs}
                log(rd, 'qwen.jsonl', dict(gen=st['gen'], cards=m['cards'], why=m['why'], F=m['F'], wall=info.get('wall'), scores=sc))
                if not info.get('wall'): st['niche'] = sorted(st['niche'] + [(min(sc.values()), t)], key=lambda z: z[0])[:6]
            except Exception as ex:
                log(rd, 'qwen.jsonl', dict(gen=st['gen'], F=m.get('F'), error=str(ex)[:150]))
        for i, (_, t) in enumerate(st['niche']): st['pops'][tg][-1 - i] = t
        st['pops'][tg], best = evolve(rng, st['pops'][tg], D, tg, st, False, args.pop)
        st['nulls'][tg], nb = evolve(rng, st['nulls'][tg], D, tg, st, True, args.pop)
        _, info = derive(best[2]); prev = st['best'].get(tg)
        if (prev is None or best[0] < prev['search'] - 1e-6) and best[0] < 1e8:
            ent = dict(gen=st['gen'], target=tg, search=best[0], null_search=nb[0], F=info['F'], mu=info.get('mu'),
                       wall=info.get('wall'), n_ops=info['n_ops'], sealed={}, law={}, fam={}, null_sealed={}, family_z={})
            for f in FOOTINGS:
                y, q, R, e, fam = part(D, f, tg, 'sealed', st); p = predict(info, y, q)
                ent['sealed'][f] = chi(p, R, e, fam); ent['law'][f] = chi(np.zeros_like(R), R, e, fam)
                ys, qs, Rs, es, fs = part(D, f, tg, 'search', st); w = 1 / (es ** 2 + SINT ** 2)
                mu_k = {k: float(np.sum((w * Rs)[fs == k]) / np.sum(w[fs == k])) for k in np.unique(fs)}
                ent['fam'][f] = chi(np.array([mu_k.get(k, 0.0) for k in fam]), R, e, fam)
                _, _, Rn, _, _ = part(D, f, tg, 'sealed', st, null=True)
                ent['null_sealed'][f] = chi(predict(derive(nb[2])[1], y, q), Rn, e, fam) if predict(derive(nb[2])[1], y, q) is not None else None
                sg = np.sqrt(e ** 2 + SINT ** 2); r = (R - p) / sg
                ent['family_z'][f] = {k: float(np.mean(r[fam == k]) * math.sqrt((fam == k).sum())) for k in np.unique(fam)}
            ent['click'] = bool(not ent['wall'] and all(
                ent['sealed'][f] < ent['fam'][f] and ent['sealed'][f] < ent['law'][f]
                and (ent['null_sealed'][f] is None or ent['sealed'][f] < 0.8 * ent['null_sealed'][f])
                and all(abs(v) <= 2 for v in ent['family_z'][f].values()) for f in FOOTINGS))
            st['best'][tg] = ent; log(rd, 'hall_of_fame.jsonl', ent)
            global BEST_TXT
            if len(ent['F']) < 300: BEST_TXT = (f"F = {ent['F']}; failing: " + ", ".join(f"{f} family z {k} {v:+.1f}" for f in FOOTINGS
                                                for k, v in ent['family_z'][f].items() if abs(v) > 2)) if not ent['wall'] else ''
            if not ent['wall'] and all(ent['sealed'][f] < ent['law'][f] for f in FOOTINGS): lean_obligation(rd, ent)
        st['gen'] += 1; session += 1
        if time.time() - last > 15:
            st['rng'] = rng.getstate(); save_state(st, spth); last = time.time()
        if st['gen'] % 60 == 0:
            print(f"gen {st['gen']} evals {st['evals']} qwen {st['qwen_ok']}/{st['qwen_calls']} | {tg} best {best[0]:.3f} null {nb[0]:.3f}", flush=True)
    st['rng'] = rng.getstate(); save_state(st, spth); print(f"saved at generation {st['gen']}")

if __name__ == '__main__':
    main()
