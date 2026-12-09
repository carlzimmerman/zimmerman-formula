#!/usr/bin/env python3
"""SR_SCREEN -- parse, audit and exactly re-score candidate expressions.

No sympy rewriting: the expression string is parsed with Python's ast, so
*every numeric literal is preserved exactly as written* and the parameter count
is unambiguous.

Counting rule (the lane's audit):
  * one fitted parameter = one numeric literal in the expression,
  * EXCEPT an integer exponent in a power (x**2, x**3): that is an operator,
  * unary minus is not a literal (it is part of the signed literal when written
    as one, and a sign elsewhere).
  * variables are u = log10 T and g = log10 g_ext; PySR expressions are written
    in U = u+25, G = g+10.5 and the shift is substituted exactly at evaluation.
"""
import ast
import copy
import math

import numpy as np

import screen_lib as S
from anchor_bands import anchor_bands

NAMESPACE = {
    'exp': np.exp, 'log': np.log, 'log10': np.log10, 'sqrt': np.sqrt, 'abs': np.abs,
    'tanh': np.tanh, 'sin': np.sin, 'cos': np.cos,
    'sigmoid': lambda z: 1.0 / (1.0 + np.exp(-np.clip(z, -300.0, 300.0))),
    'inv': lambda z: 1.0 / z, 'square': lambda z: z ** 2, 'cube': lambda z: z ** 3,
    'max': np.maximum, 'min': np.minimum, 'pi': math.pi, 'e': math.e,
}


# ------------------------------------------------------------------ AST tools
def _match_paren(s, i):
    """s[i] == '(' -> index of the matching ')'."""
    depth = 0
    for j in range(i, len(s)):
        if s[j] == '(':
            depth += 1
        elif s[j] == ')':
            depth -= 1
            if depth == 0:
                return j
    return -1


def _prev_ns(s, i):
    i -= 1
    while i >= 0 and s[i] == ' ':
        i -= 1
    return i


def _try_pow_form(out, k):
    """If out[k:] is 'exp(-X))**e' inside '(1 + ...)', return (open_idx, exp_close, expo, end)."""
    import re as _re
    eclose = _match_paren(out, k + 3)
    if eclose < 0:
        return None
    j = eclose + 1
    while j < len(out) and out[j] == ' ':
        j += 1
    if j >= len(out) or out[j] != ')':
        return None
    j += 1
    while j < len(out) and out[j] == ' ':
        j += 1
    if not out.startswith('**', j):
        return None
    j += 2
    while j < len(out) and out[j] == ' ':
        j += 1
    if j < len(out) and out[j] == '(':
        close = _match_paren(out, j)
        if close < 0:
            return None
        expo = out[j + 1:close].strip()
        end = close + 1
    else:
        m = _re.match(r'-?[0-9.]+', out[j:])
        if not m:
            return None
        expo = m.group(0)
        end = j + m.end()
    j1 = _prev_ns(out, k)
    j2 = _prev_ns(out, j1 + 1) if False else _prev_ns(out, j1)
    j3 = _prev_ns(out, j2)
    if not (j3 >= 0 and out[j3] == '(' and out[j2] == '1' and out[j1] == '+'):
        return None
    return j3, eclose, expo, end


def normalize_sigmoid(s):
    """Rewrite the literal 1/(1+exp(-X)) as sigmoid(X).

    A sigmoid is an OPERATOR in this grammar; its two 1s are normalisation, not
    fitted parameters.  PySR prints the mapped sympy form, so the rewrite is
    applied before the parameter audit.  Textual, balanced-paren aware.
    """
    import re as _re
    s = str(s).replace('Abs(', 'abs(')
    # sympy writes negation as '- 1*(...)'; the 1 is normalisation, not a constant
    s = _re.sub(r'(?<![0-9.])1\*\(', '(', s)
    out = s
    changed = True
    while changed:
        changed = False
        k = out.find('exp(')
        while k != -1:
            eclose = _match_paren(out, k + 3)
            if eclose == -1:
                break
            arg = out[k + 4:eclose].strip()
            pf = _try_pow_form(out, k)
            if pf is not None and arg.startswith('-'):
                sidx, eclose2, expo, end = pf
                inner = arg[1:].strip()
                if inner.startswith('1*'):
                    inner = inner[2:].strip()
                while inner.startswith('(') and _match_paren(inner, 0) == len(inner) - 1:
                    inner = inner[1:-1]
                es = expo.strip()
                power = ('**' + es[1:].strip()) if es.startswith('-') else ('**(-' + es + ')')
                out = out[:sidx] + 'sigmoid(' + inner + ')' + power + out[end:]
                changed = True
                break
            j = _prev_ns(out, k)              # '+'
            j1 = _prev_ns(out, j)             # '1'
            j2 = _prev_ns(out, j1)            # '('
            j3 = _prev_ns(out, j2)            # '/'
            j4 = _prev_ns(out, j3)            # '1'
            ok = (j >= 0 and out[j] == '+' and out[j1] == '1' and out[j2] == '('
                  and out[j3] == '/' and out[j4] == '1')
            jx = eclose + 1
            while jx < len(out) and out[jx] == ' ':
                jx += 1
            ok = ok and jx < len(out) and out[jx] == ')'
            if ok and arg.startswith('-'):
                inner = arg[1:].strip()
                if inner.startswith('1*'):
                    inner = inner[2:].strip()
                while inner.startswith('(') and _match_paren(inner, 0) == len(inner) - 1:
                    inner = inner[1:-1]
                # (1 + exp(-X))**(-n)  ->  sigmoid(X)**n   (sigmoid is an operator)
                tail = out[jx + 1:]
                power = ''
                if tail.startswith('**('):
                    close = _match_paren(tail, 2)
                    expo = tail[3:close].strip()
                    if expo.startswith('-'):
                        power = '**' + expo[1:].strip()
                        tail = tail[close + 1:]
                elif tail.startswith('**-'):
                    import re as _re
                    m2 = _re.match(r'\*\*-([0-9.]+)', tail)
                    if m2:
                        power = '**' + m2.group(1)
                        tail = tail[m2.end():]
                out = out[:j4] + 'sigmoid(' + inner + ')' + power + tail
                changed = True
                break
            k = out.find('exp(', k + 4)
    return out


def parse(expr_str):
    return ast.parse(normalize_sigmoid(expr_str), mode='eval')


# Declared operators that are exponents in the grammar: inv (x**-1), square
# (x**2), cube (x**3).  ANY OTHER exponent is a numeric literal and counts as a
# fitted parameter -- the same rule that makes the band-pass's boxiness m a
# parameter.  Without this an arbitrary x**27 would be free while m=15 is not.
OP_EXPONENTS = (-1, 2, 3)


def _is_int_exponent(node):
    return (isinstance(node, ast.Constant) and isinstance(node.value, int)
            and not isinstance(node.value, bool) and node.value in OP_EXPONENTS)


def const_nodes(tree):
    """All numeric-literal nodes, in source order, skipping integer exponents."""
    out = []

    def walk(n, skip=False):
        if skip:
            return
        if isinstance(n, ast.Constant) and isinstance(n.value, (int, float)) and not isinstance(n.value, bool):
            out.append(n)
            return
        if isinstance(n, ast.BinOp) and isinstance(n.op, ast.Pow):
            walk(n.left)
            walk(n.right, skip=_is_int_exponent(n.right))
            return
        if isinstance(n, ast.UnaryOp):
            walk(n.operand)
            return
        for ch in ast.iter_child_nodes(n):
            walk(ch)
    walk(tree.body)
    return out


def count_params(tree):
    return len(const_nodes(tree))


class _Repl(ast.NodeTransformer):
    def __init__(self, skip_ids, names):
        self.n = 0
        self.names = names

    def visit_Constant(self, node):
        if isinstance(node.value, (int, float)) and not isinstance(node.value, bool):
            return ast.copy_location(ast.Name(id=self.names[self.n], ctx=ast.Load()), node)
        return node

    def visit_BinOp(self, node):
        self.generic_visit(node)
        return node


def _replace_consts(tree, names):
    tr = _Repl(set(), names)
    new = copy.deepcopy(tree)
    # manual walk that respects integer exponents
    def walk(n):
        if isinstance(n, ast.BinOp) and isinstance(n.op, ast.Pow):
            n.left = walk(n.left)
            if not _is_int_exponent(n.right):
                n.right = walk(n.right)
            return n
        if isinstance(n, ast.Constant) and isinstance(n.value, (int, float)) and not isinstance(n.value, bool):
            nm = names[tr.n] if tr.n < len(names) else f'__c{tr.n}'
            tr.n += 1
            return ast.copy_location(ast.Name(id=nm, ctx=ast.Load()), n)
        for fld in ('left', 'right', 'operand', 'body'):
            if hasattr(n, fld):
                setattr(n, fld, walk(getattr(n, fld)))
        if isinstance(n, ast.Call):
            n.args = [walk(a) for a in n.args]
        return n
    return walk(new)


def compile_expr(tree, names=()):
    code = compile(tree, '<screen>', 'eval')
    ns = dict(NAMESPACE)
    for nm in names:
        ns.setdefault(nm, 0.0)
    return code, ns


def compile_fast(tree, names):
    """Compile the tree once with the constants as free names c0,c1,..."""
    t2 = _replace_consts(tree, names)
    code = compile(t2, '<screen>', 'eval')
    return code, dict(NAMESPACE)


def fun_fast(code, base, names, shift=True):
    def f(u, g, cvals=None):
        uu = np.asarray(u, float)
        gg = np.asarray(g, float)
        U = uu + (25.0 if shift else 0.0) + 0.0 * gg
        G = gg + (10.5 if shift else 0.0) + 0.0 * uu
        loc = dict(base)
        loc['U'] = U
        loc['G'] = G
        if cvals:
            for n, v in zip(names, cvals):
                loc[n] = float(v)
        with np.errstate(all='ignore'):
            out = eval(code, {'__builtins__': {}}, loc)
        return np.asarray(out, float)
    return f


def to_fun(tree, consts=None, shift=True):
    atoms = const_nodes(tree)
    consts = [float(a.value) for a in atoms] if consts is None else [float(c) for c in consts]
    if len(atoms) != len(consts):
        raise ValueError(f'constant count mismatch: {len(atoms)} literals vs {len(consts)} values')
    names = [f'c{i}' for i in range(len(consts))]
    code, base = compile_fast(tree, names)
    ff = fun_fast(code, base, names, shift)

    def g(u, gv):
        return ff(u, gv, consts)
    return g


# ------------------------------------------------------------------ scoring
def _band_arrays(a, nu, ng):
    uu = np.linspace(a['ulo'], a['uhi'], nu)
    gg = np.linspace(a['glo'], a['ghi'], ng) if a['ghi'] > a['glo'] else np.array([a['glo']])
    return uu, gg


def band_score(f, footing, p4_state=1, nu=201, ng=41):
    rows = []
    for a in anchor_bands(footing, p4_state):
        uu, gg = _band_arrays(a, nu, ng)
        Sm = f(uu[:, None], gg[None, :])
        Sm = np.broadcast_to(Sm, (nu, len(gg))) if np.shape(Sm) != (nu, len(gg)) else Sm
        rows.append((a['name'], a['state'], float(np.nanmin(Sm)), float(np.nanmax(Sm))))
    ok, viol = 0, 0.0
    bad = False
    for n, st, lo, hi in rows:
        if not (np.isfinite(lo) and np.isfinite(hi)):
            bad = True
            viol += 1e3
            continue
        v = max(0.0, 0.98 - lo) if st == 1 else max(0.0, hi - 0.02)
        ok += (v <= 1e-12)
        viol += v
    if bad:
        ok = -1
    return dict(n_ok=ok, violation=viol,
                bands={n: [round(lo, 8), round(hi, 8)] for n, st, lo, hi in rows})


def exact(f, nu=201, ng=41):
    can = band_score(f, 'canonical', 1, nu, ng)
    alt = band_score(f, 'alt', 1, nu, ng)
    uni = S.in_unit_interval(f)
    return dict(canonical=can, alt=alt, in_unit=uni[0], global_min=uni[1], global_max=uni[2])


def band_loss(f, nu=41, ng=9):
    """Minimax objective on a coarse grid, both footings."""
    tot, worst = 0.0, 0.0
    for foot in ('canonical', 'alt'):
        for a in anchor_bands(foot, 1):
            uu, gg = _band_arrays(a, nu, ng)
            Sm = f(uu[:, None], gg[None, :])
            Sm = np.broadcast_to(Sm, (nu, len(gg))) if np.shape(Sm) != (nu, len(gg)) else Sm
            if not np.all(np.isfinite(Sm)):
                return 1e3
            if a['state'] == 1:
                v = max(0.0, 0.98 - float(np.min(Sm)))
            else:
                v = max(0.0, float(np.max(Sm)) - 0.02)
            tot += v
            worst = max(worst, v)
    return worst + 0.05 * tot


def optimise(tree, n_starts=24, seed=0, maxiter=700, bounds=(-1e4, 1e4), nu=25, ng=5):
    from scipy.optimize import minimize
    atoms = const_nodes(tree)
    k = len(atoms)
    if k == 0:
        f = to_fun(tree, [])
        return [], band_loss(f), f
    b0 = np.array([float(a.value) for a in atoms], float)
    names = [f'c{i}' for i in range(k)]
    code, base = compile_fast(tree, names)
    ff = fun_fast(code, base, names, True)

    def obj(c):
        try:
            v = band_loss(lambda u, g: ff(u, g, [float(x) for x in c]), nu=nu, ng=ng)
            return v if np.isfinite(v) else 1e3
        except Exception:
            return 1e3

    best = (obj(b0), b0)
    rng = np.random.default_rng(seed)
    for s in range(n_starts):
        if s == 0:
            c0 = b0
        else:
            kick = 10 ** rng.uniform(-2.5, 1.5, size=k)
            c0 = b0 * kick * np.where(rng.random(k) < 0.5, -1, 1)
            c0 = np.clip(c0, bounds[0], bounds[1])
        res = minimize(obj, c0, method='Nelder-Mead',
                       options=dict(maxiter=maxiter, xatol=1e-9, fatol=1e-11))
        v = obj(res.x)
        if v < best[0]:
            best = (v, res.x)
    bvals = [float(x) for x in best[1]]
    return bvals, float(best[0]), (lambda u, g: ff(u, g, bvals))


if __name__ == '__main__':
    e = parse('1/(1+exp(-(-33.3498*U+1.1983*U**3-60.0096)))')
    print('params:', count_params(e), 'literals:', [a.value for a in const_nodes(e)])
    f = to_fun(e)
    r = exact(f)
    print('cubic:', r['canonical']['n_ok'], r['alt']['n_ok'], r['canonical']['bands'], r['in_unit'])
    e2 = parse('1/(1+exp(-(A*U)))'.replace('A', '2.5'))
    print('one-param count:', count_params(e2))
