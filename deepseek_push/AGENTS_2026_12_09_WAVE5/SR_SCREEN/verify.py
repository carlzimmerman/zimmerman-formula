#!/usr/bin/env python3
"""SR_SCREEN -- final exact verification.

Every candidate returned by every search (template grammar, cubic probe, GP,
PySR, LP bases) is re-scored from scratch on dense grids over the five frozen
ALT1 anchor rectangles of BOTH footings, then the narrowest-transition width is
measured.  The constants are the ones the search returned: this script is a
judge, not an optimiser, so no candidate can be improved by being re-fitted here.

Stages:
  1. all candidates at 201x41  (screen: fast)
  2. top 60 at 1201x121        (fine)
  3. width for every candidate with <=4 parameters that is 5/5 on both footings,
     plus the top 12 near-misses

Output: verify_results.json, best50.json
"""
import json
import os

import numpy as np

import expr_eval as E
import screen_lib as S

HERE = os.path.dirname(os.path.abspath(__file__))
HULL = dict(u_lo=-33.0, u_hi=-11.86, g_lo=-11.48, g_hi=-9.72, step=0.004)
GLOB = dict(u_lo=-38.0, u_hi=-5.0, g_lo=-14.0, g_hi=-7.0, step=0.008)


def load_json(name, default=None):
    p = os.path.join(HERE, name)
    if not os.path.exists(p):
        return default if default is not None else {}
    return json.load(open(p))


def gp_expr_to_string(expr, consts):
    out = expr
    for i, v in enumerate(consts):
        out = out.replace(f'c{i}', f'({v!r})')
    return out.replace('sig(', 'sigmoid(').replace('sq(', 'square(')


def candidates():
    out = []
    d = load_json('probe_families.json')
    for r in d.get('rows', []):
        ti = S.tid(r['template'])
        out.append(dict(source='template', name=r['template'], expr=S.TEMPLATES[ti]['expr'],
                        params=list(r['params']), npar=r['npar'], ti=ti))
    d = load_json('probe_cubic.json')
    for r in d.get('rows', []):
        p = r['params']
        expr = (f'sigmoid(({p[0]!r})*U + ({p[1]!r})*U**3 + ({p[2]!r}))' if r['family'] == 'cubic_T'
                else f'sigmoid(({p[0]!r})*U + ({p[1]!r})*U**3 + ({p[2]!r})*G)')
        out.append(dict(source='cubic', name=r['family'], expr=expr, params=p, npar=len(p)))
    d = load_json('gp3_results.json')
    for r in d.get('rows', []):
        out.append(dict(source='gp', name='gp3', expr=gp_expr_to_string(r['expr'], r['consts']),
                        params=list(r['consts']), npar=r['nconst']))
    d = load_json('pysr_equations.json')
    for r in d.get('equations', []):
        s = r.get('sympy') or r.get('equation') or ''
        if not s or str(s).startswith('<no'):
            continue
        out.append(dict(source='pysr', name='pysr', expr=s, params=None, npar=None))
    d = load_json('basis_lp.json')
    for r in d.get('feasible_rows', []):
        if r['canonical']['n_ok'] != 5 or r['alt']['n_ok'] != 5:
            continue
        out.append(dict(source='basis_lp', name='+'.join(r['basis']),
                        terms=list(zip(r['basis'], [float(x) for x in r['theta']])),
                        params=[float(x) for x in r['theta']], npar=len(r['basis']),
                        expr='sigmoid(' + ' + '.join(f'{float(x):.4g}*{n}' for n, x in zip(r['basis'], r['theta'])) + ')'))
    out.append(dict(source='reference', name='HALI2_bandpass_m15', expr='HALI2 m=15 band-pass',
                    params=[], npar=4))
    out.append(dict(source='reference', name='pinned_bandpass_m16', expr='pinned band-pass m=16',
                    params=[0.2800, 2.6987, -3.9277], npar=3))
    return out


def basis_fun(terms):
    import basis_lp as B

    def f(u, g):
        uu = np.asarray(u, float)
        gg = np.asarray(g, float)
        z = np.zeros_like(uu + gg)
        for n, t in terms:
            z = z + t * B.NFUN[B.NAMES.index(n)](uu, gg) / B.SCALE[n]
        return 1.0 / (1.0 + np.exp(-np.clip(z, -300, 300)))
    return f


def build_f(c):
    if c['source'] == 'template':
        t = S.TEMPLATES[c['ti']]
        p = [np.asarray(x, float) for x in c['params']]

        def f(u, g):
            U = np.asarray(u, float) + 25.0 + 0.0 * np.asarray(g, float)
            G = np.asarray(g, float) + 10.5 + 0.0 * np.asarray(u, float)
            return t['f'](U, G, p)
        return f
    if c['source'] == 'basis_lp':
        return basis_fun(c['terms'])
    if c['source'] == 'reference' and c['name'] == 'HALI2_bandpass_m15':
        return lambda u, g: S.bp_hal12(u, g)
    if c['source'] == 'reference':
        return S.template_fun(S.tid('bp_pin_m16'), c['params'])
    tree = E.parse(c['expr'])
    if c['params'] is None or c['source'] == 'gp':
        return E.to_fun(tree)
    return E.to_fun(tree, c['params'])


def effective_npar(c, npar):
    """Pinned constants count: the band-pass's boxiness m is chosen, not derived."""
    if c['source'] == 'template':
        t = S.TEMPLATES[c['ti']]
        if 'm' in (t.get('fixed') or {}):
            return int(npar) + 1, dict(pinned={k: v for k, v in t['fixed'].items()})
    if c['source'] == 'reference':
        # HALI2's band-pass has 4 literals already; the pinned m=16 reference has 3 + m
        return (int(npar) if 'HALI2' in str(c.get('name')) else int(npar) + 1), {}
    return int(npar), {}


def score(c, nu, ng):
    f = build_f(c)
    ex = E.exact(f, nu, ng)
    npar = c['npar'] if c['npar'] is not None else E.count_params(E.parse(c['expr']))
    eff, extra = effective_npar(c, npar)
    return dict(source=c['source'], name=c.get('name'), expr=c.get('expr'), npar=int(npar),
                effective_npar=eff, pinned=extra.get('pinned'),
                params=[float(x) for x in (c['params'] or [])],
                canonical=ex['canonical'], alt=ex['alt'], in_unit=ex['in_unit'],
                global_min=ex['global_min'], global_max=ex['global_max'])


def add_width(row, c):
    try:
        f = build_f(c)
        wh = S.width_normal(f, **HULL)
        wg = S.width_normal(f, **GLOB)
        row['width'] = dict(normal_hull=wh['width_dex'], normal_global=wg['width_dex'],
                            where_hull=wh['where'], where_global=wg['where'])
        wn = [x for x in (wh['width_dex'], wg['width_dex']) if isinstance(x, (int, float))]
        row['min_width_dex'] = min(wn) if wn else None
    except Exception as e:
        row['width'] = dict(error=str(e))
        row['min_width_dex'] = None
    row['passes_width'] = bool(row['min_width_dex'] is not None and row['min_width_dex'] >= 0.2)
    row['acceptable'] = bool(row['canonical']['n_ok'] == 5 and row['alt']['n_ok'] == 5
                             and row.get('effective_npar', row['npar']) <= 3
                             and row['passes_width'] and row['in_unit'])
    return row


def main():
    cands = candidates()
    print(f"[verify] {len(cands)} candidates", flush=True)
    rows = []
    for i, c in enumerate(cands):
        try:
            rows.append((score(c, 201, 41), c))
        except Exception as e:
            print('  skip', c.get('name'), type(e).__name__, e)
        if (i + 1) % 60 == 0:
            print(f"   {i+1}/{len(cands)}", flush=True)
    seen, uniq = set(), []
    for r, c in rows:
        key = (r['name'], str(r['expr']), r['npar'], tuple(round(x, 2) for x in r['params']))
        if key in seen:
            continue
        seen.add(key)
        uniq.append((r, c))
    uniq.sort(key=lambda z: (-min(z[0]['canonical']['n_ok'], z[0]['alt']['n_ok']),
                             -(z[0]['canonical']['n_ok'] + z[0]['alt']['n_ok']),
                             z[0]['canonical']['violation'] + z[0]['alt']['violation'],
                             z[0]['npar']))
    print(f"[verify] {len(uniq)} distinct; fine grid for the top 60", flush=True)
    finals = []
    for r, c in uniq[:60]:
        try:
            hi = score(c, 1201, 121)
            hi['params'] = r['params']
            finals.append((hi, c))
        except Exception as e:
            finals.append((r, c))
    n_width = 0
    for i, (r, c) in enumerate(finals):
        if r['npar'] <= 4 and (i < 12 or (r['canonical']['n_ok'] == 5 and r['alt']['n_ok'] == 5)):
            add_width(r, c)
            n_width += 1
        else:
            r['passes_width'] = None
            r['acceptable'] = False
    finals.sort(key=lambda z: (not z[0].get('acceptable', False),
                               -min(z[0]['canonical']['n_ok'], z[0]['alt']['n_ok']),
                               -(z[0]['canonical']['n_ok'] + z[0]['alt']['n_ok']),
                               z[0]['canonical']['violation'] + z[0]['alt']['violation'],
                               z[0]['npar']))
    finals_all = [r for r, c in finals]
    out = dict(n_candidates=len(cands), n_distinct=len(uniq), n_width_measured=n_width,
               counts=dict(
                   n_5of5_both=sum(1 for r in finals_all if r['canonical']['n_ok'] == 5 and r['alt']['n_ok'] == 5),
                   n_le3=sum(1 for r in finals_all if r.get('effective_npar', r['npar']) <= 3),
                   n_le3_5of5=sum(1 for r in finals_all if r.get('effective_npar', r['npar']) <= 3
                                  and r['canonical']['n_ok'] == 5 and r['alt']['n_ok'] == 5),
                   n_acceptable=sum(1 for r in finals_all if r.get('acceptable')),
                   n_width_measured=n_width),
               best50=[r for r, c in finals[:50]],
               note='stage 1 grid 201x41, stage 2 grid 1201x121; npar = numeric literals in the expression '
                    '(exponents -1,2,3 and the sigmoid normalisation are operators; any other exponent counts); '
                    'width = minimum over the S=0.5 surface of 7.784/|grad logit S|, measured over the anchor '
                    'hull and over the padded domain')
    json.dump(out, open(os.path.join(HERE, 'verify_results.json'), 'w'), indent=1)
    json.dump(out['best50'], open(os.path.join(HERE, 'best50.json'), 'w'), indent=1)
    print("  %-9s %-22s %-4s %-4s %4s %4s %9s %9s %9s  %s" %
          ('source', 'name', 'np', 'eff', 'can', 'alt', 'viol_c', 'width', 'accept', 'expr'))
    for r in out['best50'][:45]:
        print("  %-9s %-22s %-4d %-4d %4d %4d %9.3g %9s %9s  %s" % (
            r['source'], str(r.get('name'))[:22], r['npar'], r.get('effective_npar', r['npar']),
            r['canonical']['n_ok'], r['alt']['n_ok'], r['canonical']['violation'],
            ('%.4f' % r['min_width_dex']) if isinstance(r.get('min_width_dex'), float) else '-',
            str(r.get('acceptable')), str(r['expr'])[:60]))
    n5 = [r for r, c in finals if r['canonical']['n_ok'] == 5 and r['alt']['n_ok'] == 5]
    n5_le3 = [r for r in n5 if r.get('effective_npar', r['npar']) <= 3]
    print(f"  5/5 both footings: {len(n5)}; 5/5 with eff<=3: {len(n5_le3)}; "
          f"acceptable: {len([r for r, c in finals if r.get('acceptable')])}")
    for r in n5_le3:
        print(f"     eff<=3 5/5: {r['name']} np={r['npar']} width={r.get('min_width_dex')} {str(r['expr'])[:60]}")


if __name__ == '__main__':
    main()
