#!/usr/bin/env python3
"""D14 re-grade: every click_runs_v3 hall entry graded twice with IDENTICAL inputs.

  pinned    : grading.sealed_rule as pinned (S, law_alone, null_S on the FULL family masks)
  corrected : the same function with ms = masks & split (FROZEN_CRITERIA §4: "on the sealed rows")

(B) family_means and (D) family_z already use the sealed rows in the pinned code; only (A)-(C)'s
three sealed quantities change.  The pinned files are imported read-only and never edited; the
correction is applied by swapping grading.sealed_rule in this process only.

For each run (state.pkl + hall_of_fame.jsonl), each entry: own footing graded with the run's
current best null genome for that key (the report's convention), other footing refit on its own
search half against its own null (click_report_v3.other_footing), and the 5-gate card
(click_engine_v3.grade_entry).  Also grades the 12-17 candidates C1/C2 (click_ga.py) on the v8
state.  Writes regrade_d14.json and prints the summary.

  python3 -B regrade_d14.py [--runs v3,v8,...]

Information only.  A click is a CANDIDATE for a frozen lane, never a result.  No gate word moves.
kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
"""
import argparse, json, math, os, pickle, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
PIN = os.path.join(HERE, 'pinned')
LAB = os.path.abspath(os.path.join(HERE, '..', '..', 'QW_MONKEY_LAB', 'click_runs_v3'))
sys.path.insert(0, PIN)
import grading as G
import click_engine_v3 as E
import make_seeded_island as MS

PINNED_RULE = G.sealed_rule


def corrected_rule(tab, f, families, pred, split, perm, null_pred=None):
    """grading.sealed_rule with the sealed quantities on the sealed rows (masks & split)."""
    masks = {k: G.fmask(tab, k) for k in families}
    sealable = [k for k in families if (masks[k] & split).sum() > 0]
    ms = {k: masks[k] & split for k in sealable}                     # <- the D14 correction
    n_sealed = {k: int((masks[k] & split).sum()) for k in sealable}
    S = G.mean_fam_chi2(pred, tab, ms) if sealable else float('nan')
    law = G.law_alone(tab, ms) if sealable else float('nan')
    fam = G.family_mean_bar(tab, {k: masks[k] for k in sealable}, split) if sealable else float('nan')
    z = G.fam_z(tab, {k: masks[k] for k in sealable}, split, pred) if sealable else {}
    if null_pred is not None and sealable:
        null_S = G.mean_fam_chi2(null_pred, G._with_y(tab, tab.y[perm]), ms)
    else:
        null_S = None
    dec = G.decide(S, law, fam, null_S, z) if sealable else dict(
        A_sealed_lt_law=False, B_sealed_lt_fammean=False, C_sealed_lt_08_nullsealed=False,
        D_family_z_ok=False, pass_=False)
    return dict(footing=f, sealed=S, law_alone=law, family_means=fam, null_sealed=null_S,
                family_z=z, n_sealed=n_sealed, **dec)


def best_null(st, tabs, key):
    tg, f = key.split('|'); fams = E.TARGET_DEFS[tg]
    split = np.array(st['split'][f]); perm = np.array(st['shuffle'][f])
    m = np.isin(tabs[f].fam, fams) & (~split) & tabs[f].train
    best = None
    for nt in st['nulls'].get(key, []):
        s, ab = E.score(nt, tabs[f].X[m], tabs[f].y[perm][m], tabs[f].e[m], tabs[f].fam[m])
        if best is None or s < best[0]:
            best = (s, nt, ab)
    return best


def other_footing(st, tabs, key, tree):
    tg, f = key.split('|'); f2 = 'alt' if f == 'canonical' else 'canonical'
    fams = E.TARGET_DEFS[tg]
    split2 = np.array(st['split'][f2]); perm2 = np.array(st['shuffle'][f2])
    ab2 = E.fit_ab(tabs[f2], fams, split2, tree)
    pred2 = E.pred_of(tree, ab2, tabs[f2].X); raw2 = E.ev(tree, tabs[f2].X)
    nb = best_null(st, tabs, f"{tg}|{f2}")
    npred2 = None if nb is None else E.pred_of(nb[1], nb[2], tabs[f2].X)
    return G.target_status(tabs, f2, fams, pred2, split2, perm2, npred2, pred_raw=raw2)


def grade(st, tabs, meta, key, tree, nulls):
    """Own-footing entry (grade_entry: own test + gate card) and the other footing."""
    tg, f = key.split('|'); fams = E.TARGET_DEFS[tg]
    split = np.array(st['split'][f])
    ab = E.fit_ab(tabs[f], fams, split, tree)
    nb = nulls[key]
    ent = E.grade_entry(st, tabs, meta, key, tree, ab, nb[1], nb[2], float('nan'), nb[0])
    st2 = other_footing(st, tabs, key, tree)
    return dict(sealed=ent['sealed'], law=ent['law_alone'], fam=ent['family_means'],
                null=ent['null_sealed'], ABCD=[ent['A'], ent['B'], ent['C'], ent['D']],
                own_pass=ent['pass_this_footing'], other_pass=st2['pass_all'],
                other_sealed=st2['sealed'], other_ABCD=[st2['A_sealed_lt_law'], st2['B_sealed_lt_fammean'],
                                                       st2['C_sealed_lt_08_nullsealed'], st2['D_family_z_ok']],
                both=bool(ent['pass_this_footing'] and st2['pass_all']),
                gates_passed=ent['gates_passed'],
                gates=[g for g in G.GATE_ORDER if ent['gates'][g]['passed']])


def both_readings(st, tabs, meta, key, tree, nulls):
    out = {}
    for name, rule in (('pinned', PINNED_RULE), ('corrected', corrected_rule)):
        G.sealed_rule = rule
        try:
            out[name] = grade(st, tabs, meta, key, tree, nulls)
        finally:
            G.sealed_rule = PINNED_RULE
    return out


def main():
    ap = argparse.ArgumentParser(); ap.add_argument('--runs', default='')
    a = ap.parse_args()
    runs = a.runs.split(',') if a.runs else sorted(
        d for d in os.listdir(LAB) if os.path.isdir(os.path.join(LAB, d)))
    tabs, meta = G.load()
    res = dict(runs={}, candidates={}, line="D14 re-grade; information only; no gate word moves; "
                                           "kappa = 1/2, 5.41 and L* FITTED; footings never pooled.")
    for run in runs:
        rd = os.path.join(LAB, run)
        hp, sp = os.path.join(rd, 'hall_of_fame.jsonl'), os.path.join(rd, 'state.pkl')
        if not (os.path.exists(hp) and os.path.exists(sp)):
            res['runs'][run] = dict(skipped='no hall or no state'); continue
        st = pickle.load(open(sp, 'rb'))
        hof = [json.loads(l) for l in open(hp) if l.strip()]
        keys = sorted({h['key'] for h in hof} | {f"{h['key'].split('|')[0]}|{f2}" for h in hof for f2 in ('canonical', 'alt')})
        nulls = {k: best_null(st, tabs, k) for k in keys if k.split('|')[0] in E.TARGET_DEFS}
        rows, seen = [], set()
        for h in hof:
            sig = (h['key'], h['formula'])
            if sig in seen:
                continue
            seen.add(sig)
            if nulls.get(h['key']) is None:
                rows.append(dict(key=h['key'], formula=h['formula'], skipped='no null population')); continue
            try:
                try:
                    tree = E.parse_expr(h['formula'])
                except Exception:
                    tree = MS.parse_show(h['formula'])
                r = both_readings(st, tabs, meta, h['key'], tree, nulls)
            except Exception as ex:
                rows.append(dict(key=h['key'], formula=h['formula'], skipped=repr(ex)[:120])); continue
            rows.append(dict(key=h['key'], formula=h['formula'], gen=h['gen'],
                             stored=dict(sealed=h['sealed'], own_pass=h['pass_this_footing'],
                                         gates_passed=h['gates_passed']), **r))
        res['runs'][run] = dict(entries=len(hof), graded=sum('pinned' in r for r in rows), rows=rows)
        print(f"{run}: {len(hof)} entries, {len(rows)} distinct, graded {res['runs'][run]['graded']}", flush=True)
    # the 12-17 GA candidates (click_ga.py), on the v8 state, target G11a, both footings
    C = {'C1': None, 'C2': ("min(div(div(log(sqrt(max(neg(div(0.543, log(div(sub(log(tanh(mul(fg, tanh(fg)))), lyN), lSig)))), "
                            "sqrt(div(fg, div(fg, lyN)))))), log(max(log(lz1), min(lSig, mul(lSig, sqrt(lMb)))))), lrta), lMb)")}
    st8 = pickle.load(open(os.path.join(LAB, 'v8', 'state.pkl'), 'rb'))
    nulls8 = {k: best_null(st8, tabs, k) for k in ('G11a|canonical', 'G11a|alt')}
    for name, fs in C.items():
        if fs is None:
            continue
        tree = MS.parse_show(fs)
        res['candidates'][name] = dict(formula=fs, **both_readings(st8, tabs, meta, 'G11a|canonical', tree, nulls8))
    json.dump(res, open(os.path.join(HERE, 'regrade_d14.json'), 'w'), indent=1, default=float)
    summarise(res)


def summarise(res):
    n = flips_own = flips_both = flips_gate = 0
    tot = {'pinned': dict(own=0, both=0, gates=0), 'corrected': dict(own=0, both=0, gates=0)}
    dS = []
    for run, rr in res['runs'].items():
        for r in rr.get('rows', []):
            if 'pinned' not in r:
                continue
            n += 1
            p, c = r['pinned'], r['corrected']
            for nm, x in (('pinned', p), ('corrected', c)):
                tot[nm]['own'] += x['own_pass']; tot[nm]['both'] += x['both']; tot[nm]['gates'] += x['gates_passed']
            flips_own += p['own_pass'] != c['own_pass']; flips_both += p['both'] != c['both']
            flips_gate += p['gates_passed'] != c['gates_passed']
            if math.isfinite(p['sealed']) and math.isfinite(c['sealed']):
                dS.append(c['sealed'] - p['sealed'])
    print(f"\ngraded distinct entries: {n}")
    for nm in ('pinned', 'corrected'):
        print(f"  {nm:9s}: own-footing passes {tot[nm]['own']}, both-footing clicks {tot[nm]['both']}, "
              f"sum gates_passed {tot[nm]['gates']}")
    print(f"  verdict flips: own-footing {flips_own}, both-footing {flips_both}, gates_passed {flips_gate}")
    if dS:
        print(f"  sealed(corrected) - sealed(pinned): median {np.median(dS):+.4f}, range {min(dS):+.4f} .. {max(dS):+.4f}")
    for name, cand in res['candidates'].items():
        for nm in ('pinned', 'corrected'):
            x = cand[nm]
            print(f"  {name} {nm:9s}: canonical sealed {x['sealed']:.4f} law {x['law']:.4f} fam {x['fam']:.4f} "
                  f"null {x['null']:.4f} ABCD {x['ABCD']} | alt pass {x['other_pass']} sealed {x['other_sealed']:.4f} "
                  f"ABCD {x['other_ABCD']} | both {x['both']}")


if __name__ == '__main__':
    main()
